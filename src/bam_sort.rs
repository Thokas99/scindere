//! Pure-Rust external (disk-spilling) k-way merge sort for BAM files, keyed on
//! a two-byte aux tag (e.g. the cell-barcode tag `CB`).
//!
//! This replaces the runtime dependency on the external `samtools sort -t CB`
//! binary. It is net-new infrastructure with **no** counterpart in velocyto.py
//! (the Python pipeline shelled out to `samtools`), so the project's
//! one-Rust-function-per-Python-function / no-helpers translation rule does not
//! apply here — the algorithm genuinely needs a spill phase, a merge phase, and
//! a few internal helpers. The whole module is gated behind the `bam` feature.
//!
//! Correctness contract: the downstream `ExInCounter::count` re-sorts the reads
//! within each cell batch itself, so only **contiguity by the full tag value**
//! must be preserved — not byte-for-byte within-group order. That lets us use an
//! unstable in-chunk sort and an arbitrary-but-deterministic position for
//! records that lack the tag (they trail all tagged records).

use std::cmp::{Ordering, Reverse};
use std::collections::BinaryHeap;
use std::fs::File;
use std::io::{Read, Seek, SeekFrom, Write};
use std::num::NonZero;
use std::path::Path;
use std::time::{Duration, Instant};

use anyhow::Context;
use rayon::slice::ParallelSliceMut;

use noodles_bam as bam;
use noodles_bgzf as bgzf;
use noodles_sam::alignment::record::data::field::Tag;
#[cfg(test)]
use noodles_sam::alignment::record_buf::data::field::Value;
#[cfg(test)]
use noodles_sam::alignment::RecordBuf;

use crate::constants::BAM_COMPRESSION;

/// Spill runs are deleted after the merge, so trade their size for speed.
const SPILL_COMPRESSION: u8 = 1;
/// Upper bound on one record, so a corrupt length cannot drive the allocation.
const MAX_RECORD_BYTES: usize = 256 << 20;
const SORT_PROGRESS_INTERVAL: Duration = Duration::from_secs(30);

#[derive(Clone, Debug)]
pub(crate) struct SortProgress {
    pub stage: &'static str,
    pub input_size_bytes: u64,
    pub input_records_read: u64,
    pub decoded_bam_record_bytes: u64,
    pub active_chunk_estimated_bytes: u64,
    pub spill_chunks_complete: usize,
    pub temporary_bytes_written: u64,
    pub merge_pass: Option<usize>,
    pub merge_group: Option<usize>,
    pub merge_groups: Option<usize>,
    pub output_records_written: u64,
    pub output_bytes: u64,
    pub stage_elapsed_seconds: f64,
}

impl SortProgress {
    fn new(stage: &'static str, input_size_bytes: u64) -> Self {
        Self {
            stage,
            input_size_bytes,
            input_records_read: 0,
            decoded_bam_record_bytes: 0,
            active_chunk_estimated_bytes: 0,
            spill_chunks_complete: 0,
            temporary_bytes_written: 0,
            merge_pass: None,
            merge_group: None,
            merge_groups: None,
            output_records_written: 0,
            output_bytes: 0,
            stage_elapsed_seconds: 0.0,
        }
    }
}

/// A BAM cut at a block boundary reads as a clean end, so require the BGZF EOF block.
pub(crate) fn ensure_bgzf_eof(path: &Path) -> anyhow::Result<()> {
    const EOF_BLOCK: [u8; 28] =
        *b"\x1f\x8b\x08\x04\0\0\0\0\0\xff\x06\0BC\x02\0\x1b\0\x03\0\0\0\0\0\0\0\0\0";
    let mut file = File::open(path).with_context(|| format!("opening BAM {}", path.display()))?;
    let mut tail = [0; 28];
    let complete = file.seek(SeekFrom::End(-28)).is_ok()
        && file.read_exact(&mut tail).is_ok()
        && tail == EOF_BLOCK;
    anyhow::ensure!(
        complete,
        "BAM {} has no end-of-file block: it is truncated or not a BAM",
        path.display()
    );
    Ok(())
}

/// Sort key for one record. Variant order is load-bearing: `derive(Ord)` orders
/// `Present` before `Missing`, and `Present(a)` vs `Present(b)` compares the raw
/// bytes lexicographically — exactly the grouping `samtools sort -t TAG` produces,
/// with untagged records gathered into a single trailing group.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
enum SortKey {
    Present(Vec<u8>),
    Missing,
}

/// Extract the sort key from a record. Keys on the raw tag bytes (no UTF-8
/// assumption); a `Character`-typed tag is treated as a one-byte key, and an
/// integer-typed tag (BD Rhapsody's `CB` cell-label index) uses its decimal
/// form so numerically equal labels group together.
#[cfg(test)]
fn extract_key(record: &RecordBuf, tag: &Tag) -> SortKey {
    use noodles_sam::alignment::record_buf::data::field::value::Value::*;
    match record.data().get(tag) {
        Some(String(s)) => SortKey::Present(s.to_vec()),
        Some(Character(c)) => SortKey::Present(vec![*c]),
        Some(Hex(s)) => SortKey::Present(s.to_vec()),
        Some(Int8(v)) => SortKey::Present(v.to_string().into_bytes()),
        Some(UInt8(v)) => SortKey::Present(v.to_string().into_bytes()),
        Some(Int16(v)) => SortKey::Present(v.to_string().into_bytes()),
        Some(UInt16(v)) => SortKey::Present(v.to_string().into_bytes()),
        Some(Int32(v)) => SortKey::Present(v.to_string().into_bytes()),
        Some(UInt32(v)) => SortKey::Present(v.to_string().into_bytes()),
        _ => SortKey::Missing,
    }
}

/// Read the next record's bytes (without `block_size`); `false` at a clean EOF.
/// Sorting moves records verbatim, so they are never decoded and re-encoded.
fn read_raw(reader: &mut impl Read, record: &mut Vec<u8>) -> std::io::Result<bool> {
    let mut prefix = Vec::with_capacity(4);
    reader.by_ref().take(4).read_to_end(&mut prefix)?;
    if prefix.is_empty() {
        return Ok(false);
    }
    let prefix: [u8; 4] = prefix.try_into().map_err(|_| invalid_record())?;
    let length = u32::from_le_bytes(prefix) as usize;
    if !(32..=MAX_RECORD_BYTES).contains(&length) {
        return Err(invalid_record());
    }
    record.clear();
    record.reserve_exact(length);
    reader.by_ref().take(length as u64).read_to_end(record)?;
    if record.len() != length {
        return Err(std::io::ErrorKind::UnexpectedEof.into());
    }
    Ok(true)
}

fn invalid_record() -> std::io::Error {
    std::io::Error::new(std::io::ErrorKind::InvalidData, "malformed BAM record")
}

/// Sort key straight from the record bytes. Keys on the raw tag bytes (no UTF-8
/// assumption); an `A` tag is a one-byte key, and an integer tag (BD Rhapsody's
/// `CB` cell-label index) uses its decimal form so equal labels group together.
fn raw_key(record: &[u8], tag: [u8; 2]) -> std::io::Result<SortKey> {
    let fixed = record.get(..32).ok_or_else(invalid_record)?;
    let name = usize::from(fixed[8]);
    let cigar = usize::from(u16::from_le_bytes([fixed[12], fixed[13]]));
    let sequence = u32::from_le_bytes([fixed[16], fixed[17], fixed[18], fixed[19]]) as usize;
    let data_start = 32 + name + 4 * cigar + sequence.div_ceil(2) + sequence;
    let mut data = record.get(data_start..).ok_or_else(invalid_record)?;
    while !data.is_empty() {
        let [a, b, kind, rest @ ..] = data else {
            return Err(invalid_record());
        };
        let size = match kind {
            b'A' | b'c' | b'C' => 1,
            b's' | b'S' => 2,
            b'i' | b'I' | b'f' => 4,
            b'Z' | b'H' => {
                1 + rest
                    .iter()
                    .position(|&c| c == 0)
                    .ok_or_else(invalid_record)?
            }
            b'B' => {
                let [subtype, a, b, c, d, ..] = rest else {
                    return Err(invalid_record());
                };
                let width = match subtype {
                    b'c' | b'C' => 1,
                    b's' | b'S' => 2,
                    b'i' | b'I' | b'f' => 4,
                    _ => return Err(invalid_record()),
                };
                5 + width * u32::from_le_bytes([*a, *b, *c, *d]) as usize
            }
            _ => return Err(invalid_record()),
        };
        let value = rest.get(..size).ok_or_else(invalid_record)?;
        if [*a, *b] == tag {
            let decimal = |n: i64| SortKey::Present(n.to_string().into_bytes());
            let le = |v: &[u8]| v.iter().rev().fold(0i64, |n, &c| n << 8 | i64::from(c));
            return Ok(match kind {
                b'Z' | b'H' => SortKey::Present(value[..size - 1].to_vec()),
                b'A' => SortKey::Present(value.to_vec()),
                b'C' | b'S' | b'I' => decimal(le(value)),
                b'c' => decimal(i64::from(le(value) as i8)),
                b's' => decimal(i64::from(le(value) as i16)),
                b'i' => decimal(i64::from(le(value) as i32)),
                _ => SortKey::Missing,
            });
        }
        data = &rest[size..];
    }
    Ok(SortKey::Missing)
}

/// Sort one in-memory chunk; equal keys keep input order.
fn sort_chunk(pool: &rayon::ThreadPool, chunk: &mut [(SortKey, Vec<u8>)]) {
    pool.install(|| chunk.par_sort_by(|a, b| a.0.cmp(&b.0)));
}

/// Append records verbatim to a BAM whose header is already written.
fn write_raw(writer: &mut impl Write, record: &[u8]) -> std::io::Result<()> {
    writer.write_all(&(record.len() as u32).to_le_bytes())?;
    writer.write_all(record)
}

/// Build a BAM writer with the given BGZF compression level (spill runs use
/// `SPILL_COMPRESSION`, the published BAM `BAM_COMPRESSION`), with `workers` threads compressing
/// blocks in parallel (mirrors samtools `-@`). The noodles BAM writer builder
/// cannot set the level directly, so we wrap a pre-configured multithreaded BGZF
/// writer; `bam::io::Writer` accepts any `Write`, and `MultithreadedWriter` is one.
/// Finalize with [`finish_bam`] (not `try_finish`, which only exists on the
/// single-threaded BGZF writer).
fn bam_writer<W: std::io::Write + Send + 'static>(
    w: W,
    workers: usize,
    level: u8,
) -> bam::io::Writer<bgzf::io::MultithreadedWriter<W>> {
    let level =
        bgzf::io::writer::CompressionLevel::new(level).expect("valid BGZF compression level");
    let workers = NonZero::new(workers.max(1)).expect("workers floored at 1");
    let inner = bgzf::io::multithreaded_writer::Builder::default()
        .set_compression_level(level)
        .set_worker_count(workers)
        .build_from_writer(w);
    bam::io::Writer::from(inner)
}

/// Flush and finalize a multithreaded BAM writer: shuts down the compression
/// workers and appends the BGZF EOF block, surfacing any deferred write error.
fn finish_bam<W: std::io::Write + Send + 'static>(
    writer: bam::io::Writer<bgzf::io::MultithreadedWriter<W>>,
) -> std::io::Result<()> {
    writer.into_inner().finish().map(|_| ())
}

/// A heap entry for the k-way merge. Ordered by `(key, source)` only — the
/// `record` payload is ignored for ordering. The
/// `source` tiebreaker keeps the merge total-ordered and deterministic.
struct HeapEntry {
    key: SortKey,
    source: usize,
    record: Vec<u8>,
}

impl PartialEq for HeapEntry {
    fn eq(&self, other: &Self) -> bool {
        self.key == other.key && self.source == other.source
    }
}
impl Eq for HeapEntry {}
impl Ord for HeapEntry {
    fn cmp(&self, other: &Self) -> Ordering {
        self.key
            .cmp(&other.key)
            .then(self.source.cmp(&other.source))
    }
}
impl PartialOrd for HeapEntry {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// Sort `input` BAM by the two-byte `tag` (e.g. "CB"), writing the result to
/// `output` so that all records sharing a tag value are contiguous.
///
/// Uses an external (disk-spilling) k-way merge so inputs larger than RAM sort
/// correctly. `mem_budget_mb` bounds the resident memory of each in-memory chunk
/// (mirrors samtools `-m`); `threads` controls the rayon sort parallelism. Temp
/// spill files are removed when this call returns; the pipeline wrapper keeps
/// interruption state in a separate validated work directory.
pub fn sort_bam_by_tag(
    input: &Path,
    output: &Path,
    tag: &str,
    mem_budget_mb: usize,
    threads: usize,
) -> anyhow::Result<()> {
    let out_parent = output
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    let tempdir = tempfile::Builder::new()
        .prefix("cellsort_tmp_")
        .tempdir_in(out_parent)
        .with_context(|| format!("creating spill temp dir in {}", out_parent.display()))?;
    sort_bam_by_tag_with_spill_dir(
        input,
        output,
        tag,
        mem_budget_mb,
        threads,
        tempdir.path(),
        0,
        &mut |_| {},
    )
}

fn sort_bam_by_tag_with_spill_dir(
    input: &Path,
    output: &Path,
    tag: &str,
    mem_budget_mb: usize,
    threads: usize,
    spill_dir: &Path,
    input_size_bytes: u64,
    on_progress: &mut dyn FnMut(SortProgress),
) -> anyhow::Result<()> {
    anyhow::ensure!(
        tag.len() == 2,
        "BAM sort tag must be exactly two bytes, got {tag:?}"
    );
    let tag_bytes = tag.as_bytes();
    let tag = [tag_bytes[0], tag_bytes[1]];

    // Always admit at least one record per chunk before checking the budget, so
    // a budget smaller than a single record still makes progress (many tiny
    // chunks) rather than spinning. Floor at 1 byte for the same reason.
    let budget_bytes = mem_budget_mb.saturating_mul(1024 * 1024).max(1);

    let mut reader = File::open(input)
        .map(bam::io::Reader::new)
        .with_context(|| format!("opening BAM {}", input.display()))?;
    let header = reader
        .read_header()
        .with_context(|| format!("reading BAM header {}", input.display()))?;

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads.max(1))
        .build()
        .context("building rayon thread pool for BAM sort")?;

    // ── Spill phase ───────────────────────────────────────────────────────────
    let mut record = Vec::new();
    let mut chunk: Vec<(SortKey, Vec<u8>)> = Vec::new();
    let mut spilled: Vec<std::path::PathBuf> = Vec::new();
    let mut eof = false;
    let started = Instant::now();
    let mut last_progress = Instant::now();
    let mut progress = SortProgress::new("spill", input_size_bytes);

    loop {
        chunk.clear();
        let mut chunk_bytes: usize = 0;
        loop {
            if !read_raw(reader.get_mut(), &mut record)
                .with_context(|| format!("reading record from {}", input.display()))?
            {
                eof = true;
                break;
            }
            progress.input_records_read += 1;
            progress.decoded_bam_record_bytes = progress
                .decoded_bam_record_bytes
                .saturating_add(record.len() as u64 + 4);
            let key = raw_key(&record, tag)
                .with_context(|| format!("reading record from {}", input.display()))?;
            // record, key and their two Vec headers plus allocator slack
            chunk_bytes = chunk_bytes.saturating_add(record.len() + 128);
            progress.active_chunk_estimated_bytes = chunk_bytes as u64;
            chunk.push((key, std::mem::take(&mut record)));
            if last_progress.elapsed() >= SORT_PROGRESS_INTERVAL {
                progress.stage_elapsed_seconds = started.elapsed().as_secs_f64();
                on_progress(progress.clone());
                last_progress = Instant::now();
            }
            if chunk_bytes >= budget_bytes {
                break;
            }
        }

        // Fast path: the entire input fit one in-memory chunk. Sort and stream
        // straight to the output — no temp files, no merge.
        if spilled.is_empty() && eof {
            sort_chunk(&pool, &mut chunk);
            let mut writer = bam_writer(
                File::create(output).with_context(|| format!("creating {}", output.display()))?,
                threads,
                BAM_COMPRESSION as u8,
            );
            writer
                .write_header(&header)
                .with_context(|| "writing BAM header")?;
            for (_, r) in &chunk {
                write_raw(writer.get_mut(), r).with_context(|| "writing BAM record")?;
            }
            finish_bam(writer).with_context(|| "finalizing BAM")?;
            progress.stage = "sort_data_complete";
            progress.output_records_written = progress.input_records_read;
            progress.output_bytes = std::fs::metadata(output)?.len();
            progress.stage_elapsed_seconds = started.elapsed().as_secs_f64();
            on_progress(progress);
            return Ok(());
        }

        // Otherwise spill this chunk (skip an empty trailing chunk at EOF).
        if !chunk.is_empty() {
            sort_chunk(&pool, &mut chunk);
            std::fs::create_dir_all(spill_dir)
                .with_context(|| format!("creating spill directory {}", spill_dir.display()))?;
            let path = spill_dir.join(format!("chunk_{}.bam", spilled.len()));
            let mut writer = bam_writer(
                File::create(&path)
                    .with_context(|| format!("creating spill chunk {}", path.display()))?,
                threads,
                SPILL_COMPRESSION,
            );
            writer
                .write_header(&header)
                .with_context(|| "writing spill chunk header")?;
            for (_, r) in &chunk {
                write_raw(writer.get_mut(), r).with_context(|| "writing spill chunk record")?;
            }
            finish_bam(writer).with_context(|| "finalizing spill chunk")?;
            File::open(&path)?.sync_all()?;
            progress.spill_chunks_complete += 1;
            progress.temporary_bytes_written = progress
                .temporary_bytes_written
                .saturating_add(std::fs::metadata(&path)?.len());
            spilled.push(path);
            progress.active_chunk_estimated_bytes = 0;
            if last_progress.elapsed() >= SORT_PROGRESS_INTERVAL {
                progress.stage_elapsed_seconds = started.elapsed().as_secs_f64();
                on_progress(progress.clone());
                last_progress = Instant::now();
            }
        }

        if eof {
            break;
        }
    }

    drop(chunk);
    drop(reader);
    let mut pass = 0;
    const FAN_IN: usize = 32;
    while spilled.len() > FAN_IN {
        let mut next = Vec::new();
        let group_count = spilled.chunks(FAN_IN).len();
        for (i, runs) in spilled.chunks(FAN_IN).enumerate() {
            let path = spill_dir.join(format!("merge_{pass}_{i}.bam"));
            progress.stage = "merge";
            progress.merge_pass = Some(pass + 1);
            progress.merge_group = Some(i + 1);
            progress.merge_groups = Some(group_count);
            progress.output_records_written = 0;
            progress.output_bytes = 0;
            let group_started = Instant::now();
            let records_written = merge_runs(
                runs,
                &path,
                &header,
                tag,
                threads,
                SPILL_COMPRESSION,
                &mut |records, bytes| {
                    progress.output_records_written = records;
                    progress.output_bytes = bytes;
                    progress.stage_elapsed_seconds = group_started.elapsed().as_secs_f64();
                    on_progress(progress.clone());
                },
            )?;
            File::open(&path)?.sync_all()?;
            // Merged runs are not read again: an interrupted sort starts over.
            for run in runs {
                std::fs::remove_file(run)
                    .with_context(|| format!("removing merged run {}", run.display()))?;
            }
            let output_bytes = std::fs::metadata(&path)?.len();
            progress.stage = "merge_group_complete";
            progress.output_records_written = records_written;
            progress.output_bytes = output_bytes;
            progress.temporary_bytes_written = progress
                .temporary_bytes_written
                .saturating_add(output_bytes);
            progress.stage_elapsed_seconds = group_started.elapsed().as_secs_f64();
            on_progress(progress.clone());
            next.push(path);
        }
        spilled = next;
        pass += 1;
    }
    progress.stage = "final_merge";
    progress.merge_pass = Some(pass + 1);
    progress.merge_group = Some(1);
    progress.merge_groups = Some(1);
    progress.output_records_written = 0;
    progress.output_bytes = 0;
    let final_merge_started = Instant::now();
    let records_written = merge_runs(
        &spilled,
        output,
        &header,
        tag,
        threads,
        BAM_COMPRESSION as u8,
        &mut |records, bytes| {
            progress.output_records_written = records;
            progress.output_bytes = bytes;
            progress.stage_elapsed_seconds = final_merge_started.elapsed().as_secs_f64();
            on_progress(progress.clone());
        },
    )?;
    progress.stage = "sort_data_complete";
    progress.output_records_written = records_written;
    progress.output_bytes = std::fs::metadata(output)?.len();
    progress.stage_elapsed_seconds = started.elapsed().as_secs_f64();
    on_progress(progress);
    Ok(())
}

fn merge_runs(
    spilled: &[std::path::PathBuf],
    output: &Path,
    header: &noodles_sam::Header,
    tag: [u8; 2],
    threads: usize,
    level: u8,
    on_progress: &mut dyn FnMut(u64, u64),
) -> anyhow::Result<u64> {
    // ── Merge phase (k-way, min-heap) ──────────────────────────────────────────
    let mut readers: Vec<bam::io::Reader<bgzf::io::Reader<File>>> =
        Vec::with_capacity(spilled.len());
    for path in spilled {
        let mut r = File::open(path)
            .map(bam::io::Reader::new)
            .with_context(|| format!("reopening spill chunk {}", path.display()))?;
        // Each chunk carries a copy of the source header; skip past it and reuse
        // the original `header` for decoding records.
        r.read_header()
            .with_context(|| format!("reading spill chunk header {}", path.display()))?;
        readers.push(r);
    }

    let mut heap: BinaryHeap<Reverse<HeapEntry>> = BinaryHeap::new();
    let mut rec = Vec::new();
    for (i, r) in readers.iter_mut().enumerate() {
        if read_raw(r.get_mut(), &mut rec).with_context(|| "priming merge heap")? {
            heap.push(Reverse(HeapEntry {
                key: raw_key(&rec, tag)?,
                source: i,
                record: std::mem::take(&mut rec),
            }));
        }
    }

    let mut writer = bam_writer(
        File::create(output).with_context(|| format!("creating {}", output.display()))?,
        threads,
        level,
    );
    writer
        .write_header(&header)
        .with_context(|| "writing merged BAM header")?;
    let mut records_written = 0;
    let mut last_progress = Instant::now();
    while let Some(Reverse(entry)) = heap.pop() {
        write_raw(writer.get_mut(), &entry.record).with_context(|| "writing merged BAM record")?;
        records_written += 1;
        if last_progress.elapsed() >= SORT_PROGRESS_INTERVAL {
            let output_bytes = std::fs::metadata(output)
                .map(|metadata| metadata.len())
                .unwrap_or(0);
            on_progress(records_written, output_bytes);
            last_progress = Instant::now();
        }
        let i = entry.source;
        rec = entry.record;
        if read_raw(readers[i].get_mut(), &mut rec).with_context(|| "advancing merge reader")? {
            heap.push(Reverse(HeapEntry {
                key: raw_key(&rec, tag)?,
                source: i,
                record: std::mem::take(&mut rec),
            }));
        }
    }
    finish_bam(writer).with_context(|| "finalizing merged BAM")?;

    Ok(records_written)
}

/// Reuse a completed sort or restart safely from the source BAM.
pub fn prepare_sorted_bam(
    input: &Path,
    output: &Path,
    tag: &str,
    memory_mb: usize,
    threads: usize,
) -> anyhow::Result<()> {
    prepare_sorted_bam_with_progress(input, output, tag, memory_mb, threads, |_| {})
}

pub(crate) fn prepare_sorted_bam_with_progress(
    input: &Path,
    output: &Path,
    tag: &str,
    memory_mb: usize,
    threads: usize,
    mut on_progress: impl FnMut(SortProgress),
) -> anyhow::Result<()> {
    use crate::count_checkpoint::InputIdentity;

    #[derive(serde::Serialize, serde::Deserialize, PartialEq, Eq)]
    struct Receipt {
        version: u32,
        input: InputIdentity,
        output: InputIdentity,
        tag: String,
    }

    #[derive(serde::Serialize, serde::Deserialize)]
    struct SortState {
        version: u32,
        input: InputIdentity,
        tag: String,
        output_bytes: Option<u64>,
        output_modified_ns: Option<u128>,
    }

    let preparation_started = Instant::now();
    let receipt_path = output.with_extension("bam.sort.json");
    let lock = std::fs::OpenOptions::new()
        .read(true)
        .write(true)
        .create(true)
        .truncate(false)
        .open(output.with_extension("bam.sort.lock"))?;
    lock.try_lock()
        .context("another process is sorting this BAM")?;
    let input_identity = InputIdentity::read(input)?;
    let mut progress = SortProgress::new("sort_lock_acquired", input_identity.bytes);
    progress.stage_elapsed_seconds = preparation_started.elapsed().as_secs_f64();
    on_progress(progress);
    let work_dir = output.with_extension("bam.sort-work");
    let state_path = work_dir.join("sort-state.json");
    let state_partial = work_dir.join("sort-state.partial");
    let staged = work_dir.join("sorted.bam");
    let parent = output
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));

    if output.exists() {
        if receipt_path.exists() {
            let receipt: Receipt = read_json_bounded(&receipt_path)?;
            anyhow::ensure!(
                receipt
                    == Receipt {
                        version: 1,
                        input: input_identity.clone(),
                        output: InputIdentity::read(output)?,
                        tag: tag.into()
                    },
                "sorted BAM provenance differs; retained unchanged"
            );
            cleanup_owned_sort_work(&work_dir, &input_identity, tag);
            let mut progress = SortProgress::new("sort_cache_reused", input_identity.bytes);
            progress.output_bytes = receipt.output.bytes;
            progress.stage_elapsed_seconds = preparation_started.elapsed().as_secs_f64();
            on_progress(progress);
            return Ok(());
        }

        let state: SortState = read_json_bounded(&state_path).with_context(|| {
            format!(
                "Unverified sorted BAM {}; retained unchanged. Move it aside and rerun",
                output.display()
            )
        })?;
        anyhow::ensure!(
            state.version == 1
                && state.input == input_identity
                && state.tag == tag
                && state.output_bytes == Some(std::fs::metadata(output)?.len())
                && state.output_modified_ns == Some(InputIdentity::read(output)?.modified_ns),
            "sorted BAM provenance differs; retained unchanged"
        );
        write_sort_receipt(&receipt_path, &input_identity, output, tag)?;
        cleanup_owned_sort_work(&work_dir, &input_identity, tag);
        let mut progress = SortProgress::new("sort_recovered", input_identity.bytes);
        progress.output_bytes = state.output_bytes.unwrap_or_default();
        progress.stage_elapsed_seconds = preparation_started.elapsed().as_secs_f64();
        on_progress(progress);
        return Ok(());
    }

    if work_dir.exists() {
        if !std::fs::symlink_metadata(&work_dir)?.file_type().is_dir() {
            anyhow::bail!(
                "sort work path exists and is not a directory: {}",
                work_dir.display()
            );
        }
        if state_path.exists() {
            let state: SortState = read_json_bounded(&state_path)?;
            anyhow::ensure!(
                state.version == 1 && state.input == input_identity && state.tag == tag,
                "sort work directory belongs to different inputs; retained unchanged"
            );
            if let (Some(bytes), Some(modified_ns)) = (state.output_bytes, state.output_modified_ns)
            {
                anyhow::ensure!(
                    matches_file_stamp(&staged, bytes, modified_ns)?,
                    "completed staged BAM is missing or changed; retained unchanged"
                );
                std::fs::rename(&staged, output)?;
                File::open(parent)?.sync_all()?;
                write_sort_receipt(&receipt_path, &input_identity, output, tag)?;
                cleanup_owned_sort_work(&work_dir, &input_identity, tag);
                let mut progress = SortProgress::new("sort_recovered", input_identity.bytes);
                progress.output_bytes = bytes;
                progress.stage_elapsed_seconds = preparation_started.elapsed().as_secs_f64();
                on_progress(progress);
                return Ok(());
            }
        } else if std::fs::read_dir(&work_dir)?.next().is_some() {
            anyhow::bail!(
                "unmarked sort work directory exists; retained unchanged: {}",
                work_dir.display()
            );
        }
        std::fs::remove_dir_all(&work_dir)?;
    }
    if receipt_path.exists() {
        std::fs::remove_file(&receipt_path)?;
    }

    let mut progress = SortProgress::new("sort_started", input_identity.bytes);
    progress.stage_elapsed_seconds = preparation_started.elapsed().as_secs_f64();
    on_progress(progress);
    std::fs::create_dir(&work_dir)?;
    let mut state = SortState {
        version: 1,
        input: input_identity.clone(),
        tag: tag.into(),
        output_bytes: None,
        output_modified_ns: None,
    };
    write_sort_state(&state_path, &state_partial, &state)?;
    if let Err(error) = sort_bam_by_tag_with_spill_dir(
        input,
        &staged,
        tag,
        memory_mb,
        threads,
        &work_dir.join("spills"),
        input_identity.bytes,
        &mut on_progress,
    ) {
        let _ = std::fs::remove_dir_all(&work_dir);
        return Err(error).context("sorting BAM by barcode");
    }
    File::open(&staged)?.sync_all()?;
    let staged_identity = InputIdentity::read(&staged)?;
    state.output_bytes = Some(staged_identity.bytes);
    state.output_modified_ns = Some(staged_identity.modified_ns);
    write_sort_state(&state_path, &state_partial, &state)?;
    std::fs::rename(&staged, output)?;
    File::open(parent)?.sync_all()?;
    write_sort_receipt(&receipt_path, &input_identity, output, tag)?;
    cleanup_owned_sort_work(&work_dir, &input_identity, tag);
    let mut progress = SortProgress::new("sort_published", input_identity.bytes);
    progress.output_bytes = staged_identity.bytes;
    progress.stage_elapsed_seconds = preparation_started.elapsed().as_secs_f64();
    on_progress(progress);
    Ok(())
}

fn read_json_bounded<T: serde::de::DeserializeOwned>(path: &Path) -> anyhow::Result<T> {
    let file = File::open(path)?;
    anyhow::ensure!(file.metadata()?.len() <= 1_048_576, "sort state too large");
    Ok(serde_json::from_reader(file)?)
}

fn matches_file_stamp(path: &Path, bytes: u64, modified_ns: u128) -> anyhow::Result<bool> {
    match crate::count_checkpoint::InputIdentity::read(path) {
        Ok(identity) => Ok(identity.bytes == bytes && identity.modified_ns == modified_ns),
        Err(error)
            if error
                .downcast_ref::<std::io::Error>()
                .is_some_and(|e| e.kind() == std::io::ErrorKind::NotFound) =>
        {
            Ok(false)
        }
        Err(error) => Err(error),
    }
}

fn write_sort_state(
    path: &Path,
    partial: &Path,
    state: &impl serde::Serialize,
) -> anyhow::Result<()> {
    let mut file = std::fs::OpenOptions::new()
        .write(true)
        .create(true)
        .truncate(true)
        .open(partial)?;
    serde_json::to_writer(&mut file, state)?;
    file.sync_all()?;
    std::fs::rename(partial, path)?;
    File::open(path.parent().unwrap_or(Path::new(".")))?.sync_all()?;
    Ok(())
}

fn write_sort_receipt(
    path: &Path,
    input: &crate::count_checkpoint::InputIdentity,
    output: &Path,
    tag: &str,
) -> anyhow::Result<()> {
    #[derive(serde::Serialize)]
    struct Receipt<'a> {
        version: u32,
        input: &'a crate::count_checkpoint::InputIdentity,
        output: crate::count_checkpoint::InputIdentity,
        tag: &'a str,
    }

    let parent = path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let partial = path.with_extension(format!("partial-{:016x}", rand::random::<u64>()));
    let mut file = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&partial)?;
    serde_json::to_writer(
        &mut file,
        &Receipt {
            version: 1,
            input,
            output: crate::count_checkpoint::InputIdentity::read(output)?,
            tag,
        },
    )?;
    file.sync_all()?;
    std::fs::rename(partial, path)?;
    File::open(parent)?.sync_all()?;
    Ok(())
}

fn cleanup_owned_sort_work(
    work_dir: &Path,
    input: &crate::count_checkpoint::InputIdentity,
    tag: &str,
) {
    #[derive(serde::Deserialize)]
    struct SortState {
        version: u32,
        input: crate::count_checkpoint::InputIdentity,
        tag: String,
    }
    let state_path = work_dir.join("sort-state.json");
    if let Ok(state) = read_json_bounded::<SortState>(&state_path) {
        if state.version == 1 && state.input == *input && state.tag == tag {
            if let Err(error) = std::fs::remove_dir_all(work_dir) {
                log::warn!(
                    "Could not remove completed sort work {}: {error}",
                    work_dir.display()
                );
            }
        }
    }
}

#[cfg(all(test, feature = "bam"))]
mod tests {
    use super::*;
    use noodles_sam as sam;
    use noodles_sam::alignment::io::Write as _;

    #[test]
    fn failed_merge_cleans_spill_files() {
        let dir = tempfile::tempdir().unwrap();
        let input = dir.path().join("in.bam");
        write_bam(
            &input,
            &[("r0", Some("b")), ("r1", Some("a")), ("r2", Some("c"))],
        );
        let output = dir.path().join("is-a-directory");
        std::fs::create_dir(&output).unwrap();
        assert!(sort_bam_by_tag(&input, &output, "CB", 0, 1).is_err());
        assert!(std::fs::read_dir(dir.path())
            .unwrap()
            .flatten()
            .all(|e| !e.file_name().to_string_lossy().starts_with("cellsort_tmp_")));
    }

    #[test]
    fn publishes_a_completed_staged_sort_after_interruption() {
        use crate::count_checkpoint::InputIdentity;

        let dir = tempfile::tempdir().unwrap();
        let input = dir.path().join("in.bam");
        let output = dir.path().join("out.bam");
        let work = output.with_extension("bam.sort-work");
        let staged = work.join("sorted.bam");
        write_bam(&input, &[("r0", Some("b")), ("r1", Some("a"))]);
        std::fs::create_dir_all(&work).unwrap();
        sort_bam_by_tag(&input, &staged, "CB", 0, 1).unwrap();
        let input_id = InputIdentity::read(&input).unwrap();
        let staged_id = InputIdentity::read(&staged).unwrap();
        std::fs::write(
            work.join("sort-state.json"),
            serde_json::to_vec(&serde_json::json!({
                "version": 1,
                "input": input_id,
                "tag": "CB",
                "output_bytes": staged_id.bytes,
                "output_modified_ns": staged_id.modified_ns
            }))
            .unwrap(),
        )
        .unwrap();

        prepare_sorted_bam(&input, &output, "CB", 1, 1).unwrap();

        assert_eq!(read_keys(&output).len(), 2);
        assert!(output.with_extension("bam.sort.json").exists());
        assert!(!work.exists());
    }

    #[test]
    fn retries_cleanly_after_an_interrupted_sort() {
        let dir = tempfile::tempdir().unwrap();
        let input = dir.path().join("in.bam");
        let output = dir.path().join("out.bam");
        let work = output.with_extension("bam.sort-work");
        write_bam(&input, &[("r0", Some("b")), ("r1", Some("a"))]);
        std::fs::create_dir_all(work.join("spills")).unwrap();
        std::fs::write(work.join("spills/chunk_0.bam"), b"incomplete").unwrap();
        std::fs::write(
            work.join("sort-state.json"),
            serde_json::to_vec(&serde_json::json!({
                "version": 1,
                "input": crate::count_checkpoint::InputIdentity::read(&input).unwrap(),
                "tag": "CB",
                "output_bytes": null,
                "output_modified_ns": null
            }))
            .unwrap(),
        )
        .unwrap();

        prepare_sorted_bam(&input, &output, "CB", 1, 1).unwrap();

        assert_eq!(read_keys(&output).len(), 2);
        assert!(!work.exists());
    }

    #[test]
    fn raw_key_reads_every_tag_type_and_rejects_truncation() {
        let mut record = vec![0u8; 32];
        record[8] = 2; // name "r\0", no CIGAR, no sequence
        record.extend(b"r\0");
        record.extend(b"ABBs\x02\0\0\0\x01\0\x02\0NMi\xfb\xff\xff\xff");
        let key = |r: &[u8], t: &[u8; 2]| raw_key(r, *t).unwrap();
        assert_eq!(key(&record, b"NM"), SortKey::Present(b"-5".to_vec()));
        assert_eq!(key(&record, b"CB"), SortKey::Missing);
        record.extend(b"CBZACGT\0");
        assert_eq!(key(&record, b"CB"), SortKey::Present(b"ACGT".to_vec()));
        assert!(raw_key(&record[..record.len() - 1], *b"CB").is_err());
        assert!(raw_key(&record[..20], *b"CB").is_err());

        let mut truncated: &[u8] = b"\x40\0\0\0short";
        assert!(read_raw(&mut truncated, &mut Vec::new()).is_err());
    }

    #[test]
    fn many_runs_merge_with_bounded_fan_in() {
        let dir = tempfile::tempdir().unwrap();
        let input = dir.path().join("in.bam");
        let output = dir.path().join("out.bam");
        let names: Vec<_> = (0..70).map(|i| format!("read{i}")).collect();
        let records: Vec<_> = names
            .iter()
            .enumerate()
            .map(|(i, n)| (n.as_str(), Some(if i % 2 == 0 { "b" } else { "a" })))
            .collect();
        write_bam(&input, &records);
        let spills = dir.path().join("spills");
        sort_bam_by_tag_with_spill_dir(&input, &output, "CB", 0, 1, &spills, 0, &mut |_| {})
            .unwrap();
        let keys = read_keys(&output);
        assert_eq!(keys.len(), 70);
        assert_contiguous(&keys);
        // 70 one-record runs, fan-in 32: only the three merged groups remain
        assert_eq!(std::fs::read_dir(&spills).unwrap().count(), 3);
    }

    #[test]
    fn sort_receipt_reuses_only_unchanged_complete_outputs() {
        let dir = tempfile::tempdir().unwrap();
        let input = dir.path().join("in.bam");
        let output = dir.path().join("out.bam");
        write_bam(&input, &[("r", Some("b"))]);
        prepare_sorted_bam(&input, &output, "CB", 1, 1).unwrap();
        let modified = std::fs::metadata(&output).unwrap().modified().unwrap();
        prepare_sorted_bam(&input, &output, "CB", 1, 1).unwrap();
        assert_eq!(
            std::fs::metadata(&output).unwrap().modified().unwrap(),
            modified
        );
        std::fs::OpenOptions::new()
            .write(true)
            .open(&output)
            .unwrap()
            .set_len(12)
            .unwrap();
        assert!(prepare_sorted_bam(&input, &output, "CB", 1, 1).is_err());
        assert_eq!(std::fs::metadata(&output).unwrap().len(), 12);
    }

    fn cb_tag() -> Tag {
        Tag::from([b'C', b'B'])
    }

    /// Write a BAM at `path` with one unmapped record per `(name, cb)`. `cb`
    /// of `None` writes a record with no CB tag.
    fn write_bam(path: &Path, records: &[(&str, Option<&str>)]) {
        let header = sam::Header::default();
        let mut writer = bam_writer(File::create(path).unwrap(), 1, SPILL_COMPRESSION);
        writer.write_header(&header).unwrap();
        let tag = cb_tag();
        for (name, cb) in records {
            let mut r = RecordBuf::default();
            *r.name_mut() = Some(name.as_bytes().to_vec().into());
            if let Some(cb) = cb {
                r.data_mut()
                    .insert(tag, Value::String(cb.to_string().into()));
            }
            writer.write_alignment_record(&header, &r).unwrap();
        }
        finish_bam(writer).unwrap();
    }

    /// Read back the CB key of every record, in file order.
    fn read_keys(path: &Path) -> Vec<SortKey> {
        let mut reader = File::open(path).map(bam::io::Reader::new).unwrap();
        let header = reader.read_header().unwrap();
        let tag = cb_tag();
        let mut out = Vec::new();
        let mut rec = RecordBuf::default();
        while reader.read_record_buf(&header, &mut rec).unwrap() != 0 {
            out.push(extract_key(&rec, &tag));
        }
        out
    }

    /// Assert no key value reappears after a different value intervened.
    fn assert_contiguous(keys: &[SortKey]) {
        let mut closed: Vec<SortKey> = Vec::new();
        let mut prev: Option<&SortKey> = None;
        for k in keys {
            if prev != Some(k) {
                if let Some(p) = prev {
                    closed.push(p.clone());
                }
                assert!(
                    !closed.contains(k),
                    "key reappeared non-contiguously after a different key"
                );
            }
            prev = Some(k);
        }
    }

    #[test]
    fn sorts_small_bam_contiguous_by_cb() {
        let dir = tempfile::tempdir().unwrap();
        let input = dir.path().join("in.bam");
        let output = dir.path().join("out.bam");
        write_bam(
            &input,
            &[
                ("r0", Some("AAA")),
                ("r1", Some("BBB")),
                ("r2", Some("AAA")),
                ("r3", Some("CCC")),
                ("r4", Some("BBB")),
                ("r5", Some("AAA")),
            ],
        );
        // Large budget → single-chunk fast path.
        sort_bam_by_tag(&input, &output, "CB", 1024, 2).unwrap();
        let keys = read_keys(&output);
        assert_eq!(keys.len(), 6);
        assert_contiguous(&keys);
    }

    #[test]
    fn spills_and_merges_when_budget_tiny() {
        let dir = tempfile::tempdir().unwrap();
        let input = dir.path().join("in.bam");
        let output = dir.path().join("out.bam");
        write_bam(
            &input,
            &[
                ("r0", Some("AAA")),
                ("r1", Some("BBB")),
                ("r2", Some("AAA")),
                ("r3", Some("CCC")),
                ("r4", Some("BBB")),
                ("r5", Some("AAA")),
            ],
        );
        // Budget 0 → at least one chunk per record → forces the merge path.
        sort_bam_by_tag(&input, &output, "CB", 0, 1).unwrap();
        let keys = read_keys(&output);
        assert_eq!(keys.len(), 6, "record count must be preserved");
        assert_contiguous(&keys);
    }

    #[test]
    fn records_missing_cb_form_trailing_group() {
        let dir = tempfile::tempdir().unwrap();
        let input = dir.path().join("in.bam");
        let output = dir.path().join("out.bam");
        write_bam(
            &input,
            &[
                ("r0", Some("BBB")),
                ("r1", None),
                ("r2", Some("AAA")),
                ("r3", None),
                ("r4", Some("BBB")),
            ],
        );
        sort_bam_by_tag(&input, &output, "CB", 0, 1).unwrap();
        let keys = read_keys(&output);
        assert_eq!(keys.len(), 5);
        assert_contiguous(&keys);
        // The two missing-tag records must be the final two.
        assert_eq!(keys[3], SortKey::Missing);
        assert_eq!(keys[4], SortKey::Missing);
    }

    #[test]
    fn empty_bam_roundtrips() {
        let dir = tempfile::tempdir().unwrap();
        let input = dir.path().join("in.bam");
        let output = dir.path().join("out.bam");
        write_bam(&input, &[]);
        sort_bam_by_tag(&input, &output, "CB", 1024, 1).unwrap();
        assert!(read_keys(&output).is_empty());
    }

    #[test]
    fn key_ordering_total() {
        let a = SortKey::Present(b"AAA".to_vec());
        let b = SortKey::Present(b"BBB".to_vec());
        assert!(a < b);
        assert!(b < SortKey::Missing);
        assert!(a < SortKey::Missing);
        assert_eq!(a, SortKey::Present(b"AAA".to_vec()));
    }

    /// Single pass over a BAM: per-CB record counts, total records, and whether
    /// every CB value forms a single contiguous run (the only property the
    /// downstream counter relies on).
    fn cb_group_counts(path: &Path) -> (std::collections::HashMap<SortKey, u64>, u64, bool) {
        use std::collections::{HashMap, HashSet};
        let mut reader = File::open(path).map(bam::io::Reader::new).unwrap();
        let header = reader.read_header().unwrap();
        let tag = cb_tag();
        let mut counts: HashMap<SortKey, u64> = HashMap::new();
        let mut total: u64 = 0;
        let mut closed: HashSet<SortKey> = HashSet::new();
        let mut current: Option<SortKey> = None;
        let mut contiguous = true;
        let mut rec = RecordBuf::default();
        while reader.read_record_buf(&header, &mut rec).unwrap() != 0 {
            let key = extract_key(&rec, &tag);
            *counts.entry(key.clone()).or_insert(0) += 1;
            total += 1;
            if current.as_ref() != Some(&key) {
                if let Some(prev) = current.take() {
                    closed.insert(prev);
                }
                if closed.contains(&key) {
                    contiguous = false;
                }
                current = Some(key);
            }
        }
        (counts, total, contiguous)
    }

    /// End-to-end parity against a real `samtools sort -t CB` output. Compares
    /// the pure-Rust sort of the 1.8 GB fixture to the checked-in samtools
    /// ground truth: identical per-CB read counts, identical total, and CB
    /// contiguity in both. Ignored by default (needs the large fixtures and
    /// minutes of runtime); run with:
    ///   cargo test --release --features bam -- --ignored --nocapture e2e_matches_samtools
    #[test]
    #[ignore = "requires the large real BAM fixtures in tests/; run with --ignored"]
    fn e2e_matches_samtools_grouping() {
        let manifest = env!("CARGO_MANIFEST_DIR");
        let input = Path::new(manifest).join("tests/p395aWT1_velocyto_sample_tag_04.bam");
        let truth =
            Path::new(manifest).join("tests/cellsorted_p395aWT1_velocyto_sample_tag_04.bam");
        if !input.exists() || !truth.exists() {
            eprintln!("skipping e2e: fixtures not present ({})", input.display());
            return;
        }

        let dir = tempfile::tempdir().unwrap();
        let mine = dir.path().join("mine_cellsorted.bam");
        // ~1 GB per-chunk budget on a 1.8 GB BAM → forces the spill+merge path.
        // Time the sort alone (the read-back below dominates total test time and
        // is single-threaded, so it would mask the multithreaded-writer speedup).
        let t0 = std::time::Instant::now();
        sort_bam_by_tag(&input, &mine, "CB", 1024, 16).unwrap();
        eprintln!(
            "pure-Rust sort (16 BGZF workers) wall time: {:.1} s",
            t0.elapsed().as_secs_f64()
        );

        let (mine_counts, mine_total, mine_contig) = cb_group_counts(&mine);
        let (truth_counts, truth_total, truth_contig) = cb_group_counts(&truth);

        eprintln!(
            "rust: {mine_total} reads / {} barcodes (contiguous={mine_contig})",
            mine_counts.len()
        );
        eprintln!(
            "samtools: {truth_total} reads / {} barcodes (contiguous={truth_contig})",
            truth_counts.len()
        );

        assert!(mine_contig, "pure-Rust output is not contiguous by CB");
        assert!(
            truth_contig,
            "samtools ground truth is not contiguous by CB"
        );
        assert_eq!(
            mine_total, truth_total,
            "total record count differs (rust {mine_total} vs samtools {truth_total})"
        );
        assert_eq!(
            mine_counts, truth_counts,
            "per-CB read counts differ between rust and samtools"
        );
    }
}
