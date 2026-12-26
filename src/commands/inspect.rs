//! Describes a BAM before counting: what the file is, what would spoil a run and
//! which command to use. Reads are sampled from across the whole file.

use clap::Args;

/// Describe a BAM, warn about what would spoil a run and print the command
#[derive(Args)]
pub struct InspectArgs {
    /// Enable verbose (debug) logging
    #[arg(short, long)]
    pub verbose: bool,

    /// BAM file to inspect
    pub bamfile: String,
    /// Uncompressed GTF: also check contig names and read strand against genes
    pub gtffile: Option<String>,
    /// Roughly how many reads to sample from across the file; a small file is read whole
    #[arg(long, default_value_t = 200_000)]
    pub reads: usize,
}

/// Prints the report for one BAM.
#[cfg(feature = "bam")]
pub fn inspect(args: InspectArgs) -> anyhow::Result<()> {
    let text = bam::report(&args.bamfile, args.gtffile.as_deref(), args.reads)?;
    // A closed pipe (`| head`) is not an error.
    let _ = std::io::Write::write_all(&mut std::io::stdout(), text.as_bytes());
    Ok(())
}

/// Returns an error when Scindere is built without BAM support.
#[cfg(not(feature = "bam"))]
pub fn inspect(_args: InspectArgs) -> anyhow::Result<()> {
    anyhow::bail!("BAM support required. Recompile with: cargo build --features bam")
}

#[cfg(feature = "bam")]
pub(crate) use bam::detect_five_prime;

#[cfg(feature = "bam")]
mod bam {
    use crate::counter::normalize_chrom;
    use crate::transcript_model::TranscriptModel;
    use anyhow::Context;
    use noodles_csi::binning_index::{BinningIndex, ReferenceSequence};
    use noodles_sam::alignment::record::cigar::op::Kind;
    use noodles_sam::alignment::record_buf::data::field::Value;
    use noodles_sam::alignment::RecordBuf;
    use std::collections::{BTreeMap, BTreeSet, HashMap};
    use std::fmt::Write as _;
    use std::fs::File;
    use std::io::{BufRead, Read, Seek, SeekFrom};
    use std::path::Path;

    /// The counting option for 5' libraries; change it here if it is renamed.
    const FIVE_PRIME_FLAG: &str = "--five-prime";
    /// Files up to this size are read whole.
    const WHOLE_FILE_BYTES: u64 = 32 << 20;
    const PLACES: u64 = 400;
    /// Reads sampled to find the strand of a run; `inspect`'s default.
    const SAMPLE_READS: usize = 200_000;
    /// Typical compressed size of a read, to turn `--reads` into bytes per place.
    const BYTES_PER_READ: u64 = 64;
    /// Inflated bytes searched for the first record at a place.
    const SEARCH_BYTES: usize = 128 << 10;
    /// Tags listed one per line; the first two are always shown.
    const NAMED_TAGS: [(&str, &str); 13] = [
        ("CB", "cell barcode, corrected"),
        ("UB", "UMI, corrected"),
        ("CR", "cell barcode, raw"),
        ("UR", "UMI, raw"),
        ("MA", "UMI, corrected (BD)"),
        ("XC", "cell barcode (Drop-seq)"),
        ("XM", "UMI (Drop-seq)"),
        ("GX", "gene ID"),
        ("GN", "gene name"),
        ("RE", "exon / intron / intergenic"),
        ("NH", "number of places a read maps"),
        ("CN", "putative cell (BD)"),
        ("ST", "sample tag"),
    ];

    /// Merged exon intervals per contig, forward strand first.
    type Exons = HashMap<String, [Vec<(i64, i64)>; 2]>;

    #[derive(Default)]
    struct Stats {
        records: u64,
        unmapped: u64,
        secondary: u64,
        supplementary: u64,
        /// Mapped primary records; the fields below count only these.
        mapped: u64,
        multi: u64,
        has_nh: u64,
        duplicate: u64,
        paired: u64,
        spliced: u64,
        clipped: u64,
        mito: u64,
        integer_cb: u64,
        putative: u64,
        read_len: BTreeMap<usize, u64>,
        tags: BTreeMap<[u8; 2], u64>,
        /// Barcode and UMI lengths per tag.
        lengths: BTreeMap<([u8; 2], usize), u64>,
        region: BTreeMap<u8, u64>,
        on_gtf_contig: u64,
        in_exon: u64,
        sense: u64,
        antisense: u64,
        last_position: (usize, usize),
        out_of_order: u64,
        unreadable: u64,
    }

    struct Contigs {
        names: Vec<String>,
        lengths: Vec<usize>,
    }

    impl Stats {
        fn add(&mut self, record: &RecordBuf, contigs: &Contigs, exons: Option<&Exons>) {
            let flags = record.flags();
            self.records += 1;
            let tid = record.reference_sequence_id();
            let start = record.alignment_start().map_or(0, usize::from);
            if let Some(tid) = tid {
                self.out_of_order += u64::from((tid, start) < self.last_position);
                self.last_position = (tid, start);
            }
            if flags.is_unmapped() {
                self.unmapped += 1;
                return;
            }
            if flags.is_secondary() {
                self.secondary += 1;
                return;
            }
            if flags.is_supplementary() {
                self.supplementary += 1;
                return;
            }
            self.mapped += 1;
            self.duplicate += u64::from(flags.is_duplicate());
            self.paired += u64::from(flags.is_segmented());
            *self.read_len.entry(record.sequence().len()).or_default() += 1;

            for (tag, value) in record.data().iter() {
                // STARsolo writes `-` for "no barcode".
                if matches!(value, Value::String(s) if AsRef::<[u8]>::as_ref(s) == b"-") {
                    continue;
                }
                let tag: [u8; 2] = *tag.as_ref();
                *self.tags.entry(tag).or_default() += 1;
                match (&tag, value) {
                    (b"NH", v) => {
                        self.has_nh += 1;
                        self.multi += u64::from(v.as_int().is_some_and(|n| n > 1));
                    }
                    (b"CB" | b"CR" | b"XC" | b"UB" | b"UR" | b"MA" | b"XM", Value::String(s)) => {
                        let text = String::from_utf8_lossy(s.as_ref());
                        let barcode = text.split_once('-').map_or(&*text, |(bc, _)| bc);
                        *self.lengths.entry((tag, barcode.len())).or_default() += 1;
                    }
                    (b"CB", v) => self.integer_cb += u64::from(v.as_int().is_some()),
                    (b"CN", Value::String(s)) => {
                        self.putative += u64::from(AsRef::<[u8]>::as_ref(s) == b"T");
                    }
                    (b"RE", Value::Character(c)) => *self.region.entry(*c).or_default() += 1,
                    _ => {}
                }
            }

            // Aligned blocks on the reference, 1-based and inclusive.
            let mut blocks: Vec<(i64, i64)> = Vec::new();
            let (mut at, mut spliced, mut clipped) = (start as i64, false, false);
            for op in record.cigar().as_ref() {
                let len = op.len() as i64;
                match op.kind() {
                    Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                        blocks.push((at, at + len - 1));
                        at += len;
                    }
                    Kind::Deletion => at += len,
                    Kind::Skip => {
                        spliced = true;
                        at += len;
                    }
                    Kind::SoftClip => clipped = true,
                    _ => {}
                }
            }
            self.spliced += u64::from(spliced);
            self.clipped += u64::from(clipped);

            let Some(name) = tid.and_then(|t| contigs.names.get(t)) else {
                return;
            };
            let name = normalize_chrom(name);
            self.mito += u64::from(name == "MT");
            let Some(strands) = exons.and_then(|e| e.get(&name)) else {
                return;
            };
            self.on_gtf_contig += 1;
            let hit = |intervals: &[(i64, i64)]| {
                blocks.iter().any(|&(from, to)| {
                    let i = intervals.partition_point(|iv| iv.1 < from);
                    intervals.get(i).is_some_and(|iv| iv.0 <= to)
                })
            };
            let (forward, reverse) = (hit(&strands[0]), hit(&strands[1]));
            self.in_exon += u64::from(forward || reverse);
            // Genes on both strands say nothing, and of a pair only mate 2 is
            // used: it is the cDNA read in 10x libraries.
            if forward != reverse && !(flags.is_segmented() && flags.is_first_segment()) {
                if forward != flags.is_reverse_complemented() {
                    self.sense += 1;
                } else {
                    self.antisense += 1;
                }
            }
        }
    }

    /// Where the inflated bytes of `buf` start a run of plausible BAM records.
    // shortcut: a guess from three records, and reads longer than a window are
    // missed; take exact offsets from the `.bai` if long reads ever matter.
    fn find_record(buf: &[u8], lengths: &[usize]) -> Option<usize> {
        // Returns the offset after the record at `at`, if it looks like one.
        let next = |at: usize| -> Option<usize> {
            let head = buf.get(at..at + 36)?;
            let int =
                |i: usize| i32::from_le_bytes([head[i], head[i + 1], head[i + 2], head[i + 3]]);
            let (size, tid, pos, seq) = (int(0), int(4), int(8), int(20));
            let name = head[12] as usize;
            let cigar = u16::from_le_bytes([head[16], head[17]]) as usize;
            let contig = |id: i32| id == -1 || (id >= 0 && (id as usize) < lengths.len());
            let on_contig = pos >= -1
                && (tid < 0 || (pos as i64) < lengths.get(tid as usize).map_or(0, |&l| l as i64));
            if !(32..=1 << 24).contains(&size)
                || !contig(tid)
                || !on_contig
                || !contig(int(24))
                || int(28) < -1
                || name < 2
                || !(0..=1 << 24).contains(&seq)
                || 32 + name + 4 * cigar + (seq as usize).div_ceil(2) + seq as usize > size as usize
            {
                return None;
            }
            if let Some(read_name) = buf.get(at + 36..at + 36 + name) {
                let (last, text) = read_name.split_last()?;
                if *last != 0 || !text.iter().all(u8::is_ascii_graphic) {
                    return None;
                }
            }
            Some(at + 4 + size as usize)
        };
        (0..buf.len().min(SEARCH_BYTES)).find(|&at| {
            let mut here = at;
            (0..3).all(|_| {
                if here >= buf.len().saturating_sub(36) && here > at {
                    return true;
                }
                next(here).map(|n| here = n).is_some()
            })
        })
    }

    /// Offset of the first BGZF block header at or after `from`.
    fn next_block(file: &mut File, from: u64) -> anyhow::Result<Option<u64>> {
        file.seek(SeekFrom::Start(from))?;
        let mut chunk = Vec::new();
        file.take(3 << 16).read_to_end(&mut chunk)?;
        let is_header = |b: &[u8]| {
            b.len() >= 18 && b[..4] == [0x1f, 0x8b, 8, 4] && b[10..16] == [6, 0, b'B', b'C', 2, 0]
        };
        Ok((0..chunk.len())
            .find(|&i| {
                // The block after it must start a header too, unless out of sight.
                is_header(&chunk[i..]) && {
                    let size = u16::from_le_bytes([chunk[i + 16], chunk[i + 17]]) as usize + 1;
                    chunk.get(i + size..i + size + 18).is_none_or(is_header)
                }
            })
            .map(|i| from + i as u64))
    }

    /// Inflates the blocks starting in the `span` compressed bytes at `block`, and
    /// one more to finish the last record. Returns the bytes, how many of them
    /// belong to the span and the compressed size of the span.
    fn inflate(path: &str, block: u64, span: u64) -> anyhow::Result<(Vec<u8>, usize, u64)> {
        let mut file = File::open(path)?;
        file.seek(SeekFrom::Start(block))?;
        let mut reader = noodles_bgzf::io::Reader::new(file);
        let mut buf = Vec::new();
        let (mut in_span, mut compressed) = (0, 0);
        loop {
            // A damaged or cut block ends the window with what was read before it.
            let n = match reader.fill_buf() {
                Ok([]) => break,
                Ok(data) => {
                    buf.extend_from_slice(data);
                    data.len()
                }
                Err(e) if buf.is_empty() => return Err(e.into()),
                Err(_) => break,
            };
            reader.consume(n);
            if compressed >= span {
                break;
            }
            in_span = buf.len();
            compressed = reader.get_ref().stream_position()? - block;
        }
        Ok((buf, in_span, compressed))
    }

    struct Sample {
        stats: Stats,
        /// Places looked at; 0 when the whole file was read.
        places: u64,
        /// Reads in the file, estimated unless the whole file was read.
        total: u64,
    }

    /// Reads a small file whole, otherwise equal stretches of bytes spread evenly
    /// over it, so every read has about the same chance to be seen.
    fn sample(
        path: &str,
        reads: usize,
        whole_below: u64,
        contigs: &Contigs,
        header: &noodles_sam::Header,
        exons: Option<&Exons>,
    ) -> anyhow::Result<Sample> {
        let size = std::fs::metadata(path)?.len();
        let mut reader = noodles_bam::io::Reader::new(File::open(path)?);
        reader.read_header()?;
        let first = reader.get_ref().virtual_position();
        let mut stats = Stats::default();
        let mut record = RecordBuf::default();

        if size <= whole_below.max((reads as u64).saturating_mul(150)) {
            loop {
                match reader.read_record_buf(header, &mut record) {
                    Ok(0) => break,
                    Ok(_) => stats.add(&record, contigs, exons),
                    Err(_) => {
                        stats.unreadable += 1;
                        break;
                    }
                }
            }
            return Ok(Sample {
                total: stats.records,
                stats,
                places: 0,
            });
        }

        let start = first.compressed();
        // About 500 reads a place, so a small `--reads` reads less.
        let places = (reads as u64 / 500).clamp(1, PLACES);
        let span = (reads as u64 / places).saturating_mul(BYTES_PER_READ);
        let mut file = File::open(path)?;
        let mut compressed = 0;
        for place in 0..places {
            let target = start + (size - start) * place / places;
            let (block, skip) = if place == 0 {
                (start, usize::from(first.uncompressed()))
            } else {
                match next_block(&mut file, target)? {
                    Some(block) => (block, 0),
                    None => {
                        stats.unreadable += 1;
                        continue;
                    }
                }
            };
            let Ok((buf, in_span, used)) = inflate(path, block, span) else {
                stats.unreadable += 1;
                continue;
            };
            let from = if place == 0 {
                Some(skip)
            } else {
                find_record(&buf, &contigs.lengths)
            };
            // The last places can fall in the empty end-of-file block.
            let Some(from) = from else {
                stats.unreadable += u64::from(!buf.is_empty());
                continue;
            };
            compressed += used;
            let mut window = noodles_bam::io::Reader::from(&buf[from..]);
            // Records starting inside the span.
            while buf.len() - window.get_ref().len() < in_span {
                match window.read_record_buf(header, &mut record) {
                    Ok(0) => break,
                    Ok(_) => stats.add(&record, contigs, exons),
                    // The window ends in the middle of a record.
                    Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => break,
                    Err(_) => {
                        stats.unreadable += 1;
                        break;
                    }
                }
            }
        }
        let total =
            (stats.records as f64 * (size - start) as f64 / compressed.max(1) as f64) as u64;
        Ok(Sample {
            stats,
            places,
            total,
        })
    }

    /// Mapped and total read counts from the `.bai`, when there is a usable one.
    fn index_counts(path: &str, contigs: usize) -> Option<(u64, u64)> {
        let index = [
            format!("{path}.bai"),
            Path::new(path).with_extension("bai").display().to_string(),
        ]
        .into_iter()
        .find_map(|p| noodles_bam::bai::fs::read(p).ok())?;
        if index.reference_sequences().len() != contigs {
            return None;
        }
        let (mut mapped, mut unmapped) = (0, index.unplaced_unmapped_record_count().unwrap_or(0));
        for reference in index.reference_sequences() {
            if let Some(counts) = reference.metadata() {
                mapped += counts.mapped_record_count();
                unmapped += counts.unmapped_record_count();
            }
        }
        (mapped + unmapped > 0).then_some((mapped, mapped + unmapped))
    }

    /// Sorts and merges each strand's intervals.
    fn merge(exons: &mut Exons) {
        for intervals in exons.values_mut().flatten() {
            intervals.sort_unstable();
            intervals.dedup_by(|next, kept| {
                let overlaps = next.0 <= kept.1;
                if overlaps {
                    kept.1 = kept.1.max(next.1);
                }
                overlaps
            });
        }
    }

    /// Least reads in exons, and least share of them one way, to call a strand.
    const MIN_STRANDED: u64 = 50;
    const STRAND_PERCENT: u64 = 70;

    /// `Some(true)` when reads oppose their genes (10x 5'), `None` when unclear.
    fn call_strand(sense: u64, antisense: u64) -> Option<bool> {
        let total = sense + antisense;
        let most = sense.max(antisense);
        (total >= MIN_STRANDED && most * 100 >= total * STRAND_PERCENT).then_some(antisense > sense)
    }

    /// The strand to count with: `forced` if given, else what a sample of the
    /// reads says against the exons of the loaded GTF. Unclear means forward.
    pub(crate) fn detect_five_prime(
        paths: &[String],
        annotations: &HashMap<String, BTreeMap<String, TranscriptModel>>,
        forced: Option<bool>,
    ) -> anyhow::Result<bool> {
        let mut exons = Exons::new();
        for (chromstrand, models) in annotations {
            let (chrom, strand) =
                match (chromstrand.strip_suffix('+'), chromstrand.strip_suffix('-')) {
                    (Some(chrom), _) => (chrom, 0),
                    (_, Some(chrom)) => (chrom, 1),
                    _ => continue,
                };
            exons.entry(chrom.to_string()).or_default()[strand].extend(
                models
                    .values()
                    .flat_map(|m| &m.list_features)
                    .filter(|f| f.kind == b'e')
                    .map(|f| (f.start, f.end)),
            );
        }
        merge(&mut exons);
        let (mut sense, mut antisense, mut records) = (0, 0, 0);
        // Several BAMs (`-c`): read on until the sample is as large as for one.
        for path in paths {
            let (header, contigs) = open_header(path)?;
            let s = sample(
                path,
                SAMPLE_READS,
                WHOLE_FILE_BYTES,
                &contigs,
                &header,
                Some(&exons),
            )?
            .stats;
            sense += s.sense;
            antisense += s.antisense;
            records += s.records;
            if records >= SAMPLE_READS as u64 {
                break;
            }
        }
        let total = sense + antisense;
        let shares = format!(
            "{} sense, {} antisense of {total} sampled reads in exons",
            percent(sense, total).trim(),
            percent(antisense, total).trim()
        );
        log::info!("Read strand against the GTF: {shares}");
        let called = call_strand(sense, antisense);
        let name = |five| {
            if five {
                "antisense (10x 5')"
            } else {
                "sense (10x 3')"
            }
        };
        match (forced, called) {
            (Some(five), Some(seen)) if five != seen => log::warn!(
                "Counting {} as set, but the reads look {}: check the library and GTF",
                name(five),
                name(seen)
            ),
            (None, None) => log::warn!(
                "Strand unclear ({shares}); counting sense (10x 3'). \
                 Pass --five-prime or --forward-strand to choose"
            ),
            _ => {}
        }
        let five = forced.or(called).unwrap_or(false);
        log::info!("Counting reads as {}", name(five));
        Ok(five)
    }

    fn open_header(path: &str) -> anyhow::Result<(noodles_sam::Header, Contigs)> {
        let header = noodles_bam::io::Reader::new(
            File::open(path).with_context(|| format!("Opening {path}"))?,
        )
        .read_header()
        .with_context(|| format!("Reading the BAM header of {path} (is it a BAM file?)"))?;
        let contigs = Contigs {
            names: header
                .reference_sequences()
                .keys()
                .map(|name| name.to_string())
                .collect(),
            lengths: header
                .reference_sequences()
                .values()
                .map(|contig| contig.length().get())
                .collect(),
        };
        Ok((header, contigs))
    }

    /// Exon intervals of a GTF, or `None` when it is compressed.
    fn read_exons(path: &str) -> anyhow::Result<Option<Exons>> {
        let open = || File::open(path).with_context(|| format!("Opening GTF {path}"));
        let mut magic = Vec::new();
        open()?.take(2).read_to_end(&mut magic)?;
        if magic == [0x1f, 0x8b] {
            return Ok(None);
        }
        let mut reader = std::io::BufReader::with_capacity(1 << 20, open()?);
        let mut exons = Exons::new();
        let mut line = String::new();
        while reader.read_line(&mut line)? != 0 {
            let fields: Vec<&str> = line.splitn(8, '\t').collect();
            if fields.len() > 6 && fields[2] == "exon" && !line.starts_with('#') {
                if let (Ok(start), Ok(end)) = (fields[3].parse(), fields[4].parse()) {
                    exons.entry(normalize_chrom(fields[0])).or_default()
                        [usize::from(fields[6] == "-")]
                    .push((start, end));
                }
            }
            line.clear();
        }
        merge(&mut exons);
        anyhow::ensure!(!exons.is_empty(), "no exon lines in GTF {path}");
        Ok(Some(exons))
    }

    fn percent(part: u64, whole: u64) -> String {
        let value = 100.0 * part as f64 / whole.max(1) as f64;
        if part > 0 && value < 0.1 {
            " <0.1 %".to_string()
        } else {
            format!("{value:5.1} %")
        }
    }

    fn grouped(n: u64) -> String {
        match n {
            0..=999_999 => {
                let digits = n.to_string();
                let mut out = String::new();
                for (i, c) in digits.chars().enumerate() {
                    if i > 0 && (digits.len() - i).is_multiple_of(3) {
                        out.push(',');
                    }
                    out.push(c);
                }
                out
            }
            _ => format!("{:.1} million", n as f64 / 1e6),
        }
    }

    /// The most frequent key of a histogram.
    fn mode(histogram: impl Iterator<Item = (usize, u64)>) -> Option<usize> {
        histogram.max_by_key(|&(_, n)| n).map(|(len, _)| len)
    }

    fn quoted(text: &str) -> String {
        if text
            .chars()
            .all(|c| c.is_ascii_alphanumeric() || "/._-+=:,".contains(c))
        {
            text.to_string()
        } else {
            format!("'{}'", text.replace('\'', r"'\''"))
        }
    }

    /// Lays a command out over lines of at most 80 columns where it can.
    fn command(parts: &[String]) -> String {
        let mut out = String::from("   ");
        let mut width = out.len();
        for part in parts {
            if width + part.len() + 3 > 80 && width > 6 {
                out.push_str(" \\\n     ");
                width = 5;
            }
            out.push(' ');
            out.push_str(part);
            width += part.len() + 1;
        }
        out
    }

    fn header_field<'a, K: AsRef<[u8; 2]> + 'a, V: ToString + 'a>(
        fields: impl IntoIterator<Item = (&'a K, &'a V)>,
        tag: &[u8; 2],
    ) -> String {
        fields
            .into_iter()
            .find(|(t, _)| AsRef::<[u8; 2]>::as_ref(*t) == tag)
            .map(|(_, v)| v.to_string())
            .unwrap_or_default()
    }

    pub(super) fn report(path: &str, gtf: Option<&str>, reads: usize) -> anyhow::Result<String> {
        report_sampling(path, gtf, reads, WHOLE_FILE_BYTES)
    }

    fn report_sampling(
        path: &str,
        gtf: Option<&str>,
        reads: usize,
        whole_below: u64,
    ) -> anyhow::Result<String> {
        anyhow::ensure!(reads > 0, "--reads must be positive");
        let size = std::fs::metadata(path)
            .with_context(|| format!("Opening {path}"))?
            .len();
        let (header, contigs) = open_header(path)?;
        let exons = gtf.map(read_exons).transpose()?;
        let exons_ref = exons.as_ref().and_then(Option::as_ref);
        let Sample {
            stats: s,
            places,
            total,
        } = sample(path, reads, whole_below, &contigs, &header, exons_ref)?;
        let index = index_counts(path, contigs.names.len());

        let mut out = String::new();
        let mut warnings: Vec<String> = Vec::new();
        macro_rules! line {
            ($($t:tt)*) => {{
                let _ = writeln!(out, $($t)*);
            }};
        }
        macro_rules! row {
            ($label:expr, $($t:tt)*) => {
                line!("  {:<22}{}", $label, format!($($t)*))
            };
        }

        let size_text = if size >= 1_000_000_000 {
            format!("{:.1} GB", size as f64 / 1e9)
        } else {
            format!("{:.1} MB", size as f64 / 1e6)
        };
        let total_text = match index {
            Some((_, total)) => grouped(total),
            None if places > 0 => format!("about {}", grouped(total)),
            None => grouped(total),
        };
        line!("scindere inspect  {path}");
        line!("{size_text}, {total_text} reads");
        if places > 0 {
            line!(
                "Sampled {} reads from {places} places across the whole file.",
                grouped(s.records)
            );
        } else {
            line!("Read the whole file.");
        }

        // ── File ──────────────────────────────────────────────────────────
        let order = header
            .header()
            .map(|h| header_field(h.other_fields(), b"SO"))
            .filter(|so| !so.is_empty())
            .unwrap_or_else(|| "not stated".to_string());
        let comments: Vec<String> = header.comments().iter().map(|c| c.to_string()).collect();
        let programs: Vec<(String, String, String)> = header
            .programs()
            .as_ref()
            .values()
            .map(|p| {
                let f = p.other_fields();
                (
                    header_field(f, b"PN"),
                    header_field(f, b"VN"),
                    header_field(f, b"CL"),
                )
            })
            .collect();
        let cell_ranger = comments.iter().any(|c| c.starts_with("10x_bam_to_fastq"))
            || programs.iter().any(|p| p.2.contains("cellranger"));
        let mut made_by: Vec<String> = Vec::new();
        if cell_ranger {
            let version = programs.iter().find_map(|p| {
                let rest = &p.2[p.2.find("cellranger-")? + "cellranger-".len()..];
                let v: String = rest
                    .chars()
                    .take_while(|c| c.is_ascii_digit() || *c == '.')
                    .collect();
                (!v.is_empty()).then_some(v)
            });
            made_by.push(format!("Cell Ranger {}", version.unwrap_or_default()));
        }
        const ALIGNERS: [&str; 7] = [
            "star", "hisat2", "minimap2", "bwa", "bowtie2", "tophat", "subjunc",
        ];
        if let Some(p) = programs
            .iter()
            .find(|p| ALIGNERS.contains(&p.0.to_lowercase().as_str()))
        {
            let solo = if p.2.contains("--soloType") {
                " (STARsolo)"
            } else {
                ""
            };
            made_by.push(format!("{} {}{solo}", p.0, p.1));
        }
        if made_by.is_empty() {
            let mut names: Vec<&str> = programs
                .iter()
                .map(|p| p.0.as_str())
                .filter(|n| !n.is_empty())
                .collect();
            names.dedup();
            made_by.push(if names.is_empty() {
                "not recorded in the header".to_string()
            } else {
                names.join(", ")
            });
        }
        let chr = contigs.names.iter().any(|n| n.starts_with("chr"));
        let chromosome_1 = contigs
            .names
            .iter()
            .position(|n| normalize_chrom(n) == "1")
            .map(|i| contigs.lengths[i]);
        let genome = match chromosome_1 {
            Some(248_956_422) => "human GRCh38",
            Some(249_250_621) => "human GRCh37/hg19",
            Some(195_154_279) => "mouse GRCm39",
            Some(195_471_971) => "mouse GRCm38/mm10",
            _ => "unrecognised genome",
        };
        let sorted = s.out_of_order == 0;
        line!("\nFILE");
        row!(
            "sorted by position",
            "{} (header: {order})",
            if sorted { "yes" } else { "NO" }
        );
        row!("made by", "{}", made_by.join(", "));
        row!("genome", "{genome}");
        row!(
            "contigs",
            "{}, {:.2} Gb, named like {}",
            contigs.names.len(),
            contigs.lengths.iter().sum::<usize>() as f64 / 1e9,
            if chr { "chr1" } else { "1" }
        );

        // ── Reads ─────────────────────────────────────────────────────────
        let unique = s.mapped - s.multi;
        line!("\nREADS");
        match index {
            Some((mapped, total)) => row!("mapped", "{} (from the index)", percent(mapped, total)),
            None => row!("mapped", "{}", percent(s.records - s.unmapped, s.records)),
        }
        if s.has_nh > 0 {
            row!(
                "  one place only",
                "{} of all reads",
                percent(unique, s.records)
            );
            row!(
                "  several places",
                "{} of all reads",
                percent(s.multi, s.records)
            );
        } else {
            row!("  one place only", "unknown: no NH tag");
        }
        row!(
            "secondary, suppl.",
            "{}, {}",
            percent(s.secondary, s.records).trim(),
            percent(s.supplementary, s.records).trim()
        );
        let length = mode(s.read_len.iter().map(|(&l, &n)| (l, n))).unwrap_or(0);
        let shortest = s.read_len.keys().next().copied().unwrap_or(0);
        let longest = s.read_len.keys().next_back().copied().unwrap_or(0);
        let range = if shortest == longest {
            String::new()
        } else {
            format!(" (from {shortest} to {longest})")
        };
        let layout = if s.paired > 0 {
            "paired-end"
        } else {
            "single-end"
        };
        // Some BAMs drop the sequence (`*`).
        let read_length = if length == 0 {
            "sequences not stored".to_string()
        } else {
            format!("{length} bp")
        };
        row!("read length", "{read_length}{range}, {layout}");
        line!("  Of mapped reads:");
        row!("  cross a splice site", "{}", percent(s.spliced, s.mapped));
        row!("  soft-clipped", "{}", percent(s.clipped, s.mapped));
        row!("  marked duplicate", "{}", percent(s.duplicate, s.mapped));
        row!("  mitochondrial", "{}", percent(s.mito, s.mapped));

        // ── Tags ──────────────────────────────────────────────────────────
        let count = |tag: &str| {
            s.tags
                .iter()
                .find(|(t, _)| t[..] == *tag.as_bytes())
                .map_or(0, |(_, &n)| n)
        };
        line!("\nTAGS  (share of mapped reads that carry each one)");
        for (i, (tag, meaning)) in NAMED_TAGS.iter().enumerate() {
            if i >= 2 && count(tag) == 0 {
                continue;
            }
            let bases = mode(
                s.lengths
                    .iter()
                    .filter(|((t, _), _)| t[..] == *tag.as_bytes())
                    .map(|(&(_, len), &n)| (len, n)),
            )
            .map_or(String::new(), |len| format!("  {len} bp"));
            line!(
                "  {tag}  {meaning:<30}{}{bases}",
                percent(count(tag), s.mapped)
            );
        }
        let mut others = String::from("  other:");
        let mut width = others.len();
        for (tag, &n) in &s.tags {
            let tag = String::from_utf8_lossy(tag);
            if NAMED_TAGS.iter().any(|(named, _)| *named == tag) {
                continue;
            }
            let item = format!(" {tag} {}", percent(n, s.mapped).replace(' ', ""));
            if width + item.len() + 1 > 80 {
                others.push_str("\n        ");
                width = 8;
            }
            others.push(' ');
            others.push_str(&item[1..]);
            width += item.len();
        }
        if width > 8 {
            line!("{others}");
        }

        let regions: u64 = s.region.values().sum();
        if regions > 0 {
            line!("\nWHERE READS FALL  (Cell Ranger's own call, RE tag)");
            for (code, name) in [(b'E', "exon"), (b'N', "intron"), (b'I', "intergenic")] {
                row!(
                    name,
                    "{}",
                    percent(s.region.get(&code).copied().unwrap_or(0), regions)
                );
            }
        }

        let bd = s.putative > 0 || (count("MA") > 0 && s.integer_cb > 0);

        // ── Genes ─────────────────────────────────────────────────────────
        let stranded = s.sense + s.antisense;
        let mut antisense = false;
        let mut strand = "";
        match (gtf, exons_ref) {
            (Some(gtf), Some(exons)) => {
                let found = exons
                    .keys()
                    .filter(|k| contigs.names.iter().any(|n| normalize_chrom(n) == **k))
                    .count();
                line!(
                    "\nGENES  ({})",
                    Path::new(gtf)
                        .file_name()
                        .unwrap_or_default()
                        .to_string_lossy()
                );
                row!("GTF contigs in BAM", "{found} of {}", exons.len());
                row!("reads on them", "{}", percent(s.on_gtf_contig, s.mapped));
                row!("reads touching exons", "{}", percent(s.in_exon, s.mapped));
                if s.on_gtf_contig * 2 < s.mapped {
                    warnings.push(
                        "Most reads are on contigs the GTF does not have: wrong GTF or genome?"
                            .to_string(),
                    );
                }
                if stranded < MIN_STRANDED {
                    row!("strand", "too few reads in exons to tell ({stranded})");
                } else {
                    row!("same strand as gene", "{}", percent(s.sense, stranded));
                    row!("opposite strand", "{}", percent(s.antisense, stranded));
                    if call_strand(s.sense, s.antisense) == Some(false) {
                        strand = ", reads match the gene strand (like 10x 3')";
                    } else if call_strand(s.sense, s.antisense) == Some(true) {
                        antisense = true;
                        strand = ", reads oppose the gene strand (like 10x 5')";
                        warnings.push(if bd {
                            // `runbd` has no 5' option to offer.
                            "Reads oppose the gene strand, so most will be dropped. Check the GTF."
                                .to_string()
                        } else {
                            format!("5' library: run detects this; {FIVE_PRIME_FLAG} forces it.")
                        });
                    } else {
                        warnings.push(
                            "No clear strand: is this a stranded library, and the right GTF?"
                                .to_string(),
                        );
                    }
                }
            }
            (Some(_), None) => warnings.push(
                "The GTF is compressed and a run would stop. Unpack it (gunzip -k <file>) and \
                 inspect again: the strand is not checked yet."
                    .to_string(),
            ),
            (None, _) => line!(
                "\nGENES\n  Not checked. For contig names and 3'/5' strand, add your GTF:\n  \
                 scindere inspect <bam> <genes.gtf>"
            ),
        }

        // ── Verdict ───────────────────────────────────────────────────────
        let share = |tag: &str| count(tag) as f64 / s.mapped.max(1) as f64;
        let tags = if bd {
            Some(("CB", "MA"))
        } else {
            [("CB", "UB"), ("CB", "MA"), ("XC", "XM"), ("CR", "UR")]
                .into_iter()
                .find(|(cell, umi)| count(cell) > 0 && count(umi) > 0)
        };
        let kind = match tags {
            _ if bd => "BD Rhapsody",
            Some(("CB", _)) if cell_ranger => "10x Genomics (Cell Ranger)",
            Some(("CB", _)) => "Droplet single-cell, 10x-style tags",
            Some(("XC", _)) => "Drop-seq",
            Some(_) => "Single-cell with uncorrected barcodes only",
            None => "No cell barcode and UMI tags",
        };
        if s.records == 0 {
            warnings.push("The file holds no reads.".to_string());
        }
        if crate::bam_sort::ensure_bgzf_eof(Path::new(path)).is_err() {
            warnings.push("The file is cut short (no end marker). Copy or rebuild it.".to_string());
        }
        if s.unreadable > 0 {
            warnings
                .push("Some parts of the file could not be read: it may be damaged.".to_string());
        }
        if !sorted {
            warnings.push(format!(
                "Not sorted by position. First: samtools sort -o sorted.bam {}",
                quoted(path)
            ));
        }
        match tags {
            None => warnings.push(
                "Scindere cannot tell cells and molecules apart without these tags.".to_string(),
            ),
            Some(("CR", _)) => warnings.push(
                "No corrected CB/UB: sequencing errors will split cells and molecules.".to_string(),
            ),
            Some((cell, umi)) => {
                for tag in [cell, umi] {
                    if share(tag) < 0.5 {
                        warnings.push(format!(
                            "Only {} of mapped reads carry {tag}; the rest are not counted.",
                            percent(count(tag), s.mapped).trim()
                        ));
                    }
                }
            }
        }
        if s.mapped > 0 && s.spliced * 200 < s.mapped {
            warnings.push(
                "Hardly any spliced reads: was it aligned with a splice-aware aligner?".to_string(),
            );
        }
        if s.records > 0 && unique * 2 < s.records {
            warnings.push("Under half of the reads map to one place.".to_string());
        }
        if count("ST") > 0 {
            warnings.push(
                "Sample tags (ST) present: add --sample-tag ST if the BAM holds several samples."
                    .to_string(),
            );
        }

        line!("\nVERDICT");
        line!("  {kind}, {genome}");
        let bases = if length == 0 {
            String::new()
        } else {
            format!(" {length} bp")
        };
        line!("  {layout}{bases}{strand}");
        if warnings.is_empty() {
            line!("  No problems found.");
        }
        for warning in &warnings {
            // Wrapped to 80 columns under a `!!` marker.
            let mut text = String::from("  !!");
            let mut width = 4;
            for word in warning.split(' ') {
                if width + word.len() + 1 > 80 {
                    text.push_str("\n    ");
                    width = 4;
                }
                text.push(' ');
                text.push_str(word);
                width += word.len() + 1;
            }
            line!("{text}");
        }

        let Some((cell, umi)) = tags else {
            return Ok(out);
        };
        let bam = Path::new(path);
        let stem = bam.file_stem().unwrap_or_default().to_string_lossy();
        let sample_name = if stem == "possorted_genome_bam" {
            "sample".into()
        } else {
            stem
        };
        let gtf_name = quoted(gtf.unwrap_or("genes.gtf").trim_end_matches(".gz"));
        // An unsorted file has to be sorted first, so the command names the copy.
        let input = if sorted { path } else { "sorted.bam" };
        // A Cell Ranger output folder has a shorter command with its cell list.
        let folder = bam
            .parent()
            .filter(|p| p.ends_with("outs") && bam.ends_with("possorted_genome_bam.bam"))
            .and_then(Path::parent)
            .filter(|f| {
                f.join("outs/filtered_feature_bc_matrix/barcodes.tsv.gz")
                    .exists()
                    || f.join("outs/filtered_gene_bc_matrices").is_dir()
            });
        let mut parts: Vec<String> = vec!["scindere".into()];
        if bd {
            parts.extend([
                "runbd".into(),
                quoted(input),
                gtf_name,
                format!("--output {}", quoted(&format!("{sample_name}.h5ad"))),
            ]);
        } else if let (Some(folder), true, "CB") = (folder, sorted, cell) {
            let folder = folder.to_string_lossy();
            let folder = if folder.is_empty() {
                ".".into()
            } else {
                folder
            };
            parts.extend(["run10x".into(), quoted(&folder), gtf_name]);
            if antisense {
                parts.push(FIVE_PRIME_FLAG.into());
            }
        } else {
            parts.extend([
                "run".into(),
                quoted(input),
                gtf_name,
                format!("--cb-tag {cell}"),
                format!("--ub-tag {umi}"),
            ]);
            if antisense {
                parts.push(FIVE_PRIME_FLAG.into());
            }
            parts.extend([
                format!("--sampleid {}", quoted(&sample_name)),
                "--outputfolder results".into(),
            ]);
        }
        line!("\n  Run:\n{}", command(&parts));
        if !bd && parts[1] == "run" {
            line!("  Have a list of real cells? Add: --bcfile barcodes.tsv");
        }
        Ok(out)
    }

    #[cfg(test)]
    mod tests {
        use super::*;

        fn write_bam(dir: &Path, name: &str, sam: &str) -> String {
            use noodles_sam::alignment::io::Write;
            let mut reader = noodles_sam::io::Reader::new(sam.as_bytes());
            let header = reader.read_header().unwrap();
            let path = dir.join(name);
            let mut writer = noodles_bam::io::Writer::new(File::create(&path).unwrap());
            writer.write_header(&header).unwrap();
            for record in reader.record_bufs(&header) {
                writer
                    .write_alignment_record(&header, &record.unwrap())
                    .unwrap();
            }
            writer.try_finish().unwrap();
            path.to_string_lossy().into_owned()
        }

        const HEADER: &str =
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000000\n@SQ\tSN:chr2\tLN:100000000\n";

        fn read(flag: u16, contig: &str, pos: usize, cigar: &str, tags: &str) -> String {
            format!("r{pos}\t{flag}\t{contig}\t{pos}\t255\t{cigar}\t*\t0\t0\t*\t*\t{tags}\n")
        }

        fn inspected(sam: &str, gtf: Option<&str>) -> String {
            let dir = tempfile::tempdir().unwrap();
            let path = write_bam(dir.path(), "a.bam", sam);
            let gtf = gtf.map(|text| {
                let p = dir.path().join("genes.gtf");
                std::fs::write(&p, text).unwrap();
                p.to_string_lossy().into_owned()
            });
            report(&path, gtf.as_deref(), 1000).unwrap()
        }

        #[test]
        fn tenx_tags_give_a_run_command() {
            let mut sam = HEADER.to_string();
            for i in 1..=4 {
                let cigar = if i == 1 { "10M50N10M" } else { "20M" };
                let tags = "CB:Z:AAAA-1\tUB:Z:CCC\tNH:i:1\tRE:A:E";
                sam += &read(0, "chr1", 100 * i, cigar, tags);
            }
            let text = inspected(&sam, None);
            assert!(text.contains("No problems found"), "{text}");
            assert!(text.contains("--cb-tag CB --ub-tag UB"), "{text}");
            assert!(
                text.contains("cell barcode, corrected       100.0 %  4 bp"),
                "{text}"
            );
            assert!(text.contains("cross a splice site  25.0 %"), "{text}");
            assert!(
                text.lines()
                    .filter(|l| !l.contains("a.bam"))
                    .all(|l| l.len() <= 80),
                "{text}"
            );
        }

        #[test]
        fn bd_tags_give_runbd() {
            let sam =
                HEADER.to_string() + &read(0, "chr1", 100, "10M5N10M", "CB:i:7\tMA:Z:AAAA\tCN:Z:T");
            let text = inspected(&sam, None);
            assert!(text.contains("BD Rhapsody"), "{text}");
            assert!(text.contains("scindere runbd"), "{text}");
            let gtf = "1\tt\texon\t1\t100000\t.\t+\t.\tgene_id \"g\";\n";
            let antisense = read(16, "chr1", 100, "20M", "CB:i:7\tMA:Z:AAAA\tCN:Z:T");
            let text = inspected(&(HEADER.to_string() + &antisense.repeat(60)), Some(gtf));
            assert!(text.contains("oppose the gene strand"), "{text}");
            assert!(!text.contains(FIVE_PRIME_FLAG), "{text}");
        }

        #[test]
        fn problems_are_named() {
            let sam = HEADER.to_string()
                + &read(0, "chr2", 500, "20M", "CB:Z:AAAA-1\tUB:Z:CCC")
                + &read(0, "chr1", 100, "20M", "CB:Z:AAAA-2\tUB:Z:CCC");
            let text = inspected(&sam, None);
            for expected in [
                "sorted by position    NO",
                "samtools sort",
                "run sorted.bam",
                "spliced",
            ] {
                assert!(text.contains(expected), "{expected}: {text}");
            }
            let text = inspected(
                &(HEADER.to_string() + &read(0, "chr1", 1, "20M", "NH:i:1")),
                None,
            );
            assert!(text.contains("cannot tell cells"), "{text}");
            assert!(!text.contains("Run:"), "{text}");
        }

        #[test]
        fn strand_against_genes_separates_5_prime_from_3_prime() {
            // GTF names lack `chr`; the reads are on a forward-strand exon.
            let gtf = "1\tt\texon\t1\t100000\t.\t+\t.\tgene_id \"g\";\n";
            let library = |flag| {
                let mut sam = HEADER.to_string();
                for i in 1..=60 {
                    sam += &read(flag, "chr1", i * 100, "20M", "CB:Z:AAAA\tUB:Z:CCC");
                }
                inspected(&sam, Some(gtf))
            };
            let three = library(0);
            assert!(three.contains("like 10x 3'"), "{three}");
            assert!(!three.contains(FIVE_PRIME_FLAG), "{three}");
            let five = library(16);
            assert!(five.contains("like 10x 5'"), "{five}");
            assert!(five.contains(&format!(" {FIVE_PRIME_FLAG}")), "{five}");
        }

        #[test]
        fn a_large_file_is_sampled_to_its_end() {
            // Pseudo-random bases keep the BAM from compressing to nothing.
            let mut state = 1u32;
            let mut sam = HEADER.to_string();
            let n = 60_000;
            for i in 0..n {
                let seq: String = (0..90)
                    .map(|_| {
                        state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
                        ['A', 'C', 'G', 'T'][(state >> 16) as usize % 4]
                    })
                    .collect();
                // Only the last tenth of the file carries tags and splices.
                let late = i >= n * 9 / 10;
                sam += &format!(
                    "read{i}\t0\t{}\t{}\t255\t{}\t*\t0\t0\t{seq}\t*\t{}\n",
                    if late { "chr2" } else { "chr1" },
                    i + 1,
                    if late { "45M100N45M" } else { "90M" },
                    if late {
                        "CB:Z:AAAA\tUB:Z:CCC"
                    } else {
                        "NH:i:1"
                    },
                );
            }
            let dir = tempfile::tempdir().unwrap();
            let path = write_bam(dir.path(), "big.bam", &sam);
            let text = report_sampling(&path, None, 10_000, 0).unwrap();
            assert!(text.contains("from 20 places"), "{text}");
            assert!(!text.contains("could not be read"), "{text}");
            // The tagged tenth is seen in proportion.
            let tagged: f64 = text
                .split("cell barcode, corrected")
                .nth(1)
                .and_then(|rest| rest.split('%').next())
                .and_then(|number| number.trim().parse().ok())
                .unwrap();
            assert!((5.0..15.0).contains(&tagged), "{text}");
            assert!(
                text.contains("about 6") || text.contains("about 5"),
                "{text}"
            );

            // With an index the read count is exact.
            let index = noodles_bam::fs::index(&path).unwrap();
            noodles_bam::bai::fs::write(format!("{path}.bai"), &index).unwrap();
            let text = report_sampling(&path, None, 10_000, 0).unwrap();
            assert!(text.contains("60,000 reads"), "{text}");
            assert!(text.contains("(from the index)"), "{text}");
        }
    }
}
