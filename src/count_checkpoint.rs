//! Durable sparse count batches. Complete shards are immutable; failures never clean them up.
use crate::diagnostics::{
    checkpoint_ledger_path as diagnostics_path, new_checkpoint_id as new_diagnostics_id,
    DiagnosticsDelta, LedgerRecord, CHECKPOINT_DIAGNOSTICS_SCHEMA_VERSION, MAX_LEDGER_LINE_BYTES,
};
use anyhow::{bail, ensure, Context, Result};
use flate2::{read::GzDecoder, write::GzEncoder, Compression};
use ndarray::Array2;
use serde::{Deserialize, Serialize};
use std::{
    collections::HashMap,
    fs::{self, File, OpenOptions},
    io::{BufReader, BufWriter, Read, Seek, SeekFrom, Write},
    path::{Path, PathBuf},
};

pub type DenseLayers = HashMap<String, Array2<u32>>;
pub type SparseRow = Vec<(u32, u32)>;
const VERSION: u32 = 2;
const MAX_SHARD_BYTES: u64 = 512 * 1024 * 1024;
const MAX_MANIFEST_BYTES: u64 = 64 * 1024 * 1024;

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Gene {
    pub id: String,
    pub name: String,
    pub chrom: String,
    pub strand: String,
    pub start: i64,
    pub end: i64,
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct InputIdentity {
    pub path: PathBuf,
    pub bytes: u64,
    pub modified_ns: u128,
}
impl InputIdentity {
    pub fn read(path: &Path) -> Result<Self> {
        let m = fs::metadata(path)?;
        Ok(Self {
            path: fs::canonicalize(path)?,
            bytes: m.len(),
            modified_ns: m
                .modified()?
                .duration_since(std::time::UNIX_EPOCH)?
                .as_nanos(),
        })
    }
}
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct Metadata {
    pub sample: String,
    pub gem: String,
    pub dtype: String,
    pub layers: Vec<String>,
    pub genes: Vec<Gene>,
    pub inputs: Vec<InputIdentity>,
    pub settings: String,
    /// False when the run keeps native barcode identifiers, so cell IDs are the
    /// barcode itself rather than `{sample}:{barcode}`.
    #[serde(default = "default_sample_prefix")]
    pub sample_prefix: bool,
}

fn default_sample_prefix() -> bool {
    true
}

impl Metadata {
    pub fn from_counter(
        counter: &crate::counter::ExInCounter,
        inputs: Vec<InputIdentity>,
        settings: String,
    ) -> Result<Self> {
        let mut genes = vec![None; counter.geneid2ix.len()];
        for (id, &i) in &counter.geneid2ix {
            ensure!(i < genes.len(), "gene index out of bounds");
            let g = counter.genes.get(id).context("missing gene metadata")?;
            ensure!(genes[i].is_none(), "duplicate gene index");
            genes[i] = Some(Gene {
                id: id.clone(),
                name: g.genename.clone(),
                chrom: g.chrom.clone(),
                strand: g.strand.to_string(),
                start: g.start,
                end: g.end,
            });
        }
        let mut layers: Vec<_> = counter
            .logic
            .layers()
            .iter()
            .map(|s| s.to_string())
            .collect();
        layers.sort();
        Ok(Self {
            sample: counter.sampleid.clone(),
            // Barcodes keep their own suffix now; only older checkpoints set this.
            gem: String::new(),
            // Unused since Loom output was removed; kept so the format is unchanged.
            dtype: "uint32".into(),
            sample_prefix: counter.sample_prefix,
            layers,
            genes: genes
                .into_iter()
                .map(|g| g.context("missing gene index"))
                .collect::<Result<_>>()?,
            inputs,
            settings,
        })
    }
    /// Builds the public cell identifier for one counting key `{sample}|{bc}`.
    ///
    /// With `sample_prefix` the identifier names the sample of origin
    /// (`{sampleid}_{sample}:{bc}` or `{sampleid}:{bc}`); without it, the
    /// native barcode is preserved (`{bc}`). Collisions are impossible either
    /// way: the counting key keeps the sample, so two barcodes that match only
    /// after dropping the prefix still yield distinct identifiers.
    pub fn cell_id(&self, key: &str) -> (String, String) {
        let (sample, bc) = key.split_once('|').unwrap_or(("", key));
        let id = if !self.sample_prefix {
            format!("{bc}{}", self.gem)
        } else if sample.is_empty() {
            format!("{}:{bc}{}", self.sample, self.gem)
        } else {
            format!("{}_{sample}:{bc}{}", self.sample, self.gem)
        };
        (id, sample.into())
    }
    #[cfg(test)]
    pub(crate) fn test_metadata() -> Self {
        Self {
            sample: "test".into(),
            gem: "".into(),
            dtype: "uint32".into(),
            layers: vec!["ambiguous".into(), "spliced".into(), "unspliced".into()],
            genes: (0..2)
                .map(|i| Gene {
                    id: format!("G{i}"),
                    name: format!("gene{i}"),
                    chrom: "1".into(),
                    strand: "+".into(),
                    start: 1,
                    end: 100,
                })
                .collect(),
            inputs: vec![InputIdentity {
                path: "/test.bam".into(),
                bytes: 0,
                modified_ns: 0,
            }],
            settings: "test".into(),
            sample_prefix: true,
        }
    }
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Progress {
    pub offset: u64,
    pub complete: bool,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct BatchInfo {
    pub file: String,
    pub rows: usize,
    pub nnz: Vec<u64>,
    pub totals: Vec<u64>,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Manifest {
    pub version: u32,
    #[serde(skip_serializing, default)]
    pub metadata: Metadata,
    pub sources: Vec<Progress>,
    pub batches: Vec<BatchInfo>,
    #[serde(default)]
    pub diagnostics_id: Option<String>,
    #[serde(default)]
    pub diagnostics_offset: Option<u64>,
    #[serde(default)]
    pub diagnostics_complete: bool,
}
impl Manifest {
    pub fn complete(&self) -> bool {
        self.sources.iter().all(|s| s.complete)
    }
    pub fn rows(&self) -> Result<usize> {
        self.batches.iter().try_fold(0usize, |a, b| {
            a.checked_add(b.rows).context("cell count overflow")
        })
    }
}
pub struct SparseBatch {
    pub keys: Vec<String>,
    pub layers: Vec<Vec<SparseRow>>,
}
impl SparseBatch {
    pub(crate) fn estimated_memory_bytes(&self) -> usize {
        std::mem::size_of::<Self>()
            .saturating_add(
                self.keys
                    .capacity()
                    .saturating_mul(std::mem::size_of::<String>()),
            )
            .saturating_add(
                self.keys
                    .iter()
                    .map(|key| key.capacity().saturating_add(1))
                    .fold(0usize, usize::saturating_add),
            )
            .saturating_add(
                self.layers
                    .capacity()
                    .saturating_mul(std::mem::size_of::<Vec<SparseRow>>()),
            )
            .saturating_add(
                self.layers
                    .iter()
                    .map(|rows| {
                        rows.capacity()
                            .saturating_mul(std::mem::size_of::<SparseRow>())
                            .saturating_add(
                                rows.iter()
                                    .map(|row| {
                                        row.capacity()
                                            .saturating_mul(std::mem::size_of::<(u32, u32)>())
                                    })
                                    .fold(0usize, usize::saturating_add),
                            )
                    })
                    .fold(0usize, usize::saturating_add),
            )
    }
}

fn check_sparse_decode_limit(estimated_bytes: usize, max_bytes: usize) -> Result<()> {
    ensure!(
        estimated_bytes <= max_bytes,
        "output memory budget exceeded: component=checkpoint_sparse_batch estimated_bytes={estimated_bytes} effective_limit_bytes={max_bytes}; checkpoints retained; rerun with smaller --cell-batch-size or a larger memory allocation"
    );
    Ok(())
}

fn charge_sparse_decode(used: &mut usize, bytes: usize, max_bytes: usize) -> Result<()> {
    *used = used.saturating_add(bytes);
    check_sparse_decode_limit(*used, max_bytes)
}

/// Saves per source: each time counting passes this share of the sorted BAM.
const SAVES_PER_SOURCE: u64 = 4;
/// A shard written, but not yet synced or named in the manifest.
struct Sealed {
    info: BatchInfo,
    source: usize,
    offset: u64,
    diagnostics_offset: Option<u64>,
}
/// Counted batches not yet written: the next shard, encoded but not compressed.
struct Pending {
    source: usize,
    offset: u64,
    rows: usize,
    keys: Vec<u8>,
    layers: Vec<Vec<u8>>,
    nnz: Vec<u64>,
    totals: Vec<u64>,
    diagnostics: Option<DiagnosticsDelta>,
}
impl Pending {
    /// What reading and exporting the shard takes beyond the fixed overhead,
    /// cell identifiers included, rounded up.
    fn read_bytes(&self, meta: &Metadata) -> usize {
        let per_row = 3 * std::mem::size_of::<String>()
            + std::mem::size_of::<&str>()
            + self.layers.len() * std::mem::size_of::<SparseRow>()
            + 6 * (meta.sample.len() + meta.gem.len() + 1);
        self.rows * per_row + 7 * self.keys.len() + self.layers.iter().map(Vec::len).sum::<usize>()
    }
}

pub struct Checkpoint {
    pub root: PathBuf,
    pub manifest: Manifest,
    _lock: Option<File>,
    diagnostics_writer: Option<File>,
    /// Size of the BAM being counted; zero saves after every batch.
    pub(crate) source_bytes: u64,
    pending: Option<Pending>,
    /// What a kill loses, with `pending`: a resume counts it again.
    sealed: Vec<Sealed>,
}
/// A run that stops with an error keeps what it had counted.
impl Drop for Checkpoint {
    fn drop(&mut self) {
        if let Err(error) = self.flush() {
            log::warn!("Could not save the last counted batches: {error:#}");
        }
    }
}
impl Checkpoint {
    pub fn create(root: &Path, metadata: Metadata) -> Result<Self> {
        ensure!(!metadata.inputs.is_empty(), "no counting inputs");
        fs::create_dir(root).with_context(|| {
            format!(
                "Creating checkpoint {}; choose a new path or use --resume-from",
                root.display()
            )
        })?;
        let lock = Self::lock(root)?;
        let sources = metadata
            .inputs
            .iter()
            .map(|_| Progress {
                offset: 0,
                complete: false,
            })
            .collect();
        let diagnostics_id = new_diagnostics_id();
        let diagnostics_writer = OpenOptions::new()
            .read(true)
            .write(true)
            .create_new(true)
            .open(diagnostics_path(root, &diagnostics_id)?)?;
        let out = Self {
            root: root.into(),
            manifest: Manifest {
                version: VERSION,
                metadata,
                sources,
                batches: vec![],
                diagnostics_id: Some(diagnostics_id),
                diagnostics_offset: Some(0),
                diagnostics_complete: true,
            },
            _lock: Some(lock),
            diagnostics_writer: Some(diagnostics_writer),
            source_bytes: 0,
            pending: None,
            sealed: vec![],
        };
        out.save_metadata()?;
        out.save()?;
        Ok(out)
    }
    fn lock(root: &Path) -> Result<File> {
        let file = OpenOptions::new()
            .read(true)
            .write(true)
            .create(true)
            .truncate(false)
            .open(root.join("writer.lock"))?;
        file.try_lock()
            .context("checkpoint is already in use by a counting writer")?;
        Ok(file)
    }
    pub fn open(root: &Path) -> Result<Self> {
        let f = File::open(root.join("manifest.json"))?;
        ensure!(
            f.metadata()?.len() <= MAX_MANIFEST_BYTES,
            "manifest exceeds size limit"
        );
        let mut manifest: Manifest = serde_json::from_reader(BufReader::new(f))?;
        ensure!(
            matches!(manifest.version, 1 | VERSION),
            "unsupported checkpoint version"
        );
        ensure!(
            manifest.diagnostics_id.is_some() == manifest.diagnostics_offset.is_some(),
            "invalid checkpoint diagnostics identity"
        );
        if let (Some(id), Some(offset)) = (&manifest.diagnostics_id, manifest.diagnostics_offset) {
            let path = diagnostics_path(root, id)?;
            ensure!(
                fs::metadata(path)
                    .context("missing checkpoint diagnostics ledger")?
                    .len()
                    >= offset,
                "checkpoint diagnostics ledger is shorter than its committed offset"
            );
        }
        ensure!(
            !manifest.diagnostics_complete || manifest.diagnostics_id.is_some(),
            "complete diagnostics have no ledger"
        );
        if manifest.version == VERSION {
            let metadata = File::open(root.join("metadata.json"))?;
            ensure!(
                metadata.metadata()?.len() <= MAX_MANIFEST_BYTES,
                "metadata exceeds size limit"
            );
            manifest.metadata = serde_json::from_reader(BufReader::new(metadata))?;
        }
        ensure!(
            !manifest.sources.is_empty()
                && manifest.sources.len() == manifest.metadata.inputs.len(),
            "invalid source manifest"
        );
        ensure!(
            manifest.metadata.genes.len() <= 1_000_000 && manifest.metadata.layers.len() <= 16,
            "checkpoint dimensions exceed limits"
        );
        ensure!(
            matches!(manifest.metadata.dtype.as_str(), "uint16" | "uint32"),
            "invalid checkpoint dtype"
        );
        for b in &manifest.batches {
            ensure!(
                b.file.starts_with("batch-")
                    && b.file.ends_with(".gz")
                    && Path::new(&b.file).components().count() == 1,
                "invalid shard filename"
            );
            ensure!(
                b.rows <= 100_000
                    && b.nnz.len() == manifest.metadata.layers.len()
                    && b.totals.len() == b.nnz.len(),
                "invalid batch metadata"
            );
        }
        Ok(Self {
            root: root.into(),
            manifest,
            _lock: None,
            diagnostics_writer: None,
            source_bytes: 0,
            pending: None,
            sealed: vec![],
        })
    }
    pub fn resume(root: &Path, metadata: &Metadata) -> Result<Self> {
        Self::resume_with_budget(root, metadata, || usize::MAX)
    }
    pub(crate) fn resume_with_budget(
        root: &Path,
        metadata: &Metadata,
        mut budget_bytes: impl FnMut() -> usize,
    ) -> Result<Self> {
        let lock = Self::lock(root)?;
        let mut out = Self::open(root)?;
        // `--dtype uint16` only narrowed Loom; such checkpoints still resume.
        out.manifest.metadata.dtype.clone_from(&metadata.dtype);
        ensure!(
            &out.manifest.metadata == metadata,
            "checkpoint inputs, genes or settings differ; refusing resume"
        );
        out._lock = Some(lock);
        for i in 0..out.manifest.batches.len() {
            out.read_batch_with_limit(i, budget_bytes())?;
        }
        if out.manifest.version == 1 {
            out.save_metadata()?;
            out.manifest.version = VERSION;
            out.save()?;
        }
        out.open_diagnostics_writer()?;
        Ok(out)
    }
    fn save_metadata(&self) -> Result<()> {
        let partial = self
            .root
            .join(format!("metadata-{:016x}.partial", rand::random::<u64>()));
        let mut f = BufWriter::new(
            OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(&partial)?,
        );
        serde_json::to_writer(&mut f, &self.manifest.metadata)?;
        f.flush()?;
        ensure!(
            f.get_ref().metadata()?.len() <= MAX_MANIFEST_BYTES,
            "metadata exceeds size limit"
        );
        f.get_ref().sync_all()?;
        fs::rename(partial, self.root.join("metadata.json"))?;
        File::open(&self.root)?.sync_all()?;
        Ok(())
    }
    fn save(&self) -> Result<()> {
        // The ledger must be durable before a manifest points into it.
        if let Some(ledger) = &self.diagnostics_writer {
            ledger.sync_all()?;
        }
        let partial = self
            .root
            .join(format!("manifest-{:016x}.partial", rand::random::<u64>()));
        let mut f = BufWriter::new(
            OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(&partial)?,
        );
        serde_json::to_writer(&mut f, &self.manifest)?;
        f.flush()?;
        ensure!(
            f.get_ref().metadata()?.len() <= MAX_MANIFEST_BYTES,
            "manifest exceeds size limit"
        );
        f.get_ref().sync_all()?;
        fs::rename(partial, self.root.join("manifest.json"))?;
        File::open(&self.root)?.sync_all()?;
        Ok(())
    }
    pub fn commit_batch(
        &mut self,
        source: usize,
        offset: u64,
        layers: &DenseLayers,
        keys: &[String],
    ) -> Result<()> {
        self.commit_batch_inner(source, offset, layers, keys, None)
    }

    #[cfg_attr(not(feature = "bam"), allow(dead_code))]
    pub(crate) fn commit_batch_with_diagnostics(
        &mut self,
        source: usize,
        offset: u64,
        layers: &DenseLayers,
        keys: &[String],
        diagnostics: &DiagnosticsDelta,
    ) -> Result<()> {
        self.commit_batch_inner(source, offset, layers, keys, Some(diagnostics))
    }

    #[cfg_attr(not(feature = "bam"), allow(dead_code))]
    pub(crate) fn commit_batch_parts_with_diagnostics(
        &mut self,
        source: usize,
        offset: u64,
        parts: &[(DenseLayers, Vec<String>)],
        diagnostics: &DiagnosticsDelta,
    ) -> Result<()> {
        if let [(layers, keys)] = parts {
            return self.commit_batch_with_diagnostics(source, offset, layers, keys, diagnostics);
        }
        let part_refs: Vec<_> = parts
            .iter()
            .map(|(layers, keys)| (layers, keys.as_slice()))
            .collect();
        self.commit_batch_parts_inner(source, offset, &part_refs, Some(diagnostics))
    }

    fn commit_batch_inner(
        &mut self,
        source: usize,
        offset: u64,
        layers: &DenseLayers,
        keys: &[String],
        diagnostics: Option<&DiagnosticsDelta>,
    ) -> Result<()> {
        self.commit_batch_parts_inner(source, offset, &[(layers, keys)], diagnostics)
    }

    fn commit_batch_parts_inner(
        &mut self,
        source: usize,
        offset: u64,
        parts: &[(&DenseLayers, &[String])],
        diagnostics: Option<&DiagnosticsDelta>,
    ) -> Result<()> {
        ensure!(self._lock.is_some(), "checkpoint opened read-only");
        ensure!(
            source < self.manifest.sources.len() && !self.manifest.sources[source].complete,
            "invalid counting source"
        );
        let meta = &self.manifest.metadata;
        ensure!(!parts.is_empty(), "count batch has no partitions");
        ensure!(
            parts
                .iter()
                .all(|(layers, _)| layers.len() == meta.layers.len()),
            "invalid batch shape"
        );
        let rows = parts.iter().try_fold(0usize, |rows, (_, keys)| {
            rows.checked_add(keys.len())
                .context("batch row count overflow")
        })?;
        ensure!(rows <= 100_000, "invalid batch shape");
        let mut size = 16u64;
        for (_, keys) in parts {
            for key in *keys {
                ensure!(key.len() <= 1_048_576, "cell identity too long");
                size = size
                    .checked_add(8 + key.len() as u64)
                    .context("shard size overflow")?;
            }
        }
        ensure!(
            size <= MAX_SHARD_BYTES,
            "count batch exceeds 512 MiB checkpoint limit; reduce --cell-batch-size"
        );
        // `size` above still lacks the entries themselves.
        let layer_count = meta.layers.len();
        let mut batch = Pending {
            source,
            offset,
            rows,
            keys: vec![],
            layers: vec![vec![]; layer_count],
            nnz: vec![0; layer_count],
            totals: vec![0; layer_count],
            diagnostics: diagnostics.cloned(),
        };
        for (_, keys) in parts {
            for key in *keys {
                put_u64(&mut batch.keys, key.len() as u64)?;
                batch.keys.extend_from_slice(key.as_bytes());
            }
        }
        for (l, name) in meta.layers.iter().enumerate() {
            for (layers, keys) in parts {
                let arr = layers.get(name).context("missing counting layer")?;
                ensure!(
                    arr.dim() == (meta.genes.len(), keys.len()),
                    "count dimensions differ from metadata"
                );
                for column in arr.columns() {
                    let n = column.iter().filter(|&&v| v != 0).count() as u64;
                    size = n
                        .checked_mul(8)
                        .and_then(|bytes| size.checked_add(bytes + 8))
                        .context("shard size overflow")?;
                    ensure!(
                        size <= MAX_SHARD_BYTES,
                        "count batch exceeds 512 MiB checkpoint limit; reduce --cell-batch-size"
                    );
                    put_u64(&mut batch.layers[l], n)?;
                    batch.nnz[l] = batch.nnz[l].checked_add(n).context("layer nnz overflow")?;
                    for (g, &v) in column.iter().enumerate() {
                        if v != 0 {
                            batch.totals[l] = batch.totals[l]
                                .checked_add(v as u64)
                                .context("layer total overflow")?;
                            batch.layers[l].extend_from_slice(&(g as u32).to_le_bytes());
                            batch.layers[l].extend_from_slice(&v.to_le_bytes());
                        }
                    }
                }
            }
        }
        // Merging must not raise the memory a resume or export needs: a merged shard
        // stays within half the dense scratch that counting one cell already takes.
        // A batch above that keeps a shard to itself.
        let cap = meta.genes.len() * layer_count * 4;
        if self.pending.as_ref().is_some_and(|p| {
            p.source != source
                || p.rows + rows > 100_000
                || p.read_bytes(meta) + batch.read_bytes(meta) > cap
        }) {
            self.seal()?;
        }
        match &mut self.pending {
            None => self.pending = Some(batch),
            Some(p) => {
                p.offset = batch.offset;
                p.rows += batch.rows;
                p.keys.append(&mut batch.keys);
                for l in 0..layer_count {
                    p.layers[l].append(&mut batch.layers[l]);
                    p.nnz[l] = p.nnz[l]
                        .checked_add(batch.nnz[l])
                        .context("layer nnz overflow")?;
                    p.totals[l] = p.totals[l]
                        .checked_add(batch.totals[l])
                        .context("layer total overflow")?;
                }
                match (&mut p.diagnostics, &batch.diagnostics) {
                    (Some(sum), Some(more)) => sum.merge(more)?,
                    _ => p.diagnostics = None,
                }
            }
        }
        let meta = &self.manifest.metadata;
        let full = self
            .pending
            .as_ref()
            .is_some_and(|p| p.read_bytes(meta) >= cap);
        // Compared with the offset on disk, so a resume keeps the same marks.
        let mark = |offset: u64| {
            (offset >> 16).saturating_mul(SAVES_PER_SOURCE) / self.source_bytes.max(1)
        };
        let saved = self.manifest.sources[source].offset;
        if self.source_bytes == 0 || mark(offset).min(SAVES_PER_SOURCE - 1) > mark(saved) {
            self.flush()?;
        } else if full {
            self.seal()?;
        }
        Ok(())
    }
    /// Saves everything counted so far. What was not yet saved is dropped if that fails.
    pub(crate) fn flush(&mut self) -> Result<()> {
        self.seal()?;
        if self.sealed.is_empty() {
            return Ok(());
        }
        self.adopt_sealed()?;
        self.save()
    }
    /// Syncs the sealed shards and enters them in the manifest, for `save` to publish.
    fn adopt_sealed(&mut self) -> Result<()> {
        let sealed = std::mem::take(&mut self.sealed);
        if sealed.is_empty() {
            return Ok(());
        }
        for shard in &sealed {
            File::open(self.root.join(&shard.info.file))?.sync_all()?;
        }
        File::open(&self.root)?.sync_all()?;
        for shard in sealed {
            match shard.diagnostics_offset {
                Some(offset) => self.manifest.diagnostics_offset = Some(offset),
                None => self.manifest.diagnostics_complete = false,
            }
            self.manifest.sources[shard.source].offset = shard.offset;
            self.manifest.batches.push(shard.info);
        }
        Ok(())
    }
    /// Writes the pending batches as one shard, without syncing it.
    fn seal(&mut self) -> Result<()> {
        let Some(pending) = self.pending.take() else {
            return Ok(());
        };
        let index = self.manifest.batches.len() + self.sealed.len();
        let file = format!("batch-{:08}-{:016x}.gz", index, rand::random::<u64>());
        let partial = self.root.join(format!("{file}.partial"));
        let mut w = GzEncoder::new(
            BufWriter::new(
                OpenOptions::new()
                    .write(true)
                    .create_new(true)
                    .open(&partial)?,
            ),
            Compression::new(2),
        );
        w.write_all(b"VRSCOUNT")?;
        put_u64(&mut w, pending.rows as u64)?;
        w.write_all(&pending.keys)?;
        for layer in &pending.layers {
            w.write_all(layer)?;
        }
        w.finish()?.flush()?;
        fs::rename(&partial, self.root.join(&file))?;
        let diagnostics_offset = match pending.diagnostics {
            Some(diagnostics) => {
                let record = LedgerRecord::Batch {
                    schema_version: CHECKPOINT_DIAGNOSTICS_SCHEMA_VERSION,
                    checkpoint_id: self.manifest.diagnostics_id.clone().context(
                        "checkpoint diagnostics ledger is unavailable; resume the checkpoint first",
                    )?,
                    batch_index: index,
                    source_index: pending.source,
                    offset: pending.offset,
                    diagnostics,
                };
                Some(self.append_diagnostics_record(&record)?)
            }
            None => None,
        };
        self.sealed.push(Sealed {
            info: BatchInfo {
                file,
                rows: pending.rows,
                nnz: pending.nnz,
                totals: pending.totals,
            },
            source: pending.source,
            offset: pending.offset,
            diagnostics_offset,
        });
        Ok(())
    }
    pub fn finish_source(&mut self, source: usize) -> Result<()> {
        self.finish_source_inner(source, None)
    }
    #[cfg_attr(not(feature = "bam"), allow(dead_code))]
    pub(crate) fn finish_source_with_diagnostics(
        &mut self,
        source: usize,
        diagnostics: &DiagnosticsDelta,
    ) -> Result<()> {
        self.finish_source_inner(source, Some(diagnostics))
    }
    fn finish_source_inner(
        &mut self,
        source: usize,
        diagnostics: Option<&DiagnosticsDelta>,
    ) -> Result<()> {
        ensure!(
            self._lock.is_some() && source < self.manifest.sources.len(),
            "invalid counting source"
        );
        self.seal()?;
        self.adopt_sealed()?;
        if let Some(diagnostics) = diagnostics {
            let record = LedgerRecord::SourceFinished {
                schema_version: CHECKPOINT_DIAGNOSTICS_SCHEMA_VERSION,
                checkpoint_id: self.manifest.diagnostics_id.clone().context(
                    "checkpoint diagnostics ledger is unavailable; resume the checkpoint first",
                )?,
                source_index: source,
                diagnostics: diagnostics.clone(),
            };
            self.manifest.diagnostics_offset = Some(self.append_diagnostics_record(&record)?);
        } else {
            self.manifest.diagnostics_complete = false;
        }
        self.manifest.sources[source].complete = true;
        self.save()
    }

    fn open_diagnostics_writer(&mut self) -> Result<()> {
        ensure!(self._lock.is_some(), "checkpoint opened read-only");
        let (id, offset) = match (
            self.manifest.diagnostics_id.clone(),
            self.manifest.diagnostics_offset,
        ) {
            (Some(id), Some(offset)) => (id, offset),
            (None, None) => {
                let id = new_diagnostics_id();
                self.manifest.diagnostics_id = Some(id.clone());
                self.manifest.diagnostics_offset = Some(0);
                self.manifest.diagnostics_complete = false;
                (id, 0)
            }
            _ => bail!("invalid checkpoint diagnostics identity"),
        };
        let path = diagnostics_path(&self.root, &id)?;
        let mut file = OpenOptions::new()
            .read(true)
            .write(true)
            .create(self.manifest.diagnostics_offset == Some(0) && !path.exists())
            .open(&path)
            .with_context(|| format!("Opening checkpoint diagnostics ledger {}", path.display()))?;
        ensure!(
            file.metadata()?.len() >= offset,
            "checkpoint diagnostics ledger is shorter than its committed offset"
        );
        file.set_len(offset)?;
        file.seek(SeekFrom::End(0))?;
        file.sync_all()?;
        self.diagnostics_writer = Some(file);
        if self.manifest.diagnostics_id.as_deref() == Some(id.as_str())
            && self.manifest.diagnostics_offset == Some(0)
            && !self.manifest.diagnostics_complete
        {
            self.save()?;
        }
        Ok(())
    }

    fn append_diagnostics_record(&mut self, record: &LedgerRecord) -> Result<u64> {
        let writer = self
            .diagnostics_writer
            .as_mut()
            .context("checkpoint diagnostics ledger is not open for writing")?;
        let encoded = serde_json::to_vec(record)?;
        ensure!(
            (encoded.len() as u64).saturating_add(1) <= MAX_LEDGER_LINE_BYTES,
            "checkpoint diagnostics record exceeds size limit"
        );
        writer.write_all(&encoded)?;
        writer.write_all(b"\n")?;
        Ok(writer.seek(SeekFrom::End(0))?)
    }
    pub fn read_batch(&self, index: usize) -> Result<SparseBatch> {
        self.read_batch_with_limit(index, usize::MAX)
    }
    pub fn read_batch_with_limit(&self, index: usize, max_bytes: usize) -> Result<SparseBatch> {
        let info = self.manifest.batches.get(index).context("missing batch")?;
        let rows_bytes = info
            .rows
            .saturating_mul(std::mem::size_of::<String>())
            .saturating_add(
                self.manifest
                    .metadata
                    .layers
                    .len()
                    .saturating_mul(info.rows)
                    .saturating_mul(std::mem::size_of::<SparseRow>()),
            );
        let mut estimated_bytes = (64 * 1024usize)
            .saturating_add(std::mem::size_of::<SparseBatch>())
            .saturating_add(
                std::mem::size_of::<Vec<SparseRow>>()
                    .saturating_mul(self.manifest.metadata.layers.len()),
            )
            .saturating_add(rows_bytes);
        check_sparse_decode_limit(estimated_bytes, max_bytes)?;
        let mut r = GzDecoder::new(BufReader::new(File::open(self.root.join(&info.file))?))
            .take(MAX_SHARD_BYTES + 1);
        let mut magic = [0; 8];
        r.read_exact(&mut magic)?;
        ensure!(&magic == b"VRSCOUNT", "invalid checkpoint shard");
        ensure!(
            get_u64(&mut r)? == info.rows as u64,
            "checkpoint row count mismatch"
        );
        let mut keys = Vec::with_capacity(info.rows);
        for _ in 0..info.rows {
            let n = get_u64(&mut r)?;
            ensure!(n <= 1_048_576, "cell identity exceeds size limit");
            charge_sparse_decode(
                &mut estimated_bytes,
                usize::try_from(n)?.saturating_add(32),
                max_bytes,
            )?;
            let mut key = vec![0; n as usize];
            r.read_exact(&mut key)?;
            keys.push(String::from_utf8(key)?);
        }
        let mut layers = vec![];
        for l in 0..self.manifest.metadata.layers.len() {
            let mut rows = Vec::with_capacity(info.rows);
            let (mut nnz, mut total) = (0u64, 0u64);
            for _ in 0..info.rows {
                let n = get_u64(&mut r)?;
                ensure!(
                    n <= self.manifest.metadata.genes.len() as u64,
                    "invalid row nonzero count"
                );
                charge_sparse_decode(
                    &mut estimated_bytes,
                    usize::try_from(n)?
                        .saturating_mul(std::mem::size_of::<(u32, u32)>())
                        .saturating_mul(2),
                    max_bytes,
                )?;
                let mut row = Vec::with_capacity((n as usize).min(4096));
                let mut last = None;
                for _ in 0..n {
                    let g = get_u32(&mut r)?;
                    let v = get_u32(&mut r)?;
                    ensure!(
                        (g as usize) < self.manifest.metadata.genes.len()
                            && v > 0
                            && last.is_none_or(|p| g > p),
                        "invalid sparse row"
                    );
                    last = Some(g);
                    row.push((g, v));
                    total = total
                        .checked_add(v as u64)
                        .context("layer total overflow")?;
                }
                nnz += n;
                rows.push(row);
            }
            ensure!(
                nnz == info.nnz[l] && total == info.totals[l],
                "checkpoint counts differ from manifest"
            );
            layers.push(rows);
        }
        let mut end = [0];
        ensure!(
            r.read(&mut end)? == 0 && r.limit() > 0,
            "checkpoint trailing data or size limit exceeded"
        );
        Ok(SparseBatch { keys, layers })
    }
}
fn put_u64(w: &mut impl Write, n: u64) -> Result<()> {
    w.write_all(&n.to_le_bytes())?;
    Ok(())
}
fn get_u64(r: &mut impl Read) -> Result<u64> {
    let mut b = [0; 8];
    r.read_exact(&mut b)?;
    Ok(u64::from_le_bytes(b))
}
fn get_u32(r: &mut impl Read) -> Result<u32> {
    let mut b = [0; 4];
    r.read_exact(&mut b)?;
    Ok(u32::from_le_bytes(b))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::diagnostics::{DiagnosticsDelta, InputFilter};
    use ndarray::array;

    #[test]
    fn immutable_gene_metadata_is_not_rewritten_per_batch() {
        let dir = tempfile::tempdir().unwrap();
        let mut c =
            Checkpoint::create(&dir.path().join("counts"), Metadata::test_metadata()).unwrap();
        let metadata = std::fs::read(c.root.join("metadata.json")).unwrap();
        let layers = ["ambiguous", "spliced", "unspliced"]
            .into_iter()
            .map(|name| (name.to_string(), ndarray::Array2::zeros((2, 0))))
            .collect();
        c.commit_batch(0, 1, &layers, &[]).unwrap();
        assert_eq!(
            std::fs::read(c.root.join("metadata.json")).unwrap(),
            metadata
        );
        let manifest: serde_json::Value =
            serde_json::from_reader(std::fs::File::open(c.root.join("manifest.json")).unwrap())
                .unwrap();
        assert!(manifest.get("metadata").is_none());
    }

    fn many_genes() -> Metadata {
        let mut metadata = Metadata::test_metadata();
        metadata.genes = vec![metadata.genes[0].clone(); 100];
        metadata
    }

    fn one_cell() -> DenseLayers {
        let mut counts = ndarray::Array2::zeros((100, 1));
        counts[(0, 0)] = 1;
        ["ambiguous", "spliced", "unspliced"]
            .into_iter()
            .map(|name| (name.to_string(), counts.clone()))
            .collect()
    }

    /// A virtual position `percent` of the way through a 100-byte BAM.
    fn at(percent: u64) -> u64 {
        percent << 16
    }

    fn saved(root: &Path) -> (u64, usize) {
        let disk = Checkpoint::open(root).unwrap();
        (
            disk.manifest.sources[0].offset >> 16,
            disk.manifest.rows().unwrap(),
        )
    }

    #[test]
    fn saves_each_quarter_and_a_resume_keeps_the_marks() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("counts");
        let mut c = Checkpoint::create(&root, many_genes()).unwrap();
        c.source_bytes = 100;
        let commit = |c: &mut Checkpoint, percent| {
            c.commit_batch(0, at(percent), &one_cell(), &[format!("|{percent}")])
                .unwrap();
            saved(&c.root)
        };
        assert_eq!(commit(&mut c, 10), (0, 0));
        assert_eq!(commit(&mut c, 24), (0, 0));
        assert_eq!(commit(&mut c, 27), (27, 3));
        assert_eq!(commit(&mut c, 40), (27, 3));
        // An error exit keeps what is held.
        drop(c);
        assert_eq!(saved(&root), (40, 4));
        let mut c = Checkpoint::resume(&root, &many_genes()).unwrap();
        c.source_bytes = 100;
        assert_eq!(commit(&mut c, 49), (40, 4));
        assert_eq!(commit(&mut c, 50), (50, 6));
        assert_eq!(commit(&mut c, 76), (76, 7));
        assert_eq!(commit(&mut c, 99), (76, 7));
        c.finish_source(0).unwrap();
        assert_eq!(saved(&root), (99, 8));
    }

    #[test]
    fn merged_shards_read_back_within_the_memory_one_cell_takes_to_count() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("counts");
        let mut c = Checkpoint::create(&root, many_genes()).unwrap();
        c.source_bytes = u64::MAX;
        for i in 0..100 {
            c.commit_batch(0, i, &one_cell(), &[format!("|{i}")])
                .unwrap();
        }
        // Full shards are written but not yet saved.
        assert_eq!(saved(&root), (0, 0));
        c.finish_source(0).unwrap();
        assert!((2..50).contains(&c.manifest.batches.len()));
        assert_eq!(saved(&root), (0, 100));
        // 100 genes x 3 layers x 8 bytes of dense scratch, plus the fixed overhead.
        for i in 0..c.manifest.batches.len() {
            c.read_batch_with_limit(i, 64 * 1024 + 2400).unwrap();
        }
        assert_eq!(c.read_batch(0).unwrap().layers[2][0], [(0, 1)]);
        crate::diagnostics::build_report(&c).unwrap();
    }

    #[test]
    fn resumes_inline_v1_metadata_and_migrates_to_v2() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("counts");
        let metadata = Metadata::test_metadata();
        let store = Checkpoint::create(&root, metadata.clone()).unwrap();
        drop(store);

        let mut manifest: serde_json::Value =
            serde_json::from_reader(File::open(root.join("manifest.json")).unwrap()).unwrap();
        manifest["version"] = 1.into();
        manifest["metadata"] =
            serde_json::from_reader(File::open(root.join("metadata.json")).unwrap()).unwrap();
        serde_json::to_writer(File::create(root.join("manifest.json")).unwrap(), &manifest)
            .unwrap();
        fs::remove_file(root.join("metadata.json")).unwrap();

        let migrated = Checkpoint::resume(&root, &metadata).unwrap();
        assert_eq!(migrated.manifest.version, VERSION);
        assert_eq!(migrated.manifest.metadata, metadata);
        assert!(root.join("metadata.json").exists());
        let manifest: serde_json::Value =
            serde_json::from_reader(File::open(root.join("manifest.json")).unwrap()).unwrap();
        assert_eq!(manifest["version"], VERSION);
        assert!(manifest.get("metadata").is_none());
    }

    #[test]
    fn resumes_a_checkpoint_written_with_the_retired_uint16_dtype() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("counts");
        let mut old = Metadata::test_metadata();
        old.dtype = "uint16".into();
        drop(Checkpoint::create(&root, old).unwrap());
        Checkpoint::resume(&root, &Metadata::test_metadata()).unwrap();
    }

    #[test]
    fn sparse_checkpoint_roundtrip_and_completion() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("counts");
        let metadata = Metadata::test_metadata();
        let mut store = Checkpoint::create(&root, metadata.clone()).unwrap();
        let layers = [
            ("spliced".into(), array![[0, 70_000], [3, 0]]),
            ("unspliced".into(), array![[0, 2], [0, 0]]),
            ("ambiguous".into(), array![[1, 0], [0, 0]]),
        ]
        .into();
        store
            .commit_batch(0, 1234, &layers, &["|a".into(), "S|b".into()])
            .unwrap();
        assert!(!store.manifest.complete());
        store.finish_source(0).unwrap();
        assert!(store.manifest.complete());
        let batch = store.read_batch(0).unwrap();
        assert_eq!(batch.keys, ["|a", "S|b"]);
        assert_eq!(batch.layers[1][1], [(0, 70_000)]);
        assert_eq!(batch.layers[0][0], [(0, 1)]);
        assert_eq!(store.manifest.sources[0].offset, 1234);
        drop(store);
        let reopened = Checkpoint::resume(&root, &metadata).unwrap();
        assert_eq!(reopened.read_batch(0).unwrap().layers, batch.layers);
    }

    #[test]
    fn legacy_v2_checkpoint_without_diagnostics_remains_readable_and_unavailable() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("legacy-counts");
        let metadata = Metadata::test_metadata();
        let mut checkpoint = Checkpoint::create(&root, metadata.clone()).unwrap();
        let layers = [
            ("ambiguous".into(), Array2::zeros((2, 0))),
            ("spliced".into(), Array2::zeros((2, 0))),
            ("unspliced".into(), Array2::zeros((2, 0))),
        ]
        .into();
        checkpoint.commit_batch(0, 17, &layers, &[]).unwrap();
        checkpoint.finish_source(0).unwrap();
        drop(checkpoint);

        let manifest_path = root.join("manifest.json");
        let mut manifest: serde_json::Value =
            serde_json::from_slice(&std::fs::read(&manifest_path).unwrap()).unwrap();
        manifest.as_object_mut().unwrap().remove("diagnostics_id");
        manifest
            .as_object_mut()
            .unwrap()
            .remove("diagnostics_offset");
        manifest
            .as_object_mut()
            .unwrap()
            .remove("diagnostics_complete");
        std::fs::write(&manifest_path, serde_json::to_vec(&manifest).unwrap()).unwrap();

        let reopened = Checkpoint::open(&root).unwrap();
        assert_eq!(reopened.manifest.version, VERSION);
        assert!(reopened.manifest.complete());
        assert_eq!(reopened.manifest.batches.len(), 1);
        assert_eq!(
            crate::diagnostics::build_report(&reopened).unwrap().value["status"],
            "unavailable"
        );
        drop(reopened);

        let resumed = Checkpoint::resume(&root, &metadata).unwrap();
        assert_eq!(resumed.manifest.version, VERSION);
        assert!(!resumed.manifest.diagnostics_complete);
        assert!(resumed.manifest.diagnostics_id.is_some());
        assert!(resumed.manifest.complete());
    }

    #[test]
    fn committed_diagnostics_ignore_and_truncate_uncommitted_ledger_tail() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("counts");
        let metadata = Metadata::test_metadata();
        let mut checkpoint = Checkpoint::create(&root, metadata.clone()).unwrap();
        let layers = [
            ("ambiguous".into(), Array2::zeros((2, 0))),
            ("spliced".into(), Array2::zeros((2, 0))),
            ("unspliced".into(), Array2::zeros((2, 0))),
        ]
        .into();
        let mut diagnostics = DiagnosticsDelta::default();
        diagnostics
            .input_filtered(None, InputFilter::Unmapped)
            .unwrap();
        checkpoint
            .commit_batch_with_diagnostics(0, 100, &layers, &[], &diagnostics)
            .unwrap();
        let committed_offset = checkpoint.manifest.diagnostics_offset.unwrap();
        let sidecar = crate::diagnostics::checkpoint_ledger_path(
            &root,
            checkpoint.manifest.diagnostics_id.as_deref().unwrap(),
        )
        .unwrap();
        drop(checkpoint);

        OpenOptions::new()
            .append(true)
            .open(&sidecar)
            .unwrap()
            .write_all(b"{interrupted record")
            .unwrap();
        let mut resumed = Checkpoint::resume(&root, &metadata).unwrap();
        assert_eq!(std::fs::metadata(&sidecar).unwrap().len(), committed_offset);
        resumed
            .finish_source_with_diagnostics(0, &DiagnosticsDelta::default())
            .unwrap();
        let report = crate::diagnostics::build_report(&resumed).unwrap().value;
        assert_eq!(report["status"], "complete");
        assert_eq!(report["totals"]["input_records"], 1);
        assert_eq!(
            report["filtering"]["input_records_by_reason"]["unmapped"],
            1
        );
        assert_eq!(resumed.manifest.version, VERSION);
    }

    #[test]
    fn empty_diagnostic_run_reports_zero_totals_and_undefined_rates() {
        let dir = tempfile::tempdir().unwrap();
        let mut checkpoint =
            Checkpoint::create(&dir.path().join("empty"), Metadata::test_metadata()).unwrap();
        let layers = [
            ("ambiguous".into(), Array2::zeros((2, 0))),
            ("spliced".into(), Array2::zeros((2, 0))),
            ("unspliced".into(), Array2::zeros((2, 0))),
        ]
        .into();
        let empty = DiagnosticsDelta::default();
        checkpoint
            .commit_batch_with_diagnostics(0, 0, &layers, &[], &empty)
            .unwrap();
        checkpoint
            .finish_source_with_diagnostics(0, &empty)
            .unwrap();
        let report = crate::diagnostics::build_report(&checkpoint).unwrap().value;
        assert_eq!(report["status"], "complete");
        assert_eq!(report["totals"]["input_records"], 0);
        assert_eq!(report["totals"]["accepted_by_layer"]["spliced"], 0);
        assert_eq!(report["totals"]["rejected_molecules"], 0);
        assert_eq!(
            report["rates"]["usable_alignment_rate"],
            serde_json::Value::Null
        );
        assert_eq!(
            report["rates"]["accepted_per_eligible_molecule"],
            serde_json::Value::Null
        );
        assert_eq!(report["reconciliation"]["matrix_layers"], true);
    }

    #[test]
    fn limited_sparse_decode_fails_without_removing_the_checkpoint() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("counts");
        let mut store = Checkpoint::create(&root, Metadata::test_metadata()).unwrap();
        let layers = [
            ("spliced".into(), Array2::ones((2, 100))),
            ("unspliced".into(), Array2::ones((2, 100))),
            ("ambiguous".into(), Array2::ones((2, 100))),
        ]
        .into();
        let keys: Vec<_> = (0..100).map(|cell| format!("|c{cell}")).collect();
        store.commit_batch(0, 0, &layers, &keys).unwrap();
        let shard = root.join(&store.manifest.batches[0].file);

        let error = store
            .read_batch_with_limit(0, 80 * 1024)
            .err()
            .unwrap()
            .to_string();
        assert!(
            error.contains("component=checkpoint_sparse_batch"),
            "{error}"
        );
        assert!(shard.exists());
    }

    #[test]
    fn resume_applies_the_decode_budget_and_preserves_the_checkpoint_on_failure() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("counts");
        let metadata = Metadata::test_metadata();
        let mut store = Checkpoint::create(&root, metadata.clone()).unwrap();
        let layers = [
            ("spliced".into(), Array2::ones((2, 100))),
            ("unspliced".into(), Array2::ones((2, 100))),
            ("ambiguous".into(), Array2::ones((2, 100))),
        ]
        .into();
        let keys: Vec<_> = (0..100).map(|cell| format!("|c{cell}")).collect();
        store.commit_batch(0, 1234, &layers, &keys).unwrap();
        let shard = root.join(&store.manifest.batches[0].file);
        drop(store);

        let error = Checkpoint::resume_with_budget(&root, &metadata, || 80 * 1024)
            .err()
            .unwrap()
            .to_string();
        assert!(
            error.contains("component=checkpoint_sparse_batch"),
            "{error}"
        );
        let reopened = Checkpoint::open(&root).unwrap();
        assert_eq!(reopened.manifest.batches.len(), 1);
        assert_eq!(reopened.manifest.sources[0].offset, 1234);
        assert!(shard.exists());
    }

    #[test]
    fn corrupt_shards_fail_without_removal() {
        let dir = tempfile::tempdir().unwrap();
        let mut store =
            Checkpoint::create(&dir.path().join("counts"), Metadata::test_metadata()).unwrap();
        let layers = [
            ("spliced".into(), ndarray::Array2::zeros((2, 0))),
            ("unspliced".into(), ndarray::Array2::zeros((2, 0))),
            ("ambiguous".into(), ndarray::Array2::zeros((2, 0))),
        ]
        .into();
        store.commit_batch(0, 0, &layers, &[]).unwrap();
        let path = store.root.join(&store.manifest.batches[0].file);
        std::fs::OpenOptions::new()
            .write(true)
            .open(&path)
            .unwrap()
            .set_len(12)
            .unwrap();
        assert!(store.read_batch(0).is_err());
        assert!(path.exists());
    }

    #[test]
    fn rejects_reuse_concurrent_writers_and_incompatible_resume() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("counts");
        let metadata = Metadata::test_metadata();
        let store = Checkpoint::create(&root, metadata.clone()).unwrap();
        assert!(Checkpoint::create(&root, metadata.clone()).is_err());
        assert!(Checkpoint::resume(&root, &metadata).is_err());
        drop(store);
        let mut incompatible = metadata;
        incompatible.settings = "different tags".into();
        assert!(Checkpoint::resume(&root, &incompatible).is_err());
        assert!(root.join("manifest.json").exists());
    }
}
