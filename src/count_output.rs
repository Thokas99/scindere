//! Bounded HDF5 slice writes from immutable sparse count checkpoints.
use crate::count_checkpoint::{Checkpoint, SparseBatch, SparseRow};
use crate::diagnostics::DiagnosticsReport;
use anyhow::{ensure, Context, Result};
use rust_hdf5::{types::VarLenUnicode, DatatypeMessage, H5Dataset, H5File, H5Group, H5Type};
use std::{collections::BTreeMap, fs, path::Path};

trait StringAttr {
    fn string_attr(&self, name: &str, value: &str) -> Result<()>;
}
impl StringAttr for H5Group {
    fn string_attr(&self, name: &str, value: &str) -> Result<()> {
        Ok(self.set_attr_string(name, value)?)
    }
}
impl StringAttr for H5Dataset {
    fn string_attr(&self, name: &str, value: &str) -> Result<()> {
        self.new_attr::<VarLenUnicode>()
            .shape(())
            .create(name)?
            .write_string(value)?;
        Ok(())
    }
}
fn encoding(object: &impl StringAttr, kind: &str, version: &str) -> Result<()> {
    object.string_attr("encoding-type", kind)?;
    object.string_attr("encoding-version", version)
}
fn strings(group: &H5Group, name: &str, values: &[String]) -> Result<()> {
    let ds = string_dataset(group, name, values.len())?;
    write_strings(&ds, values, 0)
}
/// Fixed-length, contiguous, variable-length UTF-8, filled later by slice.
fn string_dataset(group: &H5Group, name: &str, len: usize) -> Result<H5Dataset> {
    let mut builder = group
        .new_dataset::<u8>()
        .datatype(DatatypeMessage::vlen_string_utf8())
        .shape([len as u64]);
    if len == 0 {
        builder = builder.chunk(&[1]);
    }
    let ds = builder.create(name)?;
    encoding(&ds, "string-array", "0.2.0")?;
    Ok(ds)
}
fn write_strings(dataset: &H5Dataset, values: &[String], offset: usize) -> Result<()> {
    // HDF5 strings are NUL-terminated: readers would silently cut the value.
    ensure!(
        values.iter().all(|s| !s.contains('\0')),
        "NUL byte in an output string"
    );
    let data: Vec<&str> = values.iter().map(String::as_str).collect();
    if !data.is_empty() {
        dataset.write_vlen_strings_slice(offset as u64, &data)?;
    }
    Ok(())
}
fn vector<T: H5Type>(group: &H5Group, name: &str, len: usize) -> Result<H5Dataset> {
    let builder = group.new_dataset::<T>().shape([len as u64]);
    // Empty datasets keep the (1,) chunk layout earlier releases wrote.
    Ok(if len == 0 {
        builder.chunk(&[1]).create(name)?
    } else {
        builder
            .chunk(&[len.min(65_536) as u64])
            .deflate(2)
            .create(name)?
    })
}
fn dataframe(group: &H5Group, index: &str, columns: &[&str]) -> Result<()> {
    encoding(group, "dataframe", "0.2.0")?;
    group.string_attr("_index", index)?;
    group.set_attr_string_array("column-order", columns)?;
    Ok(())
}
fn metadata(
    file: &H5File,
    checkpoint: &Checkpoint,
    cells: usize,
    has_samples: bool,
    diagnostics: &DiagnosticsReport,
) -> Result<(H5Dataset, Option<H5Dataset>, Vec<H5Dataset>)> {
    let genes = &checkpoint.manifest.metadata.genes;
    let obs = file.create_group("obs")?;
    let mut columns = if has_samples {
        vec!["SampleID"]
    } else {
        vec![]
    };
    columns.extend(FRACTIONS.map(|(column, _)| column));
    dataframe(&obs, "_index", &columns)?;
    let fractions = FRACTIONS
        .iter()
        .map(|(column, _)| {
            let dataset = vector::<f32>(&obs, column, cells)?;
            encoding(&dataset, "array", "0.2.0")?;
            Ok(dataset)
        })
        .collect::<Result<Vec<_>>>()?;
    let ids = string_dataset(&obs, "_index", cells)?;
    let samples = has_samples
        .then(|| string_dataset(&obs, "SampleID", cells))
        .transpose()?;
    let var = file.create_group("var")?;
    dataframe(
        &var,
        "Accession",
        &["Gene", "Chromosome", "Strand", "Start", "End"],
    )?;
    for (name, values) in [
        (
            "Accession",
            genes.iter().map(|g| g.id.clone()).collect::<Vec<_>>(),
        ),
        ("Gene", genes.iter().map(|g| g.name.clone()).collect()),
        (
            "Chromosome",
            genes.iter().map(|g| g.chrom.clone()).collect(),
        ),
        ("Strand", genes.iter().map(|g| g.strand.clone()).collect()),
    ] {
        strings(&var, name, &values)?;
    }
    for (name, values) in [
        ("Start", genes.iter().map(|g| g.start).collect::<Vec<_>>()),
        ("End", genes.iter().map(|g| g.end).collect()),
    ] {
        let ds = vector::<i64>(&var, name, values.len())?;
        ds.write_raw(&values)?;
        encoding(&ds, "array", "0.2.0")?;
    }
    for name in ["uns", "obsm", "varm", "obsp", "varp"] {
        let group = file.create_group(name)?;
        encoding(&group, "dict", "0.1.0")?;
        if name == "uns" {
            h5ad_provenance(&group, diagnostics)?;
        }
    }
    Ok((ids, samples, fractions))
}

fn h5ad_provenance(uns: &H5Group, diagnostics: &DiagnosticsReport) -> Result<()> {
    let group = uns.create_group("scindere")?;
    encoding(&group, "dict", "0.1.0")?;
    let value = &diagnostics.value;
    for (name, field) in [
        ("scindere_version", "scindere_version"),
        ("classification_mode", "classification_mode"),
        ("diagnostics_status", "status"),
    ] {
        let text = value[field].as_str().unwrap_or("").to_owned();
        strings(&group, name, &[text])?;
    }
    let settings = serde_json::to_string(&value["classification_settings"])?;
    strings(&group, "classification_settings_json", &[settings])?;
    for (name, field) in [
        ("diagnostics_schema_version", "schema_version"),
        ("checkpoint_format_version", "checkpoint_format_version"),
    ] {
        let number = value[field].as_u64().unwrap_or(0);
        let dataset = vector::<u32>(&group, name, 1)?;
        dataset.write_raw(&[u32::try_from(number)?])?;
        encoding(&dataset, "array", "0.2.0")?;
    }
    Ok(())
}

/// `obs` columns: each one's share of a cell's spliced, unspliced and ambiguous counts.
const FRACTIONS: [(&str, &str); 2] = [
    ("unspliced_fraction", "unspliced"),
    ("ambiguous_fraction", "ambiguous"),
];

fn write_fractions(
    batch: &SparseBatch,
    layers: &[String],
    datasets: &[H5Dataset],
    cell_offset: usize,
) -> Result<()> {
    let total = |cell: usize, wanted: &[&str]| -> u64 {
        layers
            .iter()
            .zip(&batch.layers)
            .filter(|(name, _)| wanted.contains(&name.as_str()))
            .flat_map(|(_, layer)| &layer[cell])
            .map(|&(_, count)| u64::from(count))
            .sum()
    };
    for ((_, layer), dataset) in FRACTIONS.iter().zip(datasets) {
        let values: Vec<f32> = (0..batch.keys.len())
            .map(|cell| {
                let all = total(cell, &["spliced", "unspliced", "ambiguous"]);
                (total(cell, &[layer]) as f64 / all.max(1) as f64) as f32
            })
            .collect();
        if !values.is_empty() {
            dataset.write_slice(&[cell_offset as u64], &[values.len() as u64], &values)?;
        }
    }
    Ok(())
}

fn total_row(batch: &SparseBatch, cell: usize) -> Result<BTreeMap<u32, u64>> {
    let mut row = BTreeMap::<u32, u64>::new();
    for layer in &batch.layers {
        for &(gene, count) in &layer[cell] {
            let entry = row.entry(gene).or_default();
            *entry = entry
                .checked_add(u64::from(count))
                .context("total count overflow")?;
        }
    }
    Ok(row)
}

fn output_limit(budget_bytes: &mut impl FnMut() -> usize) -> Result<usize> {
    let limit = budget_bytes();
    ensure!(
        limit > 0,
        "output memory budget exhausted: component=resource_budget effective_limit_bytes=0; checkpoints retained"
    );
    Ok(limit)
}

fn check_output_usage(estimated: usize, limit: usize, component: &str) -> Result<()> {
    ensure!(
        estimated <= limit,
        "output memory budget exceeded: component={component} estimated_bytes={estimated} effective_limit_bytes={limit}; checkpoints retained; rerun with smaller --cell-batch-size or a larger memory allocation"
    );
    Ok(())
}

fn estimated_gene_metadata_bytes(checkpoint: &Checkpoint) -> usize {
    let genes = &checkpoint.manifest.metadata.genes;
    genes
        .iter()
        .map(|gene| {
            gene.id
                .len()
                .saturating_add(gene.name.len())
                .saturating_add(gene.chrom.len())
                .saturating_add(gene.strand.len())
                .saturating_add(4 * std::mem::size_of::<String>())
                .saturating_add(64)
        })
        .fold(0usize, usize::saturating_add)
        .saturating_mul(2)
}

fn estimated_cell_metadata_bytes(checkpoint: &Checkpoint, batch: &SparseBatch) -> usize {
    let meta = &checkpoint.manifest.metadata;
    batch
        .keys
        .iter()
        .map(|key| {
            let (sample, barcode) = key.split_once('|').unwrap_or(("", key));
            let id_len = meta
                .sample
                .len()
                .saturating_add(meta.gem.len())
                .saturating_add(barcode.len())
                .saturating_add(if sample.is_empty() {
                    1
                } else {
                    sample.len().saturating_add(2)
                });
            id_len
                .saturating_add(sample.len())
                .saturating_mul(3)
                .saturating_add(2 * std::mem::size_of::<String>())
                .saturating_add(std::mem::size_of::<&str>())
        })
        .fold(0usize, usize::saturating_add)
        .saturating_add(128)
}

/// Checks that the exported cell identifiers are unique.
///
/// With sample prefixing the identifier carries the sample of origin, so
/// uniqueness holds by construction. With native identifiers (`--no-sample-prefix`)
/// two samples can share a barcode, which would silently merge cells; that case
/// is rejected instead.
fn ensure_unique_cell_ids(checkpoint: &Checkpoint) -> Result<()> {
    if checkpoint.manifest.metadata.sample_prefix {
        return Ok(());
    }
    let mut seen: BTreeMap<String, String> = BTreeMap::new();
    for batch_index in 0..checkpoint.manifest.batches.len() {
        let batch = checkpoint.read_batch(batch_index)?;
        for key in &batch.keys {
            let (id, _) = checkpoint.manifest.metadata.cell_id(key);
            if let Some(previous) = seen.insert(id.clone(), key.clone()) {
                anyhow::bail!(
                    "duplicate cell identifier {id}: cells {previous} and {key} are distinct cells. \
                     Run without --no-sample-prefix, or confirm the samples use disjoint barcodes"
                );
            }
        }
    }
    Ok(())
}

fn write_cell_metadata(
    checkpoint: &Checkpoint,
    batch: &SparseBatch,
    ids: &H5Dataset,
    samples: Option<&H5Dataset>,
    cell_offset: usize,
) -> Result<()> {
    let mut cell_ids = Vec::with_capacity(batch.keys.len());
    let mut sample_ids = samples.map(|_| Vec::with_capacity(batch.keys.len()));
    for key in &batch.keys {
        let (id, sample) = checkpoint.manifest.metadata.cell_id(key);
        cell_ids.push(id);
        if let Some(sample_ids) = &mut sample_ids {
            sample_ids.push(sample);
        }
    }
    write_strings(ids, &cell_ids, cell_offset)?;
    if let (Some(dataset), Some(sample_ids)) = (samples, sample_ids) {
        write_strings(dataset, &sample_ids, cell_offset)?;
    }
    Ok(())
}

fn estimated_h5ad_cell_bytes(batch: &SparseBatch, cell: usize) -> usize {
    let nnz = batch
        .layers
        .iter()
        .map(|layer| layer[cell].len())
        .fold(0usize, usize::saturating_add);
    nnz.saturating_mul(128).saturating_add(64)
}

fn h5ad_tile_end(batch: &SparseBatch, start: usize, available: usize) -> Result<usize> {
    let mut end = start;
    let mut used = 0usize;
    while end < batch.keys.len() {
        let next = estimated_h5ad_cell_bytes(batch, end);
        if end == start {
            check_output_usage(next, available, "h5ad_sparse_tile")?;
        } else if next > available.saturating_sub(used) {
            break;
        }
        used = used.saturating_add(next);
        end += 1;
    }
    Ok(end)
}

struct CsrTarget {
    data: H5Dataset,
    indices: H5Dataset,
    indptr: H5Dataset,
    offset: usize,
}
impl CsrTarget {
    fn create<T: H5Type>(group: &H5Group, cells: usize, genes: usize, nnz: u64) -> Result<Self> {
        encoding(group, "csr_matrix", "0.1.0")?;
        group.set_attr_array_numeric("shape", &[i64::try_from(cells)?, i64::try_from(genes)?])?;
        let len = usize::try_from(nnz)?;
        ensure!(nnz <= i64::MAX as u64, "CSR offset exceeds int64");
        Ok(Self {
            data: vector::<T>(group, "data", len)?,
            indices: vector::<i32>(group, "indices", len)?,
            indptr: vector::<i64>(
                group,
                "indptr",
                cells.checked_add(1).context("row count overflow")?,
            )?,
            offset: 0,
        })
    }
    fn write<T: H5Type + Copy>(
        &mut self,
        rows: &[Vec<(u32, T)>],
        cell_offset: usize,
    ) -> Result<()> {
        let mut ptr = Vec::with_capacity(rows.len() + 1);
        let nnz = rows.iter().try_fold(0usize, |sum, row| {
            sum.checked_add(row.len()).context("CSR overflow")
        })?;
        let mut indices = Vec::with_capacity(nnz);
        let mut data = Vec::with_capacity(nnz);
        ptr.push(i64::try_from(self.offset)?);
        for row in rows {
            for &(g, v) in row {
                indices.push(i32::try_from(g)?);
                data.push(v);
            }
            ptr.push(i64::try_from(
                self.offset
                    .checked_add(data.len())
                    .context("CSR overflow")?,
            )?);
        }
        if !data.is_empty() {
            let end = self
                .offset
                .checked_add(data.len())
                .context("CSR overflow")?;
            let (start, count) = ([self.offset as u64], [data.len() as u64]);
            self.data.write_slice(&start, &count, &data)?;
            self.indices.write_slice(&start, &count, &indices)?;
            self.offset = end;
        }
        self.indptr
            .write_slice(&[cell_offset as u64], &[ptr.len() as u64], &ptr)?;
        Ok(())
    }
}
fn atomic_output(path: &Path, write: impl FnOnce(&Path) -> Result<()>) -> Result<()> {
    let name = path
        .file_name()
        .context("output needs a filename")?
        .to_string_lossy();
    let partial = path.with_file_name(format!("{name}.partial-{:016x}", rand::random::<u64>()));
    write(&partial).with_context(|| {
        format!(
            "output failed; checkpoints and partial file {} retained",
            partial.display()
        )
    })?;
    let f = fs::File::open(&partial)?;
    f.sync_all()?;
    // Verify the backend can reopen the completed container before publication.
    H5File::open(&partial)?.close()?;
    fs::rename(&partial, path)?;
    fs::File::open(
        path.parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new(".")),
    )?
    .sync_all()?;
    Ok(())
}
pub fn write_h5ad(checkpoint: &Checkpoint, path: &Path) -> Result<()> {
    let diagnostics = crate::diagnostics::build_report(checkpoint)?;
    write_h5ad_with_report_with_budget(checkpoint, path, &diagnostics, || usize::MAX)
}

#[cfg(test)]
fn write_h5ad_with_budget(
    checkpoint: &Checkpoint,
    path: &Path,
    mut budget_bytes: impl FnMut() -> usize,
) -> Result<()> {
    let diagnostics = crate::diagnostics::build_report(checkpoint)?;
    write_h5ad_with_report_with_budget(checkpoint, path, &diagnostics, &mut budget_bytes)
}

pub(crate) fn write_h5ad_with_report_with_budget(
    checkpoint: &Checkpoint,
    path: &Path,
    diagnostics: &DiagnosticsReport,
    mut budget_bytes: impl FnMut() -> usize,
) -> Result<()> {
    ensure!(
        checkpoint.manifest.complete(),
        "counting is incomplete; resume counting before export"
    );
    ensure_unique_cell_ids(checkpoint)?;
    let cells = checkpoint.manifest.rows()?;
    let meta = &checkpoint.manifest.metadata;
    let mut has_samples = false;
    let mut x_nnz = 0u64;
    let mut layer_nnz = vec![0u64; meta.layers.len()];
    for i in 0..checkpoint.manifest.batches.len() {
        let limit = output_limit(&mut budget_bytes)?;
        let batch = checkpoint.read_batch_with_limit(i, limit)?;
        let batch_bytes = batch.estimated_memory_bytes();
        check_output_usage(batch_bytes, limit, "checkpoint_sparse_batch")?;
        for key in &batch.keys {
            has_samples |= !key.split_once('|').unwrap_or(("", key)).0.is_empty();
        }
        for cell in 0..batch.keys.len() {
            check_output_usage(
                batch_bytes.saturating_add(estimated_h5ad_cell_bytes(&batch, cell)),
                limit,
                "h5ad_sparse_tile",
            )?;
            x_nnz = x_nnz
                .checked_add(total_row(&batch, cell)?.len() as u64)
                .context("X size overflow")?;
        }
        for (l, total) in layer_nnz.iter_mut().enumerate() {
            *total = total
                .checked_add(checkpoint.manifest.batches[i].nnz[l])
                .context("layer size overflow")?;
        }
    }
    let metadata_limit = output_limit(&mut budget_bytes)?;
    check_output_usage(
        estimated_gene_metadata_bytes(checkpoint),
        metadata_limit,
        "gene_metadata",
    )?;
    atomic_output(path, |partial| {
        fs::File::create_new(partial)?;
        let file = H5File::create(partial)?;
        encoding(&file.root_group(), "anndata", "0.1.0")?;
        let (ids, samples, fractions) =
            metadata(&file, checkpoint, cells, has_samples, diagnostics)?;
        let mut x =
            CsrTarget::create::<f32>(&file.create_group("X")?, cells, meta.genes.len(), x_nnz)?;
        let group = file.create_group("layers")?;
        encoding(&group, "dict", "0.1.0")?;
        let mut targets = vec![];
        for (l, name) in meta.layers.iter().enumerate() {
            let sg = group.create_group(name)?;
            targets.push(CsrTarget::create::<u32>(
                &sg,
                cells,
                meta.genes.len(),
                layer_nnz[l],
            )?);
        }
        let mut cell_offset = 0;
        for i in 0..checkpoint.manifest.batches.len() {
            let limit = output_limit(&mut budget_bytes)?;
            let batch = checkpoint.read_batch_with_limit(i, limit)?;
            let batch_bytes = batch.estimated_memory_bytes();
            check_output_usage(
                batch_bytes.saturating_add(estimated_cell_metadata_bytes(checkpoint, &batch)),
                limit,
                "cell_metadata",
            )?;
            write_cell_metadata(checkpoint, &batch, &ids, samples.as_ref(), cell_offset)?;
            write_fractions(&batch, &meta.layers, &fractions, cell_offset)?;
            let available = limit.saturating_sub(batch_bytes);
            let mut start = 0;
            while start < batch.keys.len() {
                let end = h5ad_tile_end(&batch, start, available)?;
                let totals: Vec<Vec<_>> = (start..end)
                    .map(|cell| {
                        Ok(total_row(&batch, cell)?
                            .into_iter()
                            .map(|(gene, count)| (gene, count as f32))
                            .collect())
                    })
                    .collect::<Result<_>>()?;
                x.write(&totals, cell_offset + start)?;
                for (layer, target) in batch.layers.iter().zip(&mut targets) {
                    target.write(&layer[start..end], cell_offset + start)?;
                }
                start = end;
            }
            cell_offset += batch.keys.len();
        }
        ensure!(x.offset == usize::try_from(x_nnz)?, "X length mismatch");
        for (l, target) in targets.iter().enumerate() {
            ensure!(
                target.offset == usize::try_from(layer_nnz[l])?,
                "layer length mismatch"
            );
        }
        file.close()?;
        Ok(())
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::count_checkpoint::{Checkpoint, Metadata};
    use ndarray::array;

    #[test]
    fn failed_output_retains_partial_and_previous_file() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("existing.h5ad");
        std::fs::write(&path, "old").unwrap();
        let result = atomic_output(&path, |partial| {
            std::fs::write(partial, "incomplete")?;
            anyhow::bail!("simulated OOM or disk failure");
        });
        assert!(result.is_err());
        assert_eq!(std::fs::read_to_string(path).unwrap(), "old");
        assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 2);
    }

    #[test]
    fn sparse_output_tiles_shrink_to_the_available_budget() {
        let batch = SparseBatch {
            keys: vec!["|a".into(), "|b".into(), "|c".into()],
            layers: (0..3)
                .map(|_| {
                    vec![
                        vec![(0, 1), (1, 1)],
                        vec![(0, 1), (1, 1)],
                        vec![(0, 1), (1, 1)],
                    ]
                })
                .collect(),
        };
        assert_eq!(h5ad_tile_end(&batch, 0, 900).unwrap(), 1);
        assert_eq!(h5ad_tile_end(&batch, 1, 900).unwrap(), 2);
    }

    #[test]
    fn streams_h5ad_and_preserves_exact_layers() {
        let dir = tempfile::tempdir().unwrap();
        let mut checkpoint =
            Checkpoint::create(&dir.path().join("counts"), Metadata::test_metadata()).unwrap();
        for (key, n) in [("|a", 70_000), ("S|b", 3)] {
            let layers = [
                ("spliced".into(), array![[n], [0]]),
                ("unspliced".into(), array![[0], [2]]),
                ("ambiguous".into(), array![[0], [0]]),
            ]
            .into();
            checkpoint
                .commit_batch(0, 0, &layers, &[key.into()])
                .unwrap();
        }
        checkpoint.finish_source(0).unwrap();
        let h5ad = dir.path().join("test.h5ad");
        write_h5ad_with_budget(&checkpoint, &h5ad, || 256 * 1024).unwrap();
        let file = hdf5::File::open(&h5ad).unwrap();
        assert_eq!(
            file.dataset("layers/spliced/data")
                .unwrap()
                .read_raw::<u32>()
                .unwrap(),
            [70_000, 3]
        );
        assert_eq!(
            file.dataset("X/indptr").unwrap().read_raw::<i64>().unwrap(),
            [0, 2, 4]
        );
        assert_eq!(
            file.dataset("X/data").unwrap().read_raw::<f32>().unwrap(),
            [70_000., 2., 3., 2.]
        );
        let ids = file
            .dataset("obs/_index")
            .unwrap()
            .read_raw::<hdf5::types::VarLenUnicode>()
            .unwrap();
        assert_eq!(
            ids.iter().map(|s| s.as_str()).collect::<Vec<_>>(),
            ["test:a", "test_S:b"]
        );
    }

    #[test]
    fn obs_fractions_leave_spanning_out_and_are_zero_for_empty_cells() {
        let dir = tempfile::tempdir().unwrap();
        let mut metadata = Metadata::test_metadata();
        metadata.layers.push("spanning".into());
        let mut checkpoint = Checkpoint::create(&dir.path().join("counts"), metadata).unwrap();
        // Two batches, so the second is written at an offset.
        for (key, s, u, a, x) in [("|a", 5, 3, 2, 7), ("|b", 0, 0, 0, 4)] {
            let layers = [
                ("spliced".into(), array![[s], [0]]),
                ("unspliced".into(), array![[0], [u]]),
                ("ambiguous".into(), array![[a], [0]]),
                ("spanning".into(), array![[x], [0]]),
            ]
            .into();
            checkpoint
                .commit_batch(0, 0, &layers, &[key.into()])
                .unwrap();
        }
        checkpoint.finish_source(0).unwrap();
        let out = dir.path().join("fractions.h5ad");
        write_h5ad(&checkpoint, &out).unwrap();
        let file = hdf5::File::open(&out).unwrap();
        for (name, expected) in [("unspliced", [0.3, 0.]), ("ambiguous", [0.2, 0.])] {
            let ds = file.dataset(&format!("obs/{name}_fraction")).unwrap();
            assert_eq!(ds.read_raw::<f32>().unwrap(), expected, "{name}");
        }
    }

    #[test]
    fn writers_stream_large_batches_through_small_conversion_tiles() {
        let dir = tempfile::tempdir().unwrap();
        let mut metadata = Metadata::test_metadata();
        metadata.genes = (0..512)
            .map(|i| crate::count_checkpoint::Gene {
                id: format!("G{i}"),
                name: format!("gene{i}"),
                chrom: "1".into(),
                strand: "+".into(),
                start: i as i64,
                end: i as i64 + 1,
            })
            .collect();
        let mut checkpoint = Checkpoint::create(&dir.path().join("counts"), metadata).unwrap();
        let keys: Vec<_> = (0..100).map(|cell| format!("|c{cell}")).collect();
        let mut layers = std::collections::HashMap::new();
        for (name, offset, value) in [
            ("spliced", 0, 1),
            ("unspliced", 50, 2),
            ("ambiguous", 100, 3),
        ] {
            let mut values = ndarray::Array2::<u32>::zeros((512, 100));
            for cell in 0..100 {
                for gene in 0..50 {
                    values[(offset + gene, cell)] = value;
                }
            }
            layers.insert(name.to_string(), values);
        }
        checkpoint.commit_batch(0, 1, &layers, &keys).unwrap();
        checkpoint.finish_source(0).unwrap();
        let h5ad = dir.path().join("tiled.h5ad");
        write_h5ad_with_budget(&checkpoint, &h5ad, || 512 * 1024).unwrap();

        let file = hdf5::File::open(&h5ad).unwrap();
        assert_eq!(
            file.dataset("layers/spliced/data")
                .unwrap()
                .read_raw::<u32>()
                .unwrap(),
            vec![1; 5_000]
        );
        let x = file.dataset("X/data").unwrap().read_raw::<f32>().unwrap();
        assert_eq!(x.len(), 15_000);
        assert_eq!(&x[..50], &[1.; 50]);
    }

    /// What libhdf5 readers see: strings by value and type, numeric layout and filter.
    #[test]
    fn layout_and_strings_survive_a_libhdf5_read_back() {
        use hdf5::{filters::Filter, types::TypeDescriptor, types::VarLenUnicode};
        let dir = tempfile::tempdir().unwrap();
        let mut metadata = Metadata::test_metadata();
        metadata.genes[0].name = "Gène-α".into();
        metadata.genes[1].name = "L".repeat(9_000);
        let mut checkpoint = Checkpoint::create(&dir.path().join("counts"), metadata).unwrap();
        let long = format!("|{}", "é".repeat(5_000));
        for key in ["S|a", long.as_str(), "échantillon|c"] {
            let layers = [
                ("spliced".into(), array![[1], [2]]),
                ("unspliced".into(), array![[0], [0]]),
                ("ambiguous".into(), array![[0], [0]]),
            ]
            .into();
            checkpoint
                .commit_batch(0, 0, &layers, &[key.into()])
                .unwrap();
        }
        checkpoint.finish_source(0).unwrap();
        let out = dir.path().join("layout.h5ad");
        write_h5ad(&checkpoint, &out).unwrap();

        let file = hdf5::File::open(&out).unwrap();
        let text = |name: &str| {
            let ds = file.dataset(name).unwrap();
            assert_eq!(
                ds.dtype().unwrap().to_descriptor().unwrap(),
                TypeDescriptor::VarLenUnicode,
                "{name}"
            );
            assert_eq!(ds.chunk(), None, "{name}");
            ds.read_raw::<VarLenUnicode>()
                .unwrap()
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
        };
        assert_eq!(text("var/Gene"), ["Gène-α", &"L".repeat(9_000)]);
        assert_eq!(
            text("obs/_index"),
            [
                "test_S:a".to_string(),
                format!("test:{}", &long[1..]),
                "test_échantillon:c".into()
            ]
        );
        assert_eq!(text("obs/SampleID"), ["S", "", "échantillon"]);
        for (name, chunk) in [("X/data", 6), ("X/indptr", 4), ("var/Start", 2)] {
            let ds = file.dataset(name).unwrap();
            assert_eq!(ds.chunk(), Some(vec![chunk]), "{name}");
            assert_eq!(ds.filters(), [Filter::Deflate(2)], "{name}");
            assert!(!ds.is_resizable(), "{name}");
        }
    }

    #[test]
    fn a_nul_byte_in_a_gene_name_fails_instead_of_truncating() {
        let dir = tempfile::tempdir().unwrap();
        let mut metadata = Metadata::test_metadata();
        metadata.genes[0].name = "a\0b".into();
        let mut checkpoint = Checkpoint::create(&dir.path().join("counts"), metadata).unwrap();
        checkpoint.finish_source(0).unwrap();
        let out = dir.path().join("nul.h5ad");
        assert!(write_h5ad(&checkpoint, &out).is_err());
        assert!(!out.exists());
    }

    #[test]
    fn incomplete_or_corrupt_checkpoint_cannot_replace_existing_output() {
        let dir = tempfile::tempdir().unwrap();
        let c = Checkpoint::create(&dir.path().join("counts"), Metadata::test_metadata()).unwrap();
        let out = dir.path().join("old.h5ad");
        std::fs::write(&out, "previous valid output").unwrap();
        assert!(write_h5ad(&c, &out).is_err());
        assert_eq!(
            std::fs::read_to_string(&out).unwrap(),
            "previous valid output"
        );
    }

    #[test]
    fn output_budget_failure_retains_checkpoint_and_publishes_nothing() {
        let dir = tempfile::tempdir().unwrap();
        let mut checkpoint =
            Checkpoint::create(&dir.path().join("counts"), Metadata::test_metadata()).unwrap();
        let layers = [
            ("spliced".into(), array![[1], [0]]),
            ("unspliced".into(), array![[0], [0]]),
            ("ambiguous".into(), array![[0], [0]]),
        ]
        .into();
        checkpoint
            .commit_batch(0, 1, &layers, &["|a".into()])
            .unwrap();
        checkpoint.finish_source(0).unwrap();
        let shard = checkpoint.root.join(&checkpoint.manifest.batches[0].file);
        let output = dir.path().join("too-small.h5ad");

        let error = write_h5ad_with_budget(&checkpoint, &output, || 1)
            .unwrap_err()
            .to_string();

        assert!(
            error.contains("component=checkpoint_sparse_batch"),
            "{error}"
        );
        assert!(shard.exists());
        assert!(!output.exists());
    }

    #[test]
    fn empty_checkpoint_writes_valid_zero_cell_shapes() {
        let dir = tempfile::tempdir().unwrap();
        let mut c =
            Checkpoint::create(&dir.path().join("counts"), Metadata::test_metadata()).unwrap();
        c.finish_source(0).unwrap();
        let out = dir.path().join("empty.h5ad");
        write_h5ad_with_budget(&c, &out, || 256 * 1024).unwrap();
        let file = hdf5::File::open(&out).unwrap();
        assert_eq!(
            file.dataset("X/indptr").unwrap().read_raw::<i64>().unwrap(),
            [0]
        );
        assert_eq!(file.dataset("X/data").unwrap().size(), 0);
    }
}
