//! Bounded HDF5 slice writes from immutable sparse count checkpoints.
use crate::count_checkpoint::{Checkpoint, SparseBatch, SparseRow};
use crate::diagnostics::DiagnosticsReport;
use anyhow::{ensure, Context, Result};
use hdf5::{types::VarLenUnicode, Dataset, Group, H5Type, Location};
use std::{collections::BTreeMap, fs, path::Path, str::FromStr};

fn string_attr(location: &Location, name: &str, value: &str) -> Result<()> {
    location
        .new_attr::<VarLenUnicode>()
        .shape(())
        .create(name)?
        .write_scalar(&VarLenUnicode::from_str(value)?)?;
    Ok(())
}
fn encoding(location: &Location, kind: &str, version: &str) -> Result<()> {
    string_attr(location, "encoding-type", kind)?;
    string_attr(location, "encoding-version", version)
}
fn strings(group: &Group, name: &str, values: &[String], encoded: bool) -> Result<()> {
    let data: Vec<_> = values
        .iter()
        .map(|s| VarLenUnicode::from_str(s))
        .collect::<std::result::Result<_, _>>()?;
    let ds = string_dataset(group, name, data.len(), encoded)?;
    ds.write_raw(&data)?;
    Ok(())
}
fn string_dataset(group: &Group, name: &str, len: usize, encoded: bool) -> Result<Dataset> {
    let ds = group
        .new_dataset::<VarLenUnicode>()
        .shape(len)
        .create(name)?;
    if encoded {
        encoding(&ds, "string-array", "0.2.0")?;
    }
    Ok(ds)
}
fn write_strings(dataset: &Dataset, values: &[String], offset: usize) -> Result<()> {
    let data: Vec<_> = values
        .iter()
        .map(|s| VarLenUnicode::from_str(s))
        .collect::<std::result::Result<_, _>>()?;
    if !data.is_empty() {
        dataset.write_slice(&data, offset..offset + data.len())?;
    }
    Ok(())
}
fn vector<T: H5Type>(group: &Group, name: &str, len: usize) -> Result<Dataset> {
    let builder = group.new_dataset::<T>().shape(len);
    Ok(if len == 0 {
        builder.create(name)?
    } else {
        builder.chunk(len.min(65_536)).deflate(2).create(name)?
    })
}
fn dataframe(group: &Group, index: &str, columns: &[&str]) -> Result<()> {
    encoding(group, "dataframe", "0.2.0")?;
    string_attr(group, "_index", index)?;
    let cols: Vec<_> = columns
        .iter()
        .map(|s| VarLenUnicode::from_str(s))
        .collect::<std::result::Result<_, _>>()?;
    group
        .new_attr::<VarLenUnicode>()
        .shape(cols.len())
        .create("column-order")?
        .write_raw(&cols)?;
    Ok(())
}
fn metadata(
    file: &hdf5::File,
    checkpoint: &Checkpoint,
    cells: usize,
    has_samples: bool,
    anndata: bool,
    diagnostics: &DiagnosticsReport,
) -> Result<(Dataset, Option<Dataset>)> {
    let genes = &checkpoint.manifest.metadata.genes;
    let obs = file.create_group(if anndata { "obs" } else { "col_attrs" })?;
    if anndata {
        dataframe(
            &obs,
            "_index",
            if has_samples { &["SampleID"] } else { &[] },
        )?;
    }
    let ids = string_dataset(
        &obs,
        if anndata { "_index" } else { "CellID" },
        cells,
        anndata,
    )?;
    let samples = has_samples
        .then(|| string_dataset(&obs, "SampleID", cells, anndata))
        .transpose()?;
    let var = file.create_group(if anndata { "var" } else { "row_attrs" })?;
    if anndata {
        dataframe(
            &var,
            "Accession",
            &["Gene", "Chromosome", "Strand", "Start", "End"],
        )?;
    }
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
        strings(&var, name, &values, anndata)?;
    }
    for (name, values) in [
        ("Start", genes.iter().map(|g| g.start).collect::<Vec<_>>()),
        ("End", genes.iter().map(|g| g.end).collect()),
    ] {
        let ds = vector::<i64>(&var, name, values.len())?;
        ds.write_raw(&values)?;
        if anndata {
            encoding(&ds, "array", "0.2.0")?;
        }
    }
    for name in if anndata {
        &["uns", "obsm", "varm", "obsp", "varp"][..]
    } else {
        &["row_graphs", "col_graphs"][..]
    } {
        let group = file.create_group(name)?;
        if anndata {
            encoding(&group, "dict", "0.1.0")?;
        }
    }
    if !anndata {
        let attrs = file.create_group("attrs")?;
        strings(&attrs, "LOOM_SPEC_VERSION", &["3.0.0".into()], false)?;
        loom_provenance(&attrs, diagnostics)?;
    } else {
        h5ad_provenance(&file.group("uns")?, diagnostics)?;
    }
    Ok((ids, samples))
}

fn h5ad_provenance(uns: &Group, diagnostics: &DiagnosticsReport) -> Result<()> {
    let group = uns.create_group("scindere")?;
    encoding(&group, "dict", "0.1.0")?;
    let value = &diagnostics.value;
    for (name, field) in [
        ("scindere_version", "scindere_version"),
        ("classification_mode", "classification_mode"),
        ("diagnostics_status", "status"),
    ] {
        let text = value[field].as_str().unwrap_or("").to_owned();
        strings(&group, name, &[text], true)?;
    }
    let settings = serde_json::to_string(&value["classification_settings"])?;
    strings(&group, "classification_settings_json", &[settings], true)?;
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

fn loom_provenance(attrs: &Group, diagnostics: &DiagnosticsReport) -> Result<()> {
    let value = &diagnostics.value;
    for (name, field) in [
        ("scindere_version", "scindere_version"),
        ("scindere_classification_mode", "classification_mode"),
        ("scindere_diagnostics_status", "status"),
    ] {
        strings(
            attrs,
            name,
            &[value[field].as_str().unwrap_or("").to_owned()],
            false,
        )?;
    }
    strings(
        attrs,
        "scindere_classification_settings_json",
        &[serde_json::to_string(&value["classification_settings"])?],
        false,
    )?;
    for (name, field) in [
        ("scindere_diagnostics_schema_version", "schema_version"),
        (
            "scindere_checkpoint_format_version",
            "checkpoint_format_version",
        ),
    ] {
        let number = value[field].as_u64().unwrap_or(0);
        let dataset = vector::<u32>(attrs, name, 1)?;
        dataset.write_raw(&[u32::try_from(number)?])?;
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
                .saturating_add(std::mem::size_of::<VarLenUnicode>())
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
    ids: &Dataset,
    samples: Option<&Dataset>,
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

fn loom_tile_shape(genes: usize, cells: usize, available: usize) -> Result<(usize, usize)> {
    if genes == 0 || cells == 0 {
        return Ok((0, 0));
    }
    let max_elements = available / 12;
    check_output_usage(1, max_elements, "loom_matrix_tile")?;
    let gene_tile = genes.min(256).min(max_elements).max(1);
    let cell_tile = cells.min((max_elements / gene_tile).max(1));
    Ok((gene_tile, cell_tile))
}

struct CsrTarget {
    data: Dataset,
    indices: Dataset,
    indptr: Dataset,
    offset: usize,
}
impl CsrTarget {
    fn create<T: H5Type>(group: &Group, cells: usize, genes: usize, nnz: u64) -> Result<Self> {
        encoding(group, "csr_matrix", "0.1.0")?;
        group
            .new_attr::<i64>()
            .shape(2)
            .create("shape")?
            .write_raw(&[i64::try_from(cells)?, i64::try_from(genes)?])?;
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
            self.data.write_slice(&data[..], self.offset..end)?;
            self.indices.write_slice(&indices[..], self.offset..end)?;
            self.offset = end;
        }
        self.indptr
            .write_slice(&ptr[..], cell_offset..cell_offset + ptr.len())?;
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
    hdf5::File::open(&partial)?.close()?;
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
        let file = hdf5::File::create_excl(partial)?;
        encoding(&file, "anndata", "0.1.0")?;
        let (ids, samples) = metadata(&file, checkpoint, cells, has_samples, true, diagnostics)?;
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
        file.flush()?;
        drop(targets);
        drop(group);
        drop(x);
        file.close()?;
        Ok(())
    })
}
pub fn write_loom(checkpoint: &Checkpoint, path: &Path) -> Result<()> {
    let diagnostics = crate::diagnostics::build_report(checkpoint)?;
    write_loom_with_report_with_budget(checkpoint, path, &diagnostics, || usize::MAX)
}

#[cfg(test)]
fn write_loom_with_budget(
    checkpoint: &Checkpoint,
    path: &Path,
    mut budget_bytes: impl FnMut() -> usize,
) -> Result<()> {
    let diagnostics = crate::diagnostics::build_report(checkpoint)?;
    write_loom_with_report_with_budget(checkpoint, path, &diagnostics, &mut budget_bytes)
}

pub(crate) fn write_loom_with_report_with_budget(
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
    let genes = meta.genes.len();
    let mut has_samples = false;
    for i in 0..checkpoint.manifest.batches.len() {
        let limit = output_limit(&mut budget_bytes)?;
        let batch = checkpoint.read_batch_with_limit(i, limit)?;
        check_output_usage(
            batch.estimated_memory_bytes(),
            limit,
            "checkpoint_sparse_batch",
        )?;
        for key in &batch.keys {
            has_samples |= !key.split_once('|').unwrap_or(("", key)).0.is_empty();
        }
    }
    let metadata_limit = output_limit(&mut budget_bytes)?;
    check_output_usage(
        estimated_gene_metadata_bytes(checkpoint),
        metadata_limit,
        "gene_metadata",
    )?;
    atomic_output(path, |partial| {
        let file = hdf5::File::create_excl(partial)?;
        let (ids, samples) = metadata(&file, checkpoint, cells, has_samples, false, diagnostics)?;
        let total_dataset = matrix::<f32>(&file, "matrix", genes, cells)?;
        let group = file.create_group("layers")?;
        let narrow = meta.dtype == "uint16";
        let mut targets = vec![];
        for name in &meta.layers {
            targets.push(if narrow {
                matrix::<u16>(&group, name, genes, cells)?
            } else {
                matrix::<u32>(&group, name, genes, cells)?
            });
        }
        let mut cell_offset = 0;
        let mut overflow = 0u64;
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
            let width = batch.keys.len();
            if width == 0 {
                continue;
            }
            let available = limit.saturating_sub(batch_bytes);
            let (gene_tile, cell_tile) = loom_tile_shape(genes, width, available)?;
            for cell_start in (0..width).step_by(cell_tile.max(1)) {
                let cell_end = (cell_start + cell_tile).min(width);
                for start in (0..genes).step_by(gene_tile.max(1)) {
                    let end = (start + gene_tile).min(genes);
                    let mut total =
                        ndarray::Array2::<f32>::zeros((end - start, cell_end - cell_start));
                    for (l, target) in targets.iter().enumerate() {
                        let mut tile =
                            ndarray::Array2::<u32>::zeros((end - start, cell_end - cell_start));
                        for (tile_cell, c) in (cell_start..cell_end).enumerate() {
                            let row = &batch.layers[l][c];
                            let first = row.partition_point(|&(g, _)| (g as usize) < start);
                            let last = row.partition_point(|&(g, _)| (g as usize) < end);
                            for &(g, v) in &row[first..last] {
                                let position = (g as usize - start, tile_cell);
                                tile[position] = v;
                                total[position] += v as f32;
                            }
                        }
                        if narrow {
                            let narrowed = tile.mapv(|v| {
                                if v > u16::MAX as u32 {
                                    overflow += 1;
                                }
                                v.min(u16::MAX as u32) as u16
                            });
                            target.write_slice(
                                narrowed.view(),
                                (start..end, cell_offset + cell_start..cell_offset + cell_end),
                            )?;
                        } else {
                            target.write_slice(
                                tile.view(),
                                (start..end, cell_offset + cell_start..cell_offset + cell_end),
                            )?;
                        }
                    }
                    total_dataset.write_slice(
                        total.view(),
                        (start..end, cell_offset + cell_start..cell_offset + cell_end),
                    )?;
                }
            }
            cell_offset += width;
        }
        if overflow > 0 {
            log::warn!("{overflow} layer values saturated by --dtype uint16; checkpoints retain exact uint32 counts");
        }
        file.flush()?;
        drop(targets);
        drop(group);
        drop(total_dataset);
        file.close()?;
        Ok(())
    })
}
fn matrix<T: H5Type>(group: &Group, name: &str, genes: usize, cells: usize) -> Result<Dataset> {
    let builder = group.new_dataset::<T>().shape((genes, cells));
    Ok(if genes == 0 || cells == 0 {
        builder.create(name)?
    } else {
        builder
            .chunk((genes.min(256), cells.min(100)))
            .deflate(2)
            .create(name)?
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
    fn sparse_and_dense_output_tiles_shrink_to_the_available_budget() {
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
        let (genes, cells) = loom_tile_shape(1_000, 100, 1_200).unwrap();
        assert_eq!((genes, cells), (100, 1));
        assert!(genes * cells * 12 <= 1_200);
    }

    #[test]
    fn streams_all_formats_and_preserves_exact_layers() {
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
        let loom = dir.path().join("test.loom");
        write_h5ad_with_budget(&checkpoint, &h5ad, || 256 * 1024).unwrap();
        write_loom_with_budget(&checkpoint, &loom, || 256 * 1024).unwrap();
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
        let file = hdf5::File::open(&loom).unwrap();
        assert_eq!(
            file.dataset("layers/spliced")
                .unwrap()
                .read_raw::<u32>()
                .unwrap(),
            [70_000, 3, 0, 0]
        );
        assert_eq!(
            file.dataset("matrix").unwrap().read_raw::<f32>().unwrap(),
            [70_000., 3., 2., 2.]
        );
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
        let loom = dir.path().join("tiled.loom");
        write_h5ad_with_budget(&checkpoint, &h5ad, || 512 * 1024).unwrap();
        write_loom_with_budget(&checkpoint, &loom, || 512 * 1024).unwrap();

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
        let loom = hdf5::File::open(&loom).unwrap();
        let matrix = loom.dataset("matrix").unwrap().read_raw::<f32>().unwrap();
        assert_eq!(matrix[0], 1.);
        assert_eq!(matrix[50 * 100], 2.);
        assert_eq!(matrix[100 * 100], 3.);
        let spliced = loom
            .dataset("layers/spliced")
            .unwrap()
            .read_raw::<u32>()
            .unwrap();
        assert_eq!(spliced[0], 1);
        assert_eq!(spliced[51 * 100], 0);
    }

    #[test]
    fn loom_dtype_does_not_narrow_h5ad_counts() {
        let dir = tempfile::tempdir().unwrap();
        let mut metadata = Metadata::test_metadata();
        metadata.dtype = "uint16".into();
        let mut checkpoint = Checkpoint::create(&dir.path().join("counts"), metadata).unwrap();
        let layers = [
            ("spliced".into(), array![[70_000], [0]]),
            ("unspliced".into(), array![[3], [2]]),
            ("ambiguous".into(), array![[0], [0]]),
        ]
        .into();
        checkpoint
            .commit_batch(0, 0, &layers, &["|a".into()])
            .unwrap();
        checkpoint.finish_source(0).unwrap();
        let h5ad = dir.path().join("test.h5ad");
        let loom = dir.path().join("test.loom");
        write_h5ad(&checkpoint, &h5ad).unwrap();
        write_loom(&checkpoint, &loom).unwrap();

        let h5ad = hdf5::File::open(h5ad).unwrap();
        let data = h5ad.dataset("layers/spliced/data").unwrap();
        assert!(data.dtype().unwrap().is::<u32>());
        assert_eq!(data.read_raw::<u32>().unwrap(), [70_000]);
        assert_eq!(
            h5ad.dataset("X/data").unwrap().read_raw::<f32>().unwrap(),
            [70_003., 2.]
        );

        let loom = hdf5::File::open(loom).unwrap();
        let data = loom.dataset("layers/spliced").unwrap();
        assert!(data.dtype().unwrap().is::<u16>());
        assert_eq!(data.read_raw::<u16>().unwrap(), [u16::MAX, 0]);
        assert_eq!(
            loom.dataset("matrix").unwrap().read_raw::<f32>().unwrap(),
            [70_003., 2.]
        );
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
