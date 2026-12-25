---
title: Quick start
---

This page takes one BAM from inspection to a loaded AnnData object. [Install Scindere](installation.md) first.

You need:

- a position-sorted BAM with a cell-barcode tag and a UMI tag
- an **uncompressed** GTF of the same genome build. A `.gtf.gz` gives an empty matrix and no error.
- optionally, a barcode whitelist: one barcode per line, plain text or `.gz`

```sh
gunzip -k genes.gtf.gz   # only if your GTF is compressed
```

## 1. Inspect the BAM

`inspect` samples the BAM and writes no files.

```sh
scindere inspect sample.bam
```

For a 10x-style BAM the report looks like this:

```text
file: sample.bam
technology: 10x_genomics
cell-barcode tag: CB (360 reads)
umi tag: UB (360 reads)
integer cell labels: false
putative cells: 0/0 reads with CN=T
sample-tagged reads: 0 (use --sample-tag for single-sample BAMs)
barcoded reads: 360
```

- `technology` is a guess. `10x_genomics` means barcoded reads without BD's `CN=T`.
- For BD Rhapsody (`bd_rhapsody`), use [`runbd`](supported-workflows.md#bd-rhapsody-wta).
- Use `--sample-tag` only when `sample-tagged reads` is above 0 and the BAM holds several samples. The hint printed on that line says the opposite and is wrong.

## 2. Count

```sh
scindere run sample.bam genes.gtf \
  --bcfile barcodes.tsv \
  --cb-tag CB --ub-tag UB \
  --sampleid sample \
  --outputfolder results
```

!!! warning "Scindere writes next to your input BAM"

    Before counting, `run` writes a barcode-sorted copy, `cellsorted_sample.bam`, with `cellsorted_sample.bam.sort.json` and `cellsorted_sample.bam.sort.lock`. You need write access to that folder and disk space for the copy and for temporary sort files. Keep them until the run completes. A later run reuses them.

Always set `--sampleid` and `--outputfolder`. Without them, output goes to `velocyto/` beside the BAM, under the BAM name plus a random five-character suffix.

The run writes:

| Path | Content |
|---|---|
| `results/sample.h5ad` | Count matrix and layers |
| `results/sample.diagnostics.json` | What was filtered and why |
| `results/sample.counts/` | Checkpoint |

## 3. Check the result

A wrong tag or GTF can finish successfully with an empty matrix. Check `rates` in `results/sample.diagnostics.json`:

- `usable_alignment_rate` near 0: see `filtering.input_records_by_reason`
- `annotation_mapping_rate` near 0: the GTF does not match the BAM, or is compressed

See [troubleshooting](../user-guide/troubleshooting.md#the-matrix-is-empty) for causes.

## 4. Open in Python

The H5AD file has cells as rows and genes as columns. Genes are indexed by gene ID (`Accession`). Gene names are in `var["Gene"]`.

```python
import scanpy as sc

adata = sc.read_h5ad("results/sample.h5ad")
adata.var["gene_id"] = adata.var_names
adata.var_names = adata.var["Gene"].astype(str)
adata.var_names_make_unique()

adata.layers["spliced"]    # also "unspliced" and "ambiguous"
```

To add the layers to an object you already annotated, use `scvelo.utils.merge`. Cell IDs here look like `sample:AAACCTGA-1`, so make both objects use the same form first. This line assumes your object uses Cell Ranger barcodes (`AAACCTGA-1`):

```python
import scvelo as scv

adata.obs_names = adata.obs_names.str.split(":").str[-1]
merged = scv.utils.merge(annotated, adata)
```

Then follow the [scVelo documentation](https://scvelo.readthedocs.io/) for velocity estimation.

## Resume or export

Resume an interrupted run with the same command plus `--resume-from`:

```sh
scindere run sample.bam genes.gtf --bcfile barcodes.tsv --cb-tag CB --ub-tag UB \
  --sampleid sample --outputfolder results --resume-from results/sample.counts
```

Export a completed checkpoint again, without the BAM, GTF or whitelist:

```sh
scindere write-output results/sample.counts --outputfolder results
```

Resume and compatibility rules are in [output and recovery](../user-guide/output.md#checkpoint-format-and-compatibility). All flags are in the [command reference](../user-guide/configuration.md).
