---
title: Quick start
---

Take one BAM from inspection to an AnnData object. [Install Scindere](installation.md) first.

You need:

- a position-sorted BAM with a cell-barcode tag and a UMI tag
- an **uncompressed** GTF of the same genome build. A `.gtf.gz` stops the run.
- optionally, a barcode whitelist: one barcode per line, plain text or `.gz`

```sh
# only if your GTF is compressed
gunzip -k genes.gtf.gz
```

## 1. Inspect the BAM

`inspect` reads a sample from across the whole BAM and writes no files. Add your GTF to check its contig names and the read strand.

```sh
scindere inspect sample.bam genes.gtf
```

It reports the file, the reads, the tags, the genes and a verdict. The verdict for a 10x 3' BAM looks like this:

```text
VERDICT
  10x Genomics (Cell Ranger), human GRCh38
  single-end 90 bp, reads match the gene strand (like 10x 3')
  No problems found.

  Run:
    scindere run sample.bam genes.gtf --cb-tag CB --ub-tag UB \
      --sampleid sample --outputfolder results
  Have a list of real cells? Add: --bcfile barcodes.tsv
```

- Read every line marked `!!` before counting. Each names something that would spoil the run.
- `TAGS` shows the share of mapped reads that carry each tag. Counting needs a cell-barcode tag and a UMI tag.
- Percentages come from a sample. With a `.bai` index next to the BAM, the read count and the mapped share are exact.
- For BD Rhapsody, the command shown is [`runbd`](supported-workflows.md#bd-rhapsody-wta).

## 2. Count

```sh
scindere run sample.bam genes.gtf \
  --bcfile barcodes.tsv \
  --cb-tag CB --ub-tag UB \
  --sampleid sample \
  --outputfolder results
```

!!! warning "Scindere writes next to your input BAM"

    Before counting, `run` writes a temporary barcode-sorted copy, `cellsorted_sample.bam`, with `cellsorted_sample.bam.sort.json` and `cellsorted_sample.bam.sort.lock`. You need write access to that folder and disk space for the copy and for temporary sort files. The copy holds only [what counting reads](../user-guide/output.md#the-sorted-copy). A successful run deletes them. After a failed or killed run, keep them for `--resume-from`.

### Strand: 3' or 5'

`run` and `run10x` work out the strand before counting, from a sample of the BAM and the exons in your GTF. 10x 3' reads are sense to their gene; 10x 5' reads are antisense, except the first mate of a pair. The log states the shares and the choice:

```text
Read strand against the GTF: 4.4 % sense, 95.6 % antisense of 133247 sampled reads in exons
Counting reads as antisense (10x 5')
```

It needs at least 50 sampled reads in exons and at least 70 % of them one way. Otherwise it warns and counts reads as sense. `--five-prime` or `--forward-strand` sets the strand yourself, which is advised for a BAM cut down to a few genes. `runbd` always counts sense and warns if the reads disagree. `SmartSeq2` logic is unstranded and skips the check.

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
scindere run sample.bam genes.gtf \
  --bcfile barcodes.tsv \
  --cb-tag CB --ub-tag UB \
  --sampleid sample \
  --outputfolder results \
  --resume-from results/sample.counts
```

Export a completed checkpoint again, without the BAM, GTF or whitelist:

```sh
scindere write-output results/sample.counts \
  --outputfolder results
```

Resume and compatibility rules are in [output and recovery](../user-guide/output.md#checkpoint-format-and-compatibility). All flags are in the [command reference](../user-guide/configuration.md).
