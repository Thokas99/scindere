---
title: Supported workflows
---

All commands read position-sorted BAM files and a GTF, plain or gzip-compressed, of the same genome. All of them except [`run -c`](#smart-seq2) first write a [barcode-sorted copy next to the BAM](quick-start.md#2-count).

| Workflow | Command | Inputs |
|---|---|---|
| Generic BAM | `run` | BAM, GTF, optional whitelist |
| 10x Genomics | `run10x` | Cell Ranger sample folder, GTF |
| BD Rhapsody WTA | `runbd` | Bioproduct BAM or pipeline folder, GTF |
| Smart-seq2 | `run -c` | One BAM per cell, GTF |

## Generic BAM

```sh
scindere run sample.bam genes.gtf \
  --bcfile barcodes.tsv \
  --cb-tag CB --ub-tag UB \
  --sampleid sample --outputfolder results
```

Without `--cb-tag` and `--ub-tag`, Scindere looks for `CB`/`UB` or `XC`/`XM` in the first reads. Name other tags explicitly.

For a BAM that holds several samples, add `--sample-tag` with the tag that names the sample. The sample becomes part of the cell ID.

!!! warning "Merge lanes of one library before counting"

    `run` refuses several BAM files unless `-c` says each is one cell, and with `-c` their file names must differ. Merge lanes first:

    ```sh
    samtools merge sample.bam lane1.bam lane2.bam
    ```

## 10x Genomics Cell Ranger

Pass the sample folder that contains `outs/`:

```sh
scindere run10x sample/ genes.gtf
```

Scindere reads:

- `outs/possorted_genome_bam.bam`
- `outs/filtered_feature_bc_matrix/barcodes.tsv.gz`, or `outs/filtered_gene_bc_matrices/<genome>/barcodes.tsv`

It counts the cells in that barcode list, using the `CB` and `UB` tags. Output goes to `sample/velocyto/sample.h5ad`, named after the folder. Choose another path with `--output`:

```sh
scindere run10x sample/ genes.gtf \
  --output results/sample.h5ad
```

`run10x` stops if the output file already exists. Resume an interrupted run with `--resume-from`. See [interrupted runs](../user-guide/troubleshooting.md#creating-checkpoint-choose-a-new-path).

## BD Rhapsody WTA

Pass the pipeline folder or the `[sample]_Bioproduct.bam` file (`Combined_` prefix accepted):

```sh
scindere runbd bd/ --gtf genes.gtf

scindere runbd sample_Bioproduct.bam \
  --gtf genes.gtf \
  --threads 16 --memory 32G \
  --output sample.h5ad
```

The GTF can be positional or given with `--gtf`. `runbd` applies these conventions:

- `CB` is a cell label number, stored as an integer or as a decimal string; a run in which every read is rejected stops with an error
- `MA` (RSEC-adjusted) is the molecular identifier. The raw `MR` tag is never used.
- only reads with `CN:Z:T` (putative cells) are counted

It reads the whitelist from `[sample]_RSEC_MolsPerCell_MEX.zip` beside the BAM, if present, and writes the extracted list there as `[sample]_RSEC_MolsPerCell_MEX.barcodes.tsv`. Override it with `--bcfile`. An archive that cannot be read, or a list that cannot be written, stops the run. Without any whitelist, the [molecule filter](../user-guide/configuration.md#cells-and-identifiers) applies. `--min-molecules 0` keeps every cell.

### Molecules that share a UMI

BD UMIs are 8 bases and corrected per gene, so molecules of different genes in one cell often share a UMI. **Without `--experimental-gene-umi`, such molecules are dropped**, more of them the deeper the cell.

`--experimental-gene-umi` counts them separately: the reads of one sample, cell and UMI form one molecule for each group of overlapping compatible genes. A read compatible with genes of two groups joins them, and the molecule is then dropped as before. Molecules supported by a single read are kept. The flag is experimental: its counts have not been validated against BD's own molecule tables. It works with every `--logic` except `SmartSeq2`.

Add `--sample-tag ST` only for a multiplexed BAM. Single-sample Bioproduct BAMs have no `ST` tag.

## Smart-seq2

One position-sorted BAM per cell, each with a different file name. `-c` treats each file as one cell, `-U` counts reads instead of UMIs.

```sh
scindere run -c -U -l SmartSeq2 \
  cells/*.bam genes.gtf \
  --outputfolder results --sampleid plate
```

Cell IDs are `plate:<BAM file name>`. The output has an extra `spanning` layer. Cells with 80 or fewer spliced plus unspliced counts are dropped, unless you set `--min-molecules`.

## Slurm and Apptainer

The [Slurm example](https://github.com/Thokas99/scindere/blob/main/examples/slurm/scindere.sbatch) requests 8 CPUs and 64 GB, runs `run` with JSONL telemetry, and writes to `results/`. Submit it from a checkout:

```sh
sbatch --export=ALL,\
BAM=/data/sample.bam,\
GTF=/ref/genes.gtf,\
BARCODES=/data/barcodes.tsv \
examples/slurm/scindere.sbatch
```

For containers, see [Apptainer installation](installation.md#apptainer).
