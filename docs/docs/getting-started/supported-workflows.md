---
title: Supported Workflows
---


Scindere reads position-sorted BAM alignments and a GTF from the same genome
reference. The generic `run` command accepts one or more BAM files; specialized
subcommands locate or interpret platform-specific inputs. The `inspect`
command reports which conventions a BAM uses without counting it.

| Workflow | Command | Main inputs |
|---|---|---|
| Generic BAM | `run` | BAM file(s), GTF and optional barcode whitelist |
| 10x Genomics | `run10x` | Cell Ranger sample folder and GTF |
| BD Rhapsody WTA | `runbd` | Bioproduct BAM or pipeline folder, GTF |
| DropEst | `run-dropest` | DropEst-preprocessed BAM and GTF |
| Smart-seq2 | `run-smartseq2` | One position-sorted BAM per cell; no UMI counting |
| Any BAM | `inspect` | One position-sorted BAM (read-only inspection) |

## Generic BAM

Provide one or more position-sorted BAM files, the matching GTF and optionally
a barcode whitelist:

~~~sh
scindere run lane1.bam lane2.bam genes.gtf \
  --bcfile barcodes.tsv \
  --cb-tag CB --ub-tag UB \
  --sampleid sample --outputfolder results
~~~

If cell-barcode or UMI tags are omitted, Scindere uses its tag-detection
behavior. Use `--sample-tag` when a multi-sample BAM carries sample identity;
the sample is included in the cell identity. See [Quick Start](quick-start.md)
for expected output and recovery examples.

## 10x Genomics Cell Ranger

Pass the Cell Ranger sample folder containing `outs/` and its matching GTF.
Scindere locates the position-sorted BAM and filtered barcode file:

~~~sh
scindere run10x /data/cellranger/sample \
  genes.gtf --output-format h5ad
~~~

The default output folder is `<sample-folder>/velocyto` for compatibility.
Use the generic `run` command when you need to choose a custom output folder.
Molecular identifiers are the corrected `UB` tag; a read without it is reported
as an input filter rather than counted.
See the [10x example](https://github.com/Thokas99/scindere/blob/main/examples/10x/run.sh).

## BD Rhapsody WTA

Pass a `[sample]_Bioproduct.bam` file or the folder that contains it, plus the
matching GTF. `runbd` applies the platform's documented conventions: the cell
barcode is an integer cell-label index (`CB`), molecular identifiers are
RSEC-adjusted (`MA`), and only putative cells (`CN:Z:T`) are counted. The raw
`MR` sequence is never used as a fallback, so a read without `MA` is reported as
an input filter instead of being counted.

~~~sh
# Folder input: discovers the Bioproduct BAM, the RSEC barcode whitelist and
# the sample name
scindere runbd /data/bd/sample --gtf genes.gtf

# Explicit BAM input with count controls
scindere runbd sample_Bioproduct.bam --gtf genes.gtf \
  --threads 16 --memory 32G --output sample.h5ad
~~~

The whitelist is read from `[sample]_RSEC_MolsPerCell_MEX.zip` (`barcodes.tsv`
holds integer cell-label indexes) when present; pass `--bcfile` to override it.
Use `--sample-tag ST` only for a multi-sample BAM, since single-sample
Bioproduct BAMs carry no `ST` tag. Cell identifiers keep the integer label,
for example `<sampleid>:1`.

## Inspecting a BAM

`inspect` samples the first records of a position-sorted BAM and reports the
technology, the cell and UMI tags, whether cell labels are integers, how many
reads come from putative cells, and how many carry a sample tag:

~~~sh
scindere inspect sample.bam
~~~

Use it to choose a command before counting; it writes no output files.

## DropEst and Smart-seq2

`run-dropest` accepts DropEst-preprocessed BAM data. The separate
`dropest-bc-correct` command corrects barcodes from a two-column mapping.
`run-smartseq2` counts one position-sorted BAM per cell without UMIs.
Use `scindere --help` and each subcommand's `--help` for the current options.

## Slurm and Apptainer

The [Slurm example](https://github.com/Thokas99/scindere/blob/main/examples/slurm/scindere.sbatch)
sets scheduler resources, count batch controls and JSONL telemetry. Supply its
input paths with:

~~~sh
sbatch --export=ALL,\
BAM=/data/sample.bam,\
GTF=/ref/genes.gtf,\
BARCODES=/data/barcodes.tsv \
examples/slurm/scindere.sbatch
~~~

The repository also includes an [Apptainer definition](https://github.com/Thokas99/scindere/blob/main/apptainer/scindere.def)
for a Linux image with HDF5 runtime libraries. The `--count-memory-mb` setting
caps estimated counting components, not total job RSS. Resource snapshots also
adjust sorting and checkpoint export to available capacity; annotation and
runtime overhead remain outside the count estimate. See [Configuration](../user-guide/configuration.md).
