<p align="center">
  <img src="https://thokas99.github.io/scindere/assets/scindere-mark.svg" width="120" alt="Scindere logo, a bar cut in two">
</p>
<h1 align="center">Scindere</h1>
<p align="center"><strong>Resource-aware RNA splicing quantification for single-cell transcriptomics.</strong></p>
<p align="center">
  <a href="https://github.com/Thokas99/scindere/actions/workflows/rust.yml"><img src="https://github.com/Thokas99/scindere/actions/workflows/rust.yml/badge.svg?branch=main" alt="Scindere Rust CI"></a>
  <a href="https://crates.io/crates/scindere"><img src="https://img.shields.io/crates/v/scindere" alt="Version on crates.io"></a>
  <a href="LICENSE"><img src="https://img.shields.io/github/license/Thokas99/scindere" alt="MIT license"></a>
  <a href="https://www.rust-lang.org/"><img src="https://img.shields.io/badge/Rust-1.89%2B-orange?logo=rust&logoColor=white" alt="Rust 1.89 or newer"></a>
  <img src="https://img.shields.io/badge/status-in%20development-7655a6" alt="In development">
</p>

Scindere counts spliced, unspliced and ambiguous molecules per cell and gene. It
reads position-sorted single-cell or single-nucleus BAMs and a GTF of the same
genome, and writes H5AD. These counts are the input to RNA velocity; Scindere
does not infer velocity.

- Reads Cell Ranger sample folders, BD Rhapsody WTA output, Smart-seq2 BAMs (one
  per cell) and other BAMs with cell and UMI tags.
- Detects the read strand (10x 3' or 5') from the BAM and GTF in `run` and
  `run10x`.
- Saves counts to a checkpoint at every 25% of counting, so an interrupted run can resume.
- Needs no system HDF5, HTSlib or samtools.

## Install

With Rust 1.89 or newer:

~~~sh
cargo install --locked scindere
~~~

On Linux you also need a C linker (`build-essential` on Debian or Ubuntu). The
[installation guide](https://thokas99.github.io/scindere/docs/getting-started/installation/)
covers Git, local checkouts and Apptainer.

## Quick start

`inspect` reads a sample of the BAM, warns about problems and suggests the
command to run:

~~~sh
scindere inspect sample.bam genes.gtf
~~~

Then count with the command that matches your data:

~~~sh
# 10x Genomics Cell Ranger sample folder
scindere run10x sample/ genes.gtf

# BD Rhapsody WTA pipeline folder
scindere runbd bd/ --gtf genes.gtf

# Any BAM with cell and UMI tags
scindere run sample.bam genes.gtf --cb-tag CB --ub-tag UB \
  --sampleid sample --outputfolder results
~~~

Before you start:

- The GTF may be plain or gzip-compressed (`.gtf.gz`).
- Scindere writes a temporary barcode-sorted copy of the BAM next to the input, deleted when the run succeeds. That folder
  must be writable and have room for that copy and temporary sort files. Only
  `run -c` (Smart-seq2) skips the copy.

## Output

A run writes an H5AD file with `spliced`, `unspliced` and `ambiguous` layers, a
JSON report of what was filtered, and the checkpoint. The snippet below reads the
output of the `run` example above; `run10x` writes
`sample/velocyto/sample.h5ad` by default.

~~~python
import scanpy as sc

adata = sc.read_h5ad("results/sample.h5ad")
adata.layers["spliced"]  # also "unspliced" and "ambiguous"
~~~

Genes are indexed by gene ID; gene names are in `adata.var["Gene"]`.
`adata.obs` has `unspliced_fraction` and `ambiguous_fraction` for each cell. The
[quick start](https://thokas99.github.io/scindere/docs/getting-started/quick-start/)
shows how to check a result and merge the layers into an annotated object.

## How counting works

<p align="center">
  <img src="https://thokas99.github.io/scindere/assets/run-workflow.svg" alt="How a run works: reads from the BAM, with genes from the GTF, are sorted by cell, counted in batches that are each saved so a stopped run can resume, and written to sample.h5ad with spliced, unspliced and ambiguous layers." width="400">
  <br>
  <img src="https://thokas99.github.io/scindere/assets/quantification-workflow.svg" alt="A gene with two models, A and B, and one cell's molecules: 4 in exons of both are counted as spliced, 3 in an intron of both as unspliced, and 2 that are exonic in A but intronic in B as ambiguous." width="400">
</p>

Molecule classification follows velocyto, with the differences listed in the
[changelog](CHANGELOG.md). Counts depend on the annotation, so compare runs only
when they used the same GTF.

## Documentation

- [Quick start](https://thokas99.github.io/scindere/docs/getting-started/quick-start/): inspect, count, open in Python, resume
- [Supported workflows](https://thokas99.github.io/scindere/docs/getting-started/supported-workflows/): 10x, BD Rhapsody, Smart-seq2, Slurm
- [Command reference](https://thokas99.github.io/scindere/docs/user-guide/configuration/): flags, defaults, memory limit, coming from velocyto
- [Output and recovery](https://thokas99.github.io/scindere/docs/user-guide/output/): files, H5AD layout, checkpoints
- [Troubleshooting](https://thokas99.github.io/scindere/docs/user-guide/troubleshooting/)
- [Benchmarks](https://thokas99.github.io/scindere/docs/reference/benchmarks/): 0.3.1 timings on real 10x reads, plus older synthetic workloads

## Citation, credits and license

Scindere carries forward Rust implementation and engineering work from
[velocyto-rs](https://github.com/zqfang/velocyto-rs) and `velocyto-rs-lite`.
The molecule-classification method follows velocyto and La Manno et al.,
["RNA velocity of single cells"](https://doi.org/10.1038/s41586-018-0414-6);
Scindere does not introduce a new classifier. See
[Citation and credits](https://thokas99.github.io/scindere/docs/about/citation/)
and [CITATION.cff](CITATION.cff).

Scindere is MIT licensed. The parts derived from velocyto-rs stay BSD 2-Clause:
keep [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) when redistributing.
