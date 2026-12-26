<p align="center">
  <img src="https://thokas99.github.io/scindere/assets/scindere-mark.svg" width="120" alt="Scindere logo, a bar cut in two">
</p>
<h1 align="center">Scindere</h1>
<p align="center"><strong>Resource-aware RNA splicing quantification for single-cell transcriptomics.</strong></p>
<p align="center">
  <a href="https://github.com/Thokas99/scindere/actions/workflows/rust.yml"><img src="https://github.com/Thokas99/scindere/actions/workflows/rust.yml/badge.svg?branch=main" alt="Scindere Rust CI"></a>
  <a href="LICENSE"><img src="https://img.shields.io/github/license/Thokas99/scindere" alt="MIT license"></a>
  <a href="https://www.rust-lang.org/"><img src="https://img.shields.io/badge/Rust-1.89%2B-orange?logo=rust&logoColor=white" alt="Rust 1.89 or newer"></a>
  <img src="https://img.shields.io/badge/version-0.4.0-42566c" alt="Version 0.4.0">
  <img src="https://img.shields.io/badge/status-in%20development-7655a6" alt="In development">
</p>

Scindere counts spliced, unspliced and ambiguous molecules from single-cell and
single-nucleus BAM alignments with a genome-matched GTF. It supports RNA velocity
analysis but does not infer velocity; molecule classification follows velocyto, with the differences listed in the [changelog](CHANGELOG.md).

<p align="center">
  <img src="https://thokas99.github.io/scindere/assets/run-workflow.svg" alt="How a run works: reads from the BAM, with genes from the GTF, are sorted by cell, counted in batches that are each saved so a stopped run can resume, and written to sample.h5ad with spliced, unspliced and ambiguous layers." width="400">
  <br>
  <img src="https://thokas99.github.io/scindere/assets/quantification-workflow.svg" alt="A gene with two models, A and B, and one cell's molecules: 4 in exons of both are counted as spliced, 3 in an intron of both as unspliced, and 2 that are exonic in A but intronic in B as ambiguous." width="400">
</p>

## Install

You need Rust 1.89 or newer. No system HDF5 library is needed. See the [installation guide](https://thokas99.github.io/scindere/docs/getting-started/installation/).

~~~sh
cargo install --locked --git https://github.com/Thokas99/scindere --branch main
scindere --version
~~~

## Quick start

Use position-sorted BAM files and an **uncompressed** GTF of the same genome. Scindere writes a barcode-sorted copy of the BAM next to the input, so that folder must be writable.

~~~sh
# Which tags does this BAM use?
scindere inspect sample.bam

# 10x Genomics Cell Ranger sample folder
scindere run10x sample/ genes.gtf

# BD Rhapsody WTA pipeline folder
scindere runbd bd/ --gtf genes.gtf

# Other BAM with cell and UMI tags
scindere run sample.bam genes.gtf --cb-tag CB --ub-tag UB \
  --sampleid sample --outputfolder results
~~~

Each run writes an H5AD file with `spliced`, `unspliced` and `ambiguous` layers, a diagnostics report and a checkpoint.

## Documentation

- [Quick start](https://thokas99.github.io/scindere/docs/getting-started/quick-start/): inspect, count, open in Python, resume
- [Supported workflows](https://thokas99.github.io/scindere/docs/getting-started/supported-workflows/): 10x, BD Rhapsody, Smart-seq2, Slurm
- [Command reference](https://thokas99.github.io/scindere/docs/user-guide/configuration/): flags, defaults, coming from velocyto
- [Output and recovery](https://thokas99.github.io/scindere/docs/user-guide/output/)
- [Benchmarks](https://thokas99.github.io/scindere/docs/reference/benchmarks/): 0.3.1 timings on real 10x reads, plus older synthetic workloads

## Citation, credits and license

Scindere carries forward Rust implementation and engineering work from
[velocyto-rs](https://github.com/zqfang/velocyto-rs) and `velocyto-rs-lite`.
The molecule-classification method follows velocyto and La Manno et al.,
[“RNA velocity of single cells”](https://doi.org/10.1038/s41586-018-0414-6);
Scindere does not introduce a new classifier. See [Citation and credits](https://thokas99.github.io/scindere/docs/about/citation/)
and [CITATION.cff](CITATION.cff). Scindere is MIT licensed. The parts derived from velocyto-rs
stay BSD 2-Clause: keep [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) when redistributing.
