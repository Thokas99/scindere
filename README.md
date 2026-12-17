<p align="center">
  <img src="https://thokas99.github.io/scindere/assets/scindere-mark.svg" width="120" alt="Scindere branching transcript mark">
</p>
<h1 align="center">Scindere</h1>
<p align="center"><strong>Resource-aware RNA splicing quantification for single-cell transcriptomics.</strong></p>
<p align="center">
  <a href="https://github.com/Thokas99/scindere/actions/workflows/rust.yml"><img src="https://github.com/Thokas99/scindere/actions/workflows/rust.yml/badge.svg?branch=main" alt="Scindere Rust CI"></a>
  <a href="LICENSE"><img src="https://img.shields.io/github/license/Thokas99/scindere" alt="BSD 2-Clause license"></a>
  <a href="https://www.rust-lang.org/"><img src="https://img.shields.io/badge/Rust-1.89%2B-orange?logo=rust&logoColor=white" alt="Rust 1.89 or newer"></a>
  <img src="https://img.shields.io/badge/version-0.2.0-42566c" alt="Development version 0.2.0">
  <img src="https://img.shields.io/badge/status-in%20development-7655a6" alt="In development">
</p>

Scindere counts spliced, unspliced and ambiguous molecules from single-cell and
single-nucleus BAM alignments with a genome-matched GTF. It supports RNA velocity
analysis but does not infer velocity; molecule classification follows velocyto.

<p align="center">
  <img src="https://thokas99.github.io/scindere/assets/quantification-workflow.svg" alt="BAM, GTF and barcode inputs are grouped and classified into bounded batches, sparse checkpoints, then H5AD or Loom count layers." width="100%">
</p>

## Capabilities

- **Memory-aware processing:** adapts complete-barcode batches and checkpoint export to available memory.
- **Recoverable execution:** resumes validated checkpoints and exports completed runs without source alignments.
- **Scientific diagnostics:** writes checkpoint-backed, reconciled molecule accounting and versioned H5AD/Loom provenance.
- **Efficient storage:** commits compressed sparse count shards and streams them to output.
- **Platform flexibility:** generic BAM, 10x Genomics, BD Rhapsody WTA, DropEst and Smart-seq2 workflows.
- **Interoperability:** H5AD or Loom output with separate spliced, unspliced and ambiguous layers.
- **Inspectable inputs:** `inspect` reports the conventions a BAM uses before counting it.
- **HPC readiness:** Slurm and Apptainer examples, telemetry and scheduler-aware memory controls.

The `--count-memory-mb` option caps estimated counting components, not total
process RSS. Resource snapshots also adjust sorting, counting and checkpoint
export to Slurm, cgroup or host memory capacity. Annotation and runtime overhead
remain outside the counting estimate.

The generic `run` command also accepts `--count-threads` to classify complete
barcode groups in parallel. It defaults to one worker and shares the configured
counting-memory estimate across workers.

## Installation

Requires Rust 1.89 or newer and HDF5 development libraries (plus `pkg-config` on
Unix-like build hosts). See the [installation guide](https://thokas99.github.io/scindere/docs/getting-started/installation/).

~~~sh
cargo install --locked \
  --git \
  https://github.com/Thokas99/scindere \
  --branch main
scindere --version
~~~

## Quick start

Inspect a BAM's conventions, then count with the matching command. `runbd`
covers BD Rhapsody WTA, `run10x` CellRanger output, and `run` any other
position-sorted BAM whose cell and UMI tags you pass explicitly:

~~~sh
scindere inspect sample.bam
~~~

~~~sh
# BD Rhapsody WTA: integer `CB` labels, RSEC-adjusted `MA` UMIs, `CN` cells
scindere runbd sample/ --gtf genes.gtf
scindere runbd sample.bam --gtf genes.gtf --threads 16 --memory 32G --output sample.h5ad

# Keep every cell and the platform's own cell identifier
scindere runbd sample/ --gtf genes.gtf --min-molecules 0 --no-sample-prefix

# 10x Genomics CellRanger sample folder
scindere run10x sample/ --gtf genes.gtf

# Generic BAM with explicit tags
scindere run sample.bam --gtf genes.gtf --cell-tag CB --umi-tag MA
~~~

Every command writes `sample.h5ad` (or `.loom` with `--output-format loom`) and
retains a resumable `sample.counts` checkpoint. The H5AD layers read directly
through AnnData:

```python
import scanpy as sc

adata = sc.read_h5ad("sample.h5ad")
adata.layers["spliced"]
adata.layers["unspliced"]
adata.layers["ambiguous"]
```

Find [Quick Start](https://thokas99.github.io/scindere/docs/getting-started/quick-start/), [supported workflows](https://thokas99.github.io/scindere/docs/getting-started/supported-workflows/) and [output and recovery](https://thokas99.github.io/scindere/docs/user-guide/output/).

## Benchmarks

A synthetic 200,000-read case measured 0.112 s median count time versus 0.121 s
for the map-based baseline, with no measurable RSS change. This fixture does not
establish production performance or whole-job memory use; see the
[benchmark methods and results](https://thokas99.github.io/scindere/docs/reference/benchmarks/).

## Citation, credits and license

Scindere carries forward Rust implementation and engineering work from
[velocyto-rs](https://github.com/zqfang/velocyto-rs) and `velocyto-rs-lite`.
The molecule-classification method follows velocyto and La Manno et al.,
[“RNA velocity of single cells”](https://doi.org/10.1038/s41586-018-0414-6);
Scindere does not introduce a new classifier. See [Citation & Credits](https://thokas99.github.io/scindere/docs/about/citation/)
and [CITATION.cff](CITATION.cff). Scindere is BSD 2-Clause licensed; preserve
upstream notices when redistributing.
