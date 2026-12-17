---
title: Scindere
---

![Scindere branching transcript mark](assets/scindere-mark.svg)

Resource-aware RNA splicing quantification for single-cell transcriptomics.

Count spliced, unspliced and ambiguous molecules from sequencing alignments and a matching GTF. Scindere supports RNA velocity analysis; it does not infer velocity. Molecule classification follows the velocyto methodology.

- [Install Scindere](docs/getting-started/installation.md)
- [Run a first sample](docs/getting-started/quick-start.md)

## From alignments to count matrices

![Workflow from tagged BAM alignments through sparse checkpoints to H5AD or Loom layers](assets/quantification-workflow.svg)

A run moves from tagged alignments to three molecule-count layers, with committed batches available for recovery.

1. **Prepare inputs.** BAM alignments, a genome-matched GTF and cell barcodes.
2. **Classify molecules.** Group by barcode and apply velocyto-derived splicing logic.
3. **Count and checkpoint.** Keep whole barcode groups in bounded batches; store committed counts sparsely.
4. **Write matrices.** Stream H5AD or Loom output with spliced, unspliced and ambiguous layers.

## Designed around practical count runs

### Bounded counting

Configure barcode batch size and a counting-component memory estimate. Dense arrays remain bounded scratch; the estimate is not a process-wide RSS cap.

### Recoverable progress

Durable sparse checkpoint shards support validated resume. Completed runs can be exported without reopening the source BAM or GTF.

### Research-ready outputs

Use H5AD or Loom with separate count layers, and run generic BAM, 10x, BD Rhapsody, DropEst or Smart-seq2 workflows.

| Sequencing workflows | Output formats | Research computing |
|---|---|---|
| Generic BAM, 10x, BD Rhapsody, DropEst, Smart-seq2 | H5AD by default, Loom, both | Slurm and Apptainer examples, structured run telemetry |

## Install and run

Scindere requires Rust 1.89 or newer and system HDF5 development libraries. The [installation guide](docs/getting-started/installation.md) lists platform packages.

~~~sh
cargo install --locked \
  --git \
  https://github.com/Thokas99/scindere \
  --branch main
~~~

For a generic BAM with cell barcodes in `CB` and UMIs in `UB`:

~~~sh
scindere run sample.bam genes.gtf \
  --bcfile barcodes.tsv \
  --cb-tag CB --ub-tag UB \
  --sampleid sample \
  --outputfolder results
~~~

The default output is `results/sample.h5ad`; the `results/sample.counts` checkpoint can be resumed or exported later. Read [Quick Start](docs/getting-started/quick-start.md) for the full command flow and [Supported Workflows](docs/getting-started/supported-workflows.md) for platform-specific inputs and HPC examples.

## Benchmark evidence

Median of five fresh-process runs on a synthetic 200,000-read fixture:

| Counting path | Count time | Peak RSS |
|---|---:|---:|
| Map-based baseline | 0.121 s | 97,612 KiB |
| Compact molecule evidence | 0.112 s | 97,684 KiB |

The 9 ms timing difference is specific to this small fixture; the RSS difference is within run-to-run noise. These measurements do not establish production performance or whole-job memory use. The [benchmark page](docs/reference/benchmarks/index.md) documents the setup and earlier storage measurements.

## Explore the documentation

Start with [installation](docs/getting-started/installation.md), [configuration](docs/user-guide/configuration.md), [output and recovery](docs/user-guide/output.md) or [troubleshooting](docs/user-guide/troubleshooting.md). The [architecture overview](docs/reference/architecture/overview.md), [benchmarks](docs/reference/benchmarks/index.md) and [Rust API](docs/reference/api.md) provide implementation and measurement details.

## Citation and credits

Scindere carries forward Rust implementation and engineering work from velocyto-rs and velocyto-rs-lite. The splicing classification method is inherited from velocyto; Scindere does not introduce a new classifier. Read [Citation & Credits](docs/about/citation.md) for scientific citations, software lineage and license notices.
