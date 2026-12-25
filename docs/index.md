---
title: Scindere
---

<p align="center">
  <img src="assets/scindere-mark.svg" width="120" alt="Scindere branching transcript mark">
</p>

# Scindere

Scindere counts spliced, unspliced and ambiguous molecules per cell and gene. It reads position-sorted BAM alignments from single-cell or single-nucleus experiments and a GTF of the same genome.

These counts are the input to RNA velocity analysis. Scindere does not infer velocity. Its molecule classification follows [velocyto](docs/about/citation.md) and adds no new classifier.

[Install Scindere](docs/getting-started/installation.md), then follow the [quick start](docs/getting-started/quick-start.md).

## How a run works

![BAM, GTF and barcode inputs are grouped by barcode, classified, counted in bounded batches with sparse checkpoints, then written as H5AD count layers.](assets/quantification-workflow.svg)

Each finished batch is saved to a checkpoint. An interrupted run can resume, and a finished run can be exported again without the BAM.

## Pick a command

| Your data | Command |
|---|---|
| Cell Ranger sample folder | [`run10x`](docs/getting-started/supported-workflows.md#10x-genomics-cell-ranger) |
| BD Rhapsody WTA | [`runbd`](docs/getting-started/supported-workflows.md#bd-rhapsody-wta) |
| Smart-seq2, one BAM per cell | [`run -c`](docs/getting-started/supported-workflows.md#smart-seq2) |
| Other BAM with cell and UMI tags | [`run`](docs/getting-started/supported-workflows.md#generic-bam) |
| Not sure | [`inspect`](docs/getting-started/quick-start.md#1-inspect-the-bam) |

## What you get

One H5AD file, readable with Scanpy and scVelo, with `spliced`, `unspliced` and `ambiguous` layers, plus a JSON report of what was filtered. See [output and recovery](docs/user-guide/output.md).
