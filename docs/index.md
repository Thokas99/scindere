---
title: Scindere
hide:
  - navigation
  - toc
---

<div class="home" markdown>
<div markdown>

<img src="assets/scindere-mark.svg" width="72" alt="Scindere logo, a bar cut in two">

# Scindere

Scindere counts spliced, unspliced and ambiguous molecules per cell and gene. It reads position-sorted single-cell or single-nucleus BAMs and a GTF of the same genome, and writes H5AD.

These counts are the input to RNA velocity; Scindere does not infer velocity. Molecule classification follows [velocyto](docs/about/citation.md).

```sh
cargo install --locked scindere
scindere run10x sample/ genes.gtf
```

It needs Rust 1.89 or newer. Read [installation](docs/getting-started/installation.md), then the [quick start](docs/getting-started/quick-start.md).

## Pick a command

| Your data | Command |
|---|---|
| Cell Ranger sample folder | [`run10x`](docs/getting-started/supported-workflows.md#10x-genomics-cell-ranger) |
| BD Rhapsody WTA | [`runbd`](docs/getting-started/supported-workflows.md#bd-rhapsody-wta) |
| Smart-seq2, one BAM per cell | [`run -c`](docs/getting-started/supported-workflows.md#smart-seq2) |
| Other BAM with cell and UMI tags | [`run`](docs/getting-started/supported-workflows.md#generic-bam) |
| Not sure | [`inspect`](docs/getting-started/quick-start.md#1-inspect-the-bam) |

## What you get

An H5AD file for Scanpy and scVelo, with `spliced`, `unspliced` and `ambiguous` layers, per-cell unspliced and ambiguous fractions, and a JSON report of what was filtered. See [output](docs/user-guide/output.md).

Counts are saved to a checkpoint at every 25% of counting. An interrupted run can resume, and a finished one can be exported again without the BAM.

</div>
<div markdown>

![How a run works: reads from the BAM, with genes from the GTF, are sorted by cell, counted in batches that are each saved so a stopped run can resume, and written to sample.h5ad with spliced, unspliced and ambiguous layers.](assets/run-workflow.svg)

![A gene with two models, A and B, and one cell's molecules: 4 in exons of both are counted as spliced, 3 in an intron of both as unspliced, and 2 that are exonic in A but intronic in B as ambiguous.](assets/quantification-workflow.svg)

</div>
</div>
