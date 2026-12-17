---
title: Output and checkpoint recovery
---


Scindere writes spliced, unspliced and ambiguous molecule counts to H5AD or Loom.
It also writes `<sample>.diagnostics.json` and embeds software, workflow and
diagnostic-status provenance in both output formats. See the
[scientific diagnostics specification](diagnostics.md) for accounting units,
reason identifiers and report semantics.

| Format | Matrix orientation | Storage |
|---|---|---|
| H5AD (default) | Cells by genes; sparse CSR | `X` is the layer sum as `float32`; layers are exact `uint32` counts |
| Loom | Genes by cells | `uint32` layers by default; `--dtype uint16` saturates values above 65,535 |

Count batches use dense scratch arrays. Completed batches are stored as sparse
checkpoint shards and streamed to output; this does not make the counting
computation fully sparse.

## Checkpoint format and compatibility

A checkpoint is a durable directory containing metadata, a manifest and
compressed sparse count-batch shards. The manifest records source progress and
batch totals. New v2 manifests may also carry an optional diagnostics identity,
committed sidecar byte offset and completeness flag. Bounded diagnostic deltas
are stored in a checkpoint-local JSONL ledger; an uncommitted sidecar tail is
truncated on resume. A writer lock prevents concurrent counting writers.
Resume validates metadata and every committed shard before continuing.

The current format is version 2. The reader migrates version 1 checkpoints to
version 2 during resume. The Scindere rebrand did not change serialization,
default paths or count settings, so matching `velocyto-rs-lite` checkpoints
remain readable.

Parallel barcode workers produce ordered partitions that are written together
as one existing v2 shard for each committed batch. Worker count is a scheduling
setting, not part of checkpoint identity, and can change when resuming a run.

Older v2 checkpoints without diagnostic metadata remain readable and resumable.
Their historical diagnostics are reported as unavailable. A resumed legacy
checkpoint records only newly counted work and reports partial diagnostics;
the unavailable history is never treated as zero.

Resume compares canonical input paths, file sizes, modification times and
counting settings. These checks are not cryptographic content hashes. Shard
checks are structural validation, not cryptographic checksums. Keep the original
inputs and settings when resuming. Incompatible serialization changes require a
versioned migration and a compatibility note.

## Resume or export

Resume an interrupted run with the same inputs and options:

```sh
scindere run sample.bam genes.gtf --bcfile barcodes.tsv --cb-tag CB --ub-tag UB \
  --sampleid sample --outputfolder results --resume-from results/sample.counts
```

Export a completed checkpoint without reopening the BAM or GTF:

```sh
scindere write-output results/sample.counts --outputfolder results --output-format h5ad
```
