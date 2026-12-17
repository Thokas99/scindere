---
title: Architecture overview
---


## Counting path

1. Read BAM alignments and the matching GTF; apply barcode and UMI settings.
2. Keep complete raw-barcode groups together; flush batches at the configured maximum or earlier when the shared capacity estimate shrinks.
3. With `--count-threads` greater than one, classify contiguous groups in worker-local partitions. Workers share read-only annotation intervals, keep independent interval cursors and molecule state, and divide the batch's remaining estimated memory budget.
4. Classify molecule evidence into the requested layers using dense worker-local scratch arrays.
5. Keep sparse checkpoint shards as durable storage, then decode one shard at a time and stream H5AD CSR rows or Loom matrix tiles.

Scientific diagnostics follow the same commit cursor: fixed-size counters are
aggregated for the run and bounded sample labels, then appended to a
checkpoint-local ledger before the manifest publishes the matching cursor and
sidecar offset. Output reports and provenance are rebuilt from that committed
state, independently of the source BAM. See the
[diagnostics specification](../../user-guide/diagnostics.md) for units and compatibility.

The internal counter stores each molecule's evidence in a flat vector. It materializes the public `Molitem` representation for one molecule at classification, leaving the public `Logic::count` interface unchanged. The public `count()` API still collects all returned batches; `count_stream()` emits one batch at a time. Parallel partitions are serialized in input order into one existing version-2 checkpoint shard, so worker count does not change commit cursors or checkpoint compatibility.

## Memory boundaries

- `--cell-batch-size` caps raw barcodes per batch. A barcode group is never split.
- `--count-memory-mb` caps a shared estimate for counting reads, retained molecule evidence, dense scratch, cell keys and checkpoint-conversion overlap. Parallel workers divide the available molecule-evidence allowance; it is not a process-wide RSS limit or an output cap.
- Dense arrays are bounded per-batch scratch during classification. Sparse checkpoint shards stay on disk; output decodes one shard at a time and chooses H5AD conversion chunks and Loom tiles from available capacity.
- Resource snapshots use Slurm memory requests, cgroup v2 limits or host `MemAvailable`, hold a 15% reserve, and adjust sorting, counting and output. Counting refreshes capacity between complete raw-barcode groups.
- Annotation loading and runtime overhead are outside the component estimate. The 512 MiB fallback applies only when no usable resource source is available.

A single raw-barcode group that exceeds the count estimate fails explicitly; previously committed checkpoints remain available. When several groups exceed the shared evidence allowance together, they are retried individually. See [configuration](../../user-guide/configuration.md), [output and checkpoint recovery](../../user-guide/output.md#checkpoint-format-and-compatibility) and [benchmarks](../benchmarks/index.md) for the current measurement scope.

## Current execution limits

The generic `run` command can schedule barcode groups across workers; other
command wrappers keep the default single worker. Resource snapshots coordinate
sorter, counter and checkpoint-export work, but do not impose a process-wide RSS
limit or bound annotation loading. Constrained cgroup and representative-BAM
measurements remain open validation gates.
