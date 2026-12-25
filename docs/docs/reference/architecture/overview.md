---
title: Architecture overview
---


## Counting path

1. Read BAM alignments and the matching GTF; apply barcode and UMI settings.
2. Keep complete raw-barcode groups together; flush batches at the configured maximum or earlier when the shared capacity estimate shrinks.
3. With `--threads` (`--count-threads`) greater than one, classify contiguous groups in worker-local partitions. Workers share read-only annotation intervals, keep independent interval cursors and molecule state, and divide the batch's remaining estimated memory budget.
4. Classify molecule evidence into the requested layers using dense worker-local scratch arrays.
5. Keep sparse checkpoint shards as durable storage, then decode one shard at a time and stream H5AD CSR rows.

Scientific diagnostics follow the same commit cursor: fixed-size counters are
aggregated for the run and bounded sample labels, then appended to a
checkpoint-local ledger before the manifest publishes the matching cursor and
sidecar offset. Output reports and provenance are rebuilt from that committed
state, independently of the source BAM. See the
[diagnostics specification](../../user-guide/diagnostics.md) for units and compatibility.

The internal counter stores each molecule's evidence in a flat vector. It materializes the public `Molitem` representation for one molecule at classification, leaving the public `Logic::count` interface unchanged. The public `count()` API still collects all returned batches; `count_stream()` emits one batch at a time. Parallel partitions are serialized in input order into one existing version-2 checkpoint shard, so worker count does not change commit cursors or checkpoint compatibility.

Memory limits are described in the [command reference](../../user-guide/configuration.md#what-the-memory-limit-covers).

## Current execution limits

`run`, `run10x` and `runbd` can schedule barcode groups across workers
(`--threads`); other commands use one worker. Constrained cgroup and
representative-BAM measurements remain open validation gates; see
[benchmarks](../benchmarks/index.md).
