---
title: Architecture overview
---


## Counting path

1. Sort each BAM by cell barcode into a temporary `cellsorted_` copy that holds only what counting reads, deleted when the run succeeds (not with `run -c`).
2. Load the GTF, then scan the input BAMs for reads that validate introns.
3. Read the sorted BAM in batches of whole raw barcodes. A batch ends at `--cell-batch-size`, or sooner when memory runs short.
4. Classify molecules into layers, holding evidence for one barcode at a time. With `--threads` above 1, workers take contiguous barcodes, share the annotation and split the remaining memory estimate.
5. Write counted batches to sparse checkpoint shards, and save them in the manifest at every 25% of the sorted BAM. A kill loses about 25% of counting.
6. Stream the shards, one at a time, into H5AD CSR rows.

[Diagnostics](../../user-guide/diagnostics.md) are appended to a ledger in the checkpoint before the manifest records the batch, so reports can be rebuilt without the BAM.

Worker results go into one shard in input order: the worker count does not affect resume. Memory limits are in the [command reference](../../user-guide/configuration.md#what-the-memory-limit-covers).
