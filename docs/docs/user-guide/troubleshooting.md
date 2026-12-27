---
title: Troubleshooting
---

## The matrix is empty

The run succeeds but has no cells, no genes or only zeros. Open `<sample>.diagnostics.json`.

| Sign | Cause | Fix |
|---|---|---|
| `invalid_umi` or `invalid_cell_barcode` is high | Wrong tag name | Run `scindere inspect`, then pass `--cb-tag` and `--ub-tag`. BD data uses `MA`: use `runbd` |
| Reads are usable but not mapped | GTF from another genome build | Use the GTF of the alignment reference |
| `output_cells_filtered_low_counts` is high | Cells have 80 molecules or fewer | Pass `--min-molecules 0` or a whitelist |
| `barcode_not_whitelisted` is high | Whitelist does not match the BAM | Use the barcodes of this run |

## Creating checkpoint: choose a new path

```text
Error: Creating checkpoint .../sample.counts; choose a new path or use --resume-from
```

A checkpoint from an earlier run exists. Add `--resume-from` with that folder, or choose a new output name. For `run10x`:

```sh
scindere run10x sample/ genes.gtf \
  --resume-from sample/velocyto/sample.counts
```

## Reading GTF fails, or no exon records

The file is damaged or is not a GTF. Plain and gzip files both work; a zip archive does not. Check a `.gz` with `gzip -t`, or pass the annotation used for alignment.

## Output already exists

`run10x` and `runbd` do not overwrite output. Move the old file, or pass another path with `--output`.

## Unverified sorted BAM

A `cellsorted_` BAM that Scindere did not write, or that changed since, is in the way, for example one from velocyto or samtools. Move it aside and rerun.

`the sorted BAM of this checkpoint ... is missing or does not match the input` appears on `--resume-from` when the run had finished, another run has sorted the BAM since, or the input changed. Export a finished checkpoint with [`write-output`](../getting-started/quick-start.md#resume-or-export). Otherwise start again without `--resume-from` and with a new or deleted checkpoint folder.

`another Scindere run is using` means a run on the same BAM is still going. Wait for it.

## Resume refuses the checkpoint

`checkpoint inputs, genes or settings differ` means one of the [resume conditions](output.md#checkpoint-format-and-compatibility) does not hold. Restore the original inputs and settings, or start a new run.

## Putative-cell tag CN missing

`--putative-cell-tag CN` is set, by you or by `runbd`, and a read has no `CN` tag. For a BAM that is not from BD Rhapsody, use `run` without that flag.

## A count batch exceeds its budget

Scindere closes a batch early when it would exceed the budget. It stops with `does not fit on its own` when a single barcode is too large: drop or raise `--memory`, or free or allocate more memory. Committed batches are kept, so add `--resume-from`.
