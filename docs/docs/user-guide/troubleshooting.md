---
title: Troubleshooting
---

## The matrix is empty

The run succeeds but has no cells, no genes or only zeros. Open `<sample>.diagnostics.json`.

| Sign | Cause | Fix |
|---|---|---|
| `invalid_umi` or `invalid_cell_barcode` is high | Wrong tag name | Run `scindere inspect`, then pass `--cb-tag` and `--ub-tag`. BD data uses `MA`: use `runbd` |
| `annotation_index_missing` is high and there are no genes | Compressed GTF | `gunzip` it |
| Reads are usable but not mapped | GTF from another genome build | Use the GTF of the alignment reference |
| `output_cells_filtered_low_counts` is high | Cells have 80 molecules or fewer | Pass `--min-molecules 0` or a whitelist |
| `barcode_not_whitelisted` is high | Whitelist does not match the BAM | Use the barcodes of this run |

## Creating checkpoint: choose a new path

```text
Error: Creating checkpoint .../sample.counts; choose a new path or use --resume-from
```

A checkpoint from an earlier run exists. With `run`, add `--resume-from` or choose a new `--sampleid`.

`run10x` and `runbd` cannot resume, although the message suggests it. Remove the `.counts` folder and rerun. The sorted BAM is reused. To keep the counted batches, resume with `run` instead. For `run10x`:

```sh
scindere run sample/outs/possorted_genome_bam.bam genes.gtf \
  --bcfile sample/outs/filtered_feature_bc_matrix/barcodes.tsv.gz \
  --sampleid sample --outputfolder sample/velocyto \
  --resume-from sample/velocyto/sample.counts
```

## Output already exists

`run10x` and `runbd` do not overwrite output. Move the old file, or pass another path with `--output`.

## Unverified sorted BAM

A `cellsorted_` BAM without Scindere's sort record is in the way, for example one from velocyto or samtools. Move it aside and rerun.

`sorted BAM provenance differs` means the input BAM or the cell tag changed since the sort. Move the `cellsorted_` files aside.

## Resume refuses the checkpoint

`checkpoint inputs, genes or settings differ` means one of the [resume conditions](output.md#checkpoint-format-and-compatibility) does not hold. Restore the original inputs and settings, or start a new run.

## Putative-cell tag CN missing

`--putative-cell-tag CN` is set, by you or by `runbd`, and a read has no `CN` tag. For a BAM that is not from BD Rhapsody, use `run` without that flag.

## run-dropest does nothing

It logs `--bcfile/-b is required` and exits with status 0. Pass the barcode list with `--bcfile`.

## Unknown logic

A panic with `Unknown logic` means `--logic` has a wrong name. See the [accepted names](configuration.md#classification).

## A count batch exceeds its budget

Barcode groups stay together. If several groups do not fit together, lower `--cell-batch-size`. If one group alone does not fit, raise `--memory` or request a larger Slurm or container allocation. With `run`, committed batches are kept, so add `--resume-from`.

## HDF5 headers or library not found

Install the HDF5 development package and pkg-config on the build host. Execution hosts need the HDF5 runtime library. See [installation](../getting-started/installation.md).
