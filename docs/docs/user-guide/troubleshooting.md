---
title: Troubleshooting
---


## HDF5 headers or library not found

Install the HDF5 development package and pkg-config on the build host. The executable links to the system HDF5 library, so the matching runtime library must also be present on execution hosts. See [installation](../getting-started/installation.md).

## A count batch exceeds its budget

The command keeps complete barcode groups together and may flush before `--cell-batch-size` when available memory drops. Reduce `--cell-batch-size` if several groups fit individually but not together. If one raw-barcode group alone exceeds the effective count capacity, Scindere stops and retains committed checkpoints; raise `--count-memory-mb` if it is the limiting ceiling or request a larger Slurm/container allocation if shared capacity is the limit. Scindere does not split that group.

## Resume rejects a checkpoint

Resume requires matching input identities and counting settings. Check that the BAM, GTF, whitelist, tags, logic and other counting options are the same as the original run. Current input identity uses path, size and modification time rather than a content hash.

## Output is missing

Check the command's `--output-format` selection and output folder. `run10x` writes under the Cell Ranger sample folder's `velocyto` directory by default. `write-output` requires a completed checkpoint.
