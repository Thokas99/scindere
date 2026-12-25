---
title: Output and checkpoint recovery
---

## Files a run writes

| Path | Content |
|---|---|
| `<out>/<sample>.h5ad` | AnnData output, for Scanpy and scVelo |
| `<out>/<sample>.diagnostics.json` | [Accounting report](diagnostics.md) |
| `<out>/<sample>.counts/` | Checkpoint |
| `<bam-dir>/cellsorted_<name>.bam` | Barcode-sorted copy of the input, with `.sort.json` and `.sort.lock` files |

The default `<out>` is `velocyto/` beside the BAM. `run-smartseq2` writes no sorted copy.

## H5AD

Cells are rows and genes are columns. Matrices are sparse CSR.

| Field | Content |
|---|---|
| `X` | Sum of all layers, `float32` |
| `layers` | `spliced`, `unspliced`, `ambiguous` as `uint32`; `spanning` with `SmartSeq2` |
| `obs` index | Cell ID |
| `obs["SampleID"]` | Sample name, only with `--sample-tag` |
| `var` index | Gene ID (`Accession`) |
| `var` columns | `Gene`, `Chromosome`, `Strand`, `Start`, `End` |
| `uns["scindere"]` | [Provenance](diagnostics.md#output-provenance) |

See [open in Python](../getting-started/quick-start.md#4-open-in-python) and [cell IDs](configuration.md#cells-and-identifiers).

## Checkpoint format and compatibility

A checkpoint is a directory with metadata, a manifest, compressed sparse count shards and a diagnostics ledger. The current format is version 2.

**Resume** requires:

- the same Scindere version
- the same BAM, GTF, whitelist and mask, compared by path, size and modification time
- the same tags, logic, UMI, filtering, and identifier settings
- the sorted BAM from the first run, unchanged

You may change the worker count, batch size and memory limit. Resume validates every committed shard before it continues. A lock stops two processes from counting into one checkpoint.

**Export** does not need the inputs. [`write-output`](../getting-started/quick-start.md#resume-or-export) reads completed checkpoints in format 1 or 2, including those from earlier builds and from `velocyto-rs-lite`.

Input checks are not content hashes, and shard checks are structural, not cryptographic. A change to serialization needs a versioned migration and a compatibility note.
