---
title: Output and checkpoints
---

## Files a run writes

| Path | Content |
|---|---|
| `<out>/<sample>.h5ad` | AnnData output, for Scanpy and scVelo |
| `<out>/<sample>.diagnostics.json` | [Accounting report](diagnostics.md) |
| `<out>/<sample>.counts/` | Checkpoint |
| `<bam-dir>/cellsorted_<name>.bam` | Barcode-sorted copy of the input, with `.sort.json` and `.sort.lock` files |

The default `<out>` is `velocyto/` beside the BAM. `run -c` writes no sorted copy.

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

## What `ambiguous` means

A molecule is `ambiguous` when the transcripts of one gene that are compatible with all its reads disagree: the reads are exonic in one and intronic in another. So the layer depends heavily on the annotation. Extra or partial isoforms, such as retained introns, raise it, and a few genes can hold much of it (in 10x human data with GENCODE, `MALAT1`). A filtered GTF, for example `basic` transcripts only, gives a lower `ambiguous` share and also moves molecules between the other layers. Compare runs only when they used the same GTF.

A spliced read (CIGAR `N`) is never evidence for a transcript that has one of its aligned blocks in an intron.

Among the transcripts a read overlaps, those that explain the most aligned bases are kept. velocyto ranks them by the number of exon and intron hits instead.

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
