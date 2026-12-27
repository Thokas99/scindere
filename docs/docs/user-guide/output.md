---
title: Output and checkpoints
---

## Files a run writes

| Path | Content |
|---|---|
| `<out>/<sample>.h5ad` | AnnData output, for Scanpy and scVelo |
| `<out>/<sample>.diagnostics.json` | [Accounting report](diagnostics.md) |
| `<out>/<sample>.counts/` | Checkpoint |
| `<bam-dir>/cellsorted_<name>.bam` | [Temporary sorted copy](#the-sorted-copy), with `.sort.json` and `.sort.lock` files, deleted when the run succeeds |

The default `<out>` is `velocyto/` beside the BAM. `run -c` writes no sorted copy.

## The sorted copy

`cellsorted_<name>.bam` is not a full copy of your BAM and cannot replace it. It keeps every record, with its flags, reference, position and CIGAR, and only what the run counts from:

- the cell, UMI and `NH` tags
- the sample and putative-cell tags, when used
- the `GX` tag with `-u Gene`, and the sequence with `-u Nbp`

Read names, qualities and other tags are left out. A record with a `CG` tag is kept whole.

The copy is temporary:

- A successful run deletes it with its `.sort.json`, `.sort.lock` and sort files. `runbd` also deletes the barcode list it extracted from the MEX archive. The checkpoint, H5AD and diagnostics stay.
- A failed or killed run leaves it for `--resume-from`. A run without `--resume-from` deletes it and sorts again, also when it writes elsewhere, so resume first if you want that checkpoint.
- Only one run at a time can use a BAM's sorted copy. A second one stops.
- A `cellsorted_` file that Scindere did not write is left alone, and the run stops.
- [`write-output`](../getting-started/quick-start.md#resume-or-export) does not delete a leftover copy. Remove the `cellsorted_` files yourself, or let the next run replace them.

## H5AD

Cells are rows and genes are columns. Matrices are sparse CSR.

| Field | Content |
|---|---|
| `X` | Sum of all layers, `float32` |
| `layers` | `spliced`, `unspliced`, `ambiguous` as `uint32`; `spanning` with `SmartSeq2` |
| `obs` index | Cell ID |
| `obs["SampleID"]` | Sample name, only with `--sample-tag` |
| `obs["unspliced_fraction"]`, `obs["ambiguous_fraction"]` | Share of the cell's spliced + unspliced + ambiguous counts, `float32`; 0 when that sum is 0. `spanning` is not counted |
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
- the sorted BAM left by the unfinished run, unchanged. A finished run has deleted it: use `write-output`

Counting saves the checkpoint at every 25% of the sorted BAM, and when it stops with an error. A killed run loses about 25% of counting and recounts it on resume.

You may change the worker count, batch size and memory limit. Resume validates every committed shard before it continues. A lock stops two processes from counting into one checkpoint.

**Export** does not need the inputs. [`write-output`](../getting-started/quick-start.md#resume-or-export) reads completed checkpoints in format 1 or 2, including those from earlier builds and from `velocyto-rs-lite`.

Input checks are not content hashes, and shard checks are structural, not cryptographic. A change to serialization needs a versioned migration and a compatibility note.
