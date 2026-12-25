# Changelog

## Unreleased

- Licence: Scindere is now MIT. The parts derived from velocyto-rs and velocyto.py stay BSD 2-Clause, see `THIRD_PARTY_NOTICES.md`.

## Scindere 0.3.1 - faster at default settings

On 15 million real 10x reads at default settings, a full run fell from 213 s to 113 s with identical count layers and the same 2.1 GB peak memory (shared 4-core VM).

| Stage | 0.3.0 | 0.3.1 |
|---|---:|---:|
| Counting | 126 s | 44 s |
| BAM sort | 73 s | 58 s |
| GTF loading | 8.9 s | 4.7 s |

Faster:

- Counting holds molecule evidence for one barcode at a time and charges what it actually keeps to `--count-memory-mb`. At the default 512 MiB, checkpoint batches on the benchmark fell from 9,371 to 106.
- Counting allocates less per read.
- Loading the GTF groups transcripts by gene once.
- The sorted BAM is written at BGZF level 6 instead of 7, which makes the sort faster and the file about 0.7% larger.

Changed:

- A partial 0.3.0 checkpoint cannot be resumed with 0.3.1. Finish it with 0.3.0, or start again.
- Per-batch count log lines moved from debug to trace.
- The Python benchmark script is gone; the benchmark page uses `/usr/bin/time -v`.

## Scindere 0.3.0 - H5AD only, faster, fewer silent errors

Faster BAM sort and counting: on 15 million real 10x reads a full run fell from 251-282 s to 132-141 s and peak memory from 2.9 to 2.1 GB, with identical count layers (shared 4-core VM, `--count-memory-mb 4096`).

Removed:

- Loom output, `--output-format` and `-t`/`--dtype`; output is H5AD only.
- `run-dropest`, `dropest-bc-correct` and `run-smartseq2`. For Smart-seq2, use `run -c -U -l SmartSeq2`.
- `--metadatatable`/`-s` and `--dump`/`-d`, which did nothing.
- The library's velocity, neighbor and analysis modules.
- libhdf5 as a build and runtime requirement; only the tests use it.

Count changes (compare with earlier results before mixing them; a partial 0.2.0 checkpoint cannot be resumed):

- GTF and mask chromosome names are normalised like BAM names, so mitochondrial and scaffold genes on `chr`-style references now count; `var` shows `MT` and the scaffold accession. Names without `chr` are no longer split at `_`.
- Intron validation no longer depends on BAM order with `-c`.
- `=`/`X` CIGAR reads are counted like `M` instead of dropped.

Other fixes:

- A truncated BAM (no BGZF end-of-file block) or a damaged BGZF block stops the run.
- Barcode lists compressed with `bgzip` are read whole, not only their first block.
- A GTF or mask that cannot be read, and a GTF without exon records, stop the run instead of giving an empty matrix.
- `runbd` finds the MEX whitelist beside a bare BAM name and reads deflated archives; an archive it cannot use is an error.
- `run10x` and `runbd` gain the checkpoint, resume, batch and telemetry options of `run`.
- Several BAMs now need `-c`, and their file names must differ.
- `run10x` rejects `--min-molecules`; in `runbd`, `--output` wins over `--sampleid`.
- A misspelled `--logic` is a usage error; `write-output` accepts a bare checkpoint name.
- Reclaimable file cache no longer counts against the cgroup memory budget, and the "molitems trashed" warning counts only rejected molecules.

## Scindere 0.2.0 — native 10x and BD Rhapsody support

- Add the `runbd` command for BD Rhapsody WTA: integer `CB` cell-label indexes, RSEC-adjusted `MA` molecular identifiers, `CN` putative-cell filtering, and discovery of the Bioproduct BAM and RSEC barcode whitelist from a pipeline folder.
- Expose the inherited minimum-molecule cell filter through `--min-molecules` (default 80; `0` keeps every cell) on `run`, `run10x` and `runbd`, with whitelist runs unaffected.
- Add `--no-sample-prefix` so cell identifiers keep the native barcode; exports fail when two samples would then share an identifier.
- Record `min_molecules` and the identifier style in checkpoint settings, so a resumed run must match them.
- Report the inherited low-molecule cell filter in diagnostics as `output_cells_filtered_low_counts`.
- Treat BD Rhapsody `MA` and 10x `UB` as the molecular-identifier tags for their commands, with no fallback to the raw `MR`/`UR` sequences; a read lacking the corrected tag is reported as `invalid_umi`.
- Add the `inspect` command, reporting a BAM's technology, cell and UMI tags, integer cell labels, putative-cell and sample-tag usage.
- Add `--cell-tag`/`--umi-tag` aliases and `--threads`/`--memory`/`--output` to the generic `run` command, and `--threads`/`--memory`/`--output` to `run10x`.
- Treat a bare whitelist barcode (including BD Rhapsody's integer index) as carrying no GEM-group suffix.
- Add technology regressions covering 10x and BD barcode extraction, UMI handling, cell filtering, count conservation and AnnData interoperability.

The molecule-classification method follows velocyto and La Manno et al.; Scindere does not introduce a new classifier. The history before Scindere, including contributions inherited from velocyto-rs-lite, is documented in [Citation & Credits](https://thokas99.github.io/scindere/docs/about/citation/).

## Scindere 0.1.0 — initial development

- Establish Scindere as an independent project while preserving the inherited counting interface, checkpoint format and H5AD/Loom behavior.
- Carry forward bounded batch counting, sparse checkpointing, streamed export and execution telemetry.
