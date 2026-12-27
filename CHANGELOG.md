# Changelog

## Scindere 0.4.2 - gzip GTF, per-cell fractions

Released 2026-12-27. Counts, cell IDs and the checkpoint format are unchanged.

- Every GTF input, including `--mask`, may be gzip or bgzip compressed.
- H5AD `obs` gains `unspliced_fraction` and `ambiguous_fraction`: each cell's share of spliced + unspliced + ambiguous.
- Counting saves its checkpoint at most every 5 seconds (sooner when many counts are waiting) instead of after every batch, which removes most disk syncs. A killed run recounts at most that and the batch in progress.
- As with any new version, a 0.4.1 checkpoint cannot be resumed; `write-output` still exports completed ones.

## Scindere 0.4.1 - faster sort, no temporary files left

Released 2026-12-27. Counts, cell IDs and the checkpoint format are unchanged.

- Faster, smaller barcode sort: `cellsorted_` holds only what counting reads. On a full 10x PBMC 1k v3 BAM (4 vCPU), sort 280-288 to 136-139 s, run 551-555 to 380-389 s, peak disk 13.4 to 1.5 GiB.
- A successful run deletes its sorted BAM, sort files and, for `runbd`, the extracted barcode list. The checkpoint, H5AD and diagnostics stay.
- A run without `--resume-from` always sorts again. A run that stops during counting or export keeps the copy for `--resume-from`.
- A `cellsorted_` file that Scindere did not write is never touched. A second run on a BAM in use stops.
- Breaking: `cellsorted_` is not a full copy of the input, and is gone after the run.
- Breaking: a finished checkpoint can no longer be resumed (except with `run -c`); use `write-output`.
- Breaking: checkpoints from 0.4.0 cannot be resumed; finish them with 0.4.0.
- Library: `bam_sort::prepare_sorted_bam` sorts again instead of reusing its output.

## Scindere 0.4.0 - strand detection and corrected counts

Released 2026-12-26.

Counts differ from 0.3.1 and some cell IDs are renamed, so do not mix results of the two versions. Checkpoints from 0.3.1 or any earlier build cannot be resumed: finish them with the build that wrote them, or start again. `write-output` still exports completed ones.

What changes counts:

- All changes below together, against 0.3.1 on a full 10x PBMC 1k BAM (76.9M reads): `spliced` +7.4%, `unspliced` -10.9%, `ambiguous` +30.3%, 1,420 cells instead of 1,421. `MALAT1` accounts for most of the `ambiguous` change; without it, `ambiguous` moves +1.2%, `unspliced` -7.2% and `spliced` +7.4%. Most of the genes that move are ribosomal protein genes, whose mature reads were counted as `unspliced`.
- 10x 5' libraries are now counted on the right strand. `run` and `run10x` detect it from the BAM and GTF; before, most 5' molecules were lost or given to genes on the opposite strand. On 243 cells of a 10x 5' PBMC sample, 3.4% of Cell Ranger's molecules were matched when counting as sense and 74.1% when counting as antisense (exonic layers).
- Soft-clipped bases no longer shift a read's position, the last annotation feature of each chromosome strand is now matched, and repeat-mask intervals no longer carry over to the next chromosome strand. On a full 10x PBMC 1k BAM (76.9M reads) these changed spliced by +0.7%, unspliced by -1.1% and ambiguous by +4.5%; MALAT1 is 89% of the ambiguous change.
- A spliced read no longer supports a transcript that has one of its aligned blocks in an intron (velocyto keeps such transcripts). Some molecules move from `ambiguous` or uncounted to `spliced`, and some formerly `unspliced` ones are now rejected because their reads no longer agree on a transcript. In a prototype on a 15M-read 10x sample, this lowered `ambiguous` by 3.0% (43.5% on a chromosome 19 slice).
- Isoforms are now ranked by the aligned bases they explain, not by the number of exon and intron hits, so a transcript that splits a read into exon plus intron no longer beats one where the read is plainly exonic. This departs from velocyto. On 204 complete PBMC 1k cells, compared with a build without this change: `spliced` +4.9%, `unspliced` -9.0%, `ambiguous` +31% (mostly `MALAT1`), counted molecules +1.5%.
- Without a whitelist, which cells pass the molecule filter can change with the counts.

What changes cell IDs and whitelists:

- Cell barcodes keep their suffix (`-1`, `-2`). Before, two wells with the same barcode were merged into one cell.
  - `run10x`, and `run -b` with a list that has a single `-N` suffix present on every BAM barcode: cell IDs are unchanged.
  - `run` without a whitelist, or with a bare one, on a BAM with suffixes: `sample:ACGT` is now `sample:ACGT-1`. Joins by name need updating.
  - A whitelist with several suffixes gives `ACGT-1` and `ACGT-2` instead of `ACGTx`.
- A suffixed whitelist entry no longer counts reads with another suffix or none.
- A whitelist that matches no barcode in the BAM is now an error. An output left with no cells for another reason logs a warning.
- Other hyphenated barcodes (`AAAA-CC`) are no longer cut at the hyphen.

New:

- Strand detection, with `--five-prime` and the new `--forward-strand` to set it. When the reads do not say, they are counted as sense, with a warning. `runbd` always counts sense and only warns.
- `inspect` samples the whole BAM, takes an optional GTF, warns about problems and suggests the command to run. Its report has a new layout.
- `runbd --experimental-gene-umi` (experimental, off by default) counts molecules of different genes that share a cell and UMI separately; without it they are dropped. It has not been validated against BD's molecule tables. A prototype of the method added 15% more molecules on 200 cells of one BD WTA BAM (6% in shallow cells, 22% in deep ones).

Fixed:

- `runbd` (and `run --cb-is-integer`) accepts `CB` written as a decimal string, as in a real BD Bioproduct BAM. Before, every read was rejected and the run ended successfully with an empty matrix; such a run is now an error.
- Counting no longer stops on a 512 MiB default: without `--memory` it may use the memory available to the job, less 15%, and a batch that would exceed the budget is closed earlier. Only a barcode that does not fit on its own stops the run, and the error names it.
- With `--sample-tag`, the order of a barcode's sample columns no longer depends on the memory limit.

Faster:

- Counting uses the CPUs available to the job (CPU set, cgroup quota, Slurm), at most 2, instead of 1. The worker count does not change the output; `--threads 1` restores the old behaviour.
- Sorting a BAM large enough to need two merge passes uses less temporary disk, because chunks are removed once merged: 37% less on a forced two-pass sort.

For library users:

- `CountingOptions` has new fields (`five_prime`, `experimental_gene_umi`), `count_threads` is now optional and `count_memory_mb` defaults to 0 (no fixed ceiling).

Documentation and licence:

- Scindere is now MIT. The parts derived from velocyto-rs and velocyto.py stay BSD 2-Clause, see `THIRD_PARTY_NOTICES.md`.
- The documentation explains strand detection, cell identifiers, the memory limit and what `ambiguous` means.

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
