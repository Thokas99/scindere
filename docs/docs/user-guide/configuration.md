---
title: Command reference
---

`scindere <command> --help` lists each command's arguments.

| Command | Arguments | Purpose |
|---|---|---|
| `run` | `BAM... GTF` | Count a generic BAM |
| `run10x` | `FOLDER GTF` | Count a Cell Ranger sample |
| `runbd` (`run-bd`) | `SAMPLE GTF` | Count BD Rhapsody WTA |
| `inspect` | `BAM [GTF]` | Describe the BAM, warn, suggest the command. Writes nothing |
| `write-output` | `CHECKPOINT_DIR` | Export a completed checkpoint |

`-v, --verbose` enables debug logs on every command. In the tables below, "counting commands" means the first three.

## Output

!!! note "`-o` has two meanings"

    On `run` and `write-output`, `-o` is `--outputfolder`. On `run10x` and `runbd`, `-o` is `--output`, a file.

| Option | Commands | Effect |
|---|---|---|
| `--outputfolder DIR` | `run`, `write-output` | Output folder. Default: `velocyto/` beside the BAM. For `write-output`: the checkpoint's parent |
| `--output FILE` | `run`, `run10x`, `runbd` | Path ending in `.h5ad`. Sets folder and sample name, over `--sampleid` |
| `-e, --sampleid NAME` | all counting commands except `run10x`; `write-output` | File stem and cell ID prefix |

Without `--sampleid` or `--output`, `run10x` uses the folder name and `runbd` uses the BAM name. `run` uses the BAM name plus a random suffix.

## Input and tags

| Option | Commands | Effect |
|---|---|---|
| `-b, --bcfile FILE` | `run`, `runbd` | Barcode whitelist, one per line, plain or `.gz` |
| `--cb-tag TAG` | `run`, `run10x`, `runbd` | Cell-barcode tag. `run` also accepts `--cell-tag` |
| `--ub-tag TAG` | `run`, `run10x`, `runbd` | UMI tag. `run` also accepts `--umi-tag` |
| `--sample-tag TAG` | `run`, `runbd` | Tag naming the sample in a multi-sample BAM |
| `-m, --mask GTF` | counting commands | Intervals to mask, such as repeats; plain or gzip |
| `--gtf GTF` | `runbd` | Annotation, instead of the positional argument |
| `--cb-is-integer` | `run` | Read the cell barcode as an integer label |
| `--putative-cell-tag TAG` | `run`, `runbd` | Count only reads with value `T`. `runbd` uses `CN`; pass `""` to disable |

`inspect --reads N` sets roughly how many reads it samples (default 200000). Small files are read whole.

## Classification

| Option | Commands | Effect |
|---|---|---|
| `-l, --logic NAME` | `run`, `run10x`, `runbd` | Classification rules, see below |
| `--experimental-gene-umi` | `runbd` | Experimental. Count molecules of different genes that share a cell and UMI, which are otherwise dropped. [Details](../getting-started/supported-workflows.md#molecules-that-share-a-umi) |
| `--five-prime` | `run`, `run10x` | Count as 10x 5' (SC5P-R2 or SC5P-PE) instead of detecting the strand |
| `--forward-strand` | `run`, `run10x` | Count reads as sense (3', SC5P-R1) instead of detecting the strand |
| `-U, --without-umi` | `run` | Count reads instead of molecules |
| `-u, --umi-extension MODE` | `run` | Extend the UMI with `no` (default), `chr`, `Gene` or `<N>bp` |
| `-M, --multimap` | `run`, `run10x` | Keep multi-mapping reads. Not recommended |
| `-c, --onefilepercell` | `run` | Treat each BAM as one cell |

`--logic` takes one of these exact names. Any other value is rejected.

| Name | Rules |
|---|---|
| `Default`, `Permissive10X` | Accept intronic evidence (default) |
| `Intermediate10X` | Drop singleton molecules in non-validated introns |
| `ValidatedIntrons10X` | Drop intron-only molecules without a validated intron |
| `Stricter10X` | As above, and drop singletons in validated introns |
| `ObservedSpanning10X` | Count intron-only molecules only if they span an exon-intron boundary |
| `Discordant10X` | Permissive, and can rescue a repeat-masked read on the opposite strand |
| `SmartSeq2` | Unstranded, no intron validation, adds a `spanning` layer |

## Cells and identifiers

| Option | Commands | Effect |
|---|---|---|
| `--min-molecules N` | `run`, `runbd` | Drop cells with N or fewer spliced plus unspliced molecules. Default 80; `0` keeps all |
| `--no-sample-prefix` | `run`, `run10x`, `runbd` | Cell ID is the barcode alone |

The molecule filter applies only without a whitelist. `run10x` always has one, so it rejects `--min-molecules`. The number of dropped cells is `output_cells_filtered_low_counts` in the diagnostics report.

Cell IDs are `sampleid:barcode`, or `sampleid_sample:barcode` with `--sample-tag`. The barcode is the whole value of the cell tag, so `ACGT-1` and `ACGT-2` are two cells.

In the `--bcfile` whitelist, `ACGT-1` matches only `ACGT-1`. A bare `ACGT` matches `ACGT` and `ACGT` with any numeric suffix; each stays a separate cell. A list with suffixes matches nothing in a BAM without them; strip the suffixes from the list for such a BAM. A list that matches no barcode in the BAM is an error. Per-well BAMs merged without renaming all carry `-1` and cannot be told apart, so count each on its own.

With `--no-sample-prefix`, export fails if two samples would share an ID.

## Resources and recovery

| Option | Commands | Effect |
|---|---|---|
| `--threads N` | `run`, `run10x`, `runbd` | Counting workers, default the available CPUs, at most 2. Also `--count-threads` |
| `--memory SIZE` | `run`, `run10x`, `runbd` | Counting estimate ceiling such as `32G` or `512M`; default none beyond the available memory. Also `--count-memory-mb MIB` |
| `--cell-batch-size N` | `run`, `run10x`, `runbd` | Raw barcodes per batch, default 100 |
| `--samtools-threads N` | counting commands | Sort workers, default 16, capped by available CPUs |
| `--samtools-memory MIB` | counting commands | Memory per sort chunk, default 2048 MiB |
| `--checkpoint-dir DIR` | `run`, `run10x`, `runbd` | New checkpoint path. Default: `<outputfolder>/<sampleid>.counts` |
| `--resume-from DIR` | `run`, `run10x`, `runbd` | Continue from a checkpoint |
| `--telemetry-jsonl FILE` | `run`, `run10x`, `runbd` | Append phase, progress and resource events |

The `--samtools-*` names are historical. Sorting is built in and does not call samtools.

### What the memory limit covers

By default counting may use the memory available to the job, less 15%. `--memory` lowers that ceiling. It caps an estimate of counting data: reads, molecule evidence, dense scratch arrays, cell keys and checkpoint conversion. It is **not** a limit on process memory. Annotation loading and runtime overhead come on top.

Scindere also reads the available memory from Slurm, cgroup v2 or the host, reserves 15% and fits sorting, counting and export into the rest. Inactive file cache does not count as used cgroup memory. With no usable source it assumes 512 MiB.

A barcode group is never split between batches. A batch that would exceed the limit is closed earlier, so the run stops only when one barcode does not fit on its own; the error names it and the committed batches are kept. The estimate is deliberately high: it can be about twice the memory the data takes.

Telemetry records `resource_budget` events with the source, reserve and capacity used. It does not change the counts.

## Coming from velocyto

`scindere run` and `run10x` keep velocyto's argument order and most short flags.

| velocyto | Scindere |
|---|---|
| `velocyto run`, `run10x` | `scindere run`, `run10x` |
| `run_smartseq2` | `scindere run -c -U -l SmartSeq2` |
| `run_dropest`, `tools dropest_bc_correct` | Not supported |
| `-@, --samtools-threads` | `--samtools-threads` only |
| `.loom` output | H5AD only |
| `-v`, `-vv`, `-vvv` | `-v` only |

- A `cellsorted_` BAM made by velocyto or samtools is not used. Move it aside.
- `run10x` does not add Cell Ranger's t-SNE coordinates or clusters to the output.
- `-s` and `-d` are not supported.
