# Configuration and resource controls

The generic `run` command exposes count and sort controls. Specialized commands use their existing defaults.

| Option | Default | Effect |
|---|---:|---|
| `--cell-batch-size N` | 100 | Maximum raw barcodes in a batch; memory can flush a batch earlier, and a barcode group stays intact |
| `--count-memory-mb N` | 512 | Ceiling for estimated read, molecule-evidence, dense-scratch, cell-key and checkpoint-conversion components |
| `--count-threads N` | 1 | Parallel workers for complete barcode groups in the generic `run` command |
| `--samtools-threads N` | 16 | Threads used by barcode sorting |
| `--samtools-memory N` | 2048 MiB | Sort memory setting per chunk |
| `--telemetry-jsonl PATH` | off | Append structured phase and progress events |

`--count-memory-mb` estimates counting components; it is not a process-wide RSS cap or an output limit. The run also samples current memory capacity from Slurm requests, cgroup v2 limits, or host `MemAvailable`, reserves 15% of the selected ceiling, and applies the remaining capacity to sorting, counting and checkpoint export. If no source is usable, Scindere uses host availability or a conservative 512 MiB fallback. Counting resamples capacity between complete raw-barcode groups. Checkpoint export decodes one sparse batch at a time and sizes H5AD and Loom conversion tiles to the available output capacity.

Annotation loading and runtime overhead are not bounded by `--count-memory-mb`, so observed process RSS can exceed the count-component estimate. The estimate is a planning control, not a hard RSS limit. If one raw-barcode group exceeds the effective capacity, Scindere stops and keeps committed checkpoints; reducing `--cell-batch-size` helps only when several groups share a batch. Increase `--count-memory-mb` when that ceiling is the limit, or request more Slurm/container memory when shared capacity is the limit. See the [architecture overview](architecture/overview.md) for accounting boundaries and the [repository roadmap](https://github.com/Thokas99/scindere/blob/main/ROADMAP.md) for remaining measurement gates.

`--count-threads` defaults to one. Higher values classify independent complete raw-barcode groups concurrently. Workers share read-only annotation intervals and divide the batch's remaining estimated memory budget; if several groups exceed that budget together, Scindere retries them as complete groups. Worker count changes scheduling only, so an unfinished checkpoint can be resumed with a different value.

A barcode group is never split between batches. If one group exceeds the count budget, the command reports an error and retains previously committed checkpoints. Lowering the batch size helps when batches contain multiple groups; increase the count budget when a single group is too large.

## Telemetry

The JSONL file records run phases, batch progress, sort progress and resource samples. `resource_budget` events identify the source, reserve and effective capacity for sorting, counting and output. Linux process RSS and high-water RSS are included when available. Telemetry is observational and does not alter molecule classification or output counts.
