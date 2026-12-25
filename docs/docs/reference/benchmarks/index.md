---
title: Benchmarks
---


## Compact molecule evidence: 200,000 synthetic reads

Measured on 2026-11-25 with Linux 7.0.0-44-generic, an AMD Ryzen AI 7 450 and
Rust 1.99.0. Each measurement used a fresh process. The 539,461-byte BAM
contains 200,000 identical reads for one cell and one UMI, mapped to one gene
and transcript with two exons. Both versions returned one count.

| Path | Count time, median of 5 | Process wall time, median of 5 | Peak RSS, median of 5 |
|---|---:|---:|---:|
| Map-based baseline (`84ca23c`) | 0.121 s | 0.15 s | 97,612 KiB |
| Compact evidence (`e8d3e4f`) | 0.112 s | 0.14 s | 97,684 KiB |

The count timer covers `count_stream`; `/usr/bin/time` covers BAM setup and
counting. The 9 ms difference is specific to this small fixture. The 72 KiB RSS
difference is within run-to-run noise and shows no measurable memory change.
No allocation counts were collected. This synthetic result does not establish
production performance or whole-job memory use; the roadmap remains Partial.

### Reproduce

Generate the fixture once, then count it five times in separate processes:

```sh
cargo build --locked --release --all-features --example compact_evidence_bench
target/release/examples/compact_evidence_bench generate /tmp/high-umi.bam /tmp/genes.gtf 200000
/usr/bin/time -f 'wall_s=%e peak_rss_kib=%M' target/release/examples/compact_evidence_bench count /tmp/high-umi.bam /tmp/genes.gtf 200000
```

The program checks that each run counts one molecule. For the baseline, copy
the example into a checkout of `84ca23c` and build it there.

## Earlier synthetic storage records

These preserved JSON records, from synthetic matrices with one nonzero per layer
per cell, measure storage paths and child-process resource use; they do not model
BAM parsing, representative sequencing data, or whole-job memory:

- [Dense storage, 3,000 × 10,000](../../../benchmarks/results/dense-3000x10000.json)
- [Checkpoint storage, 3,000 × 10,000](../../../benchmarks/results/checkpoint-3000x10000.json)
- [Checkpoint storage, 187,000 × 30,000](../../../benchmarks/results/checkpoint-187000x30000.json)

The stored reports include process wall time, peak RSS and sampled disk-use
details. Sampling and cache limitations are recorded in each JSON file. These
workloads differ from the 200,000-read counting case above and should not be
compared directly.

## Diagnostics and provenance overhead: 200,000 synthetic reads

Measured on 2026-11-30 on the same Linux 7.0.0-44-generic host and AMD Ryzen AI
7 450 used for the compact-evidence benchmark. Both binaries used the locked
release profile and the same 539,461-byte, one-cell/one-UMI BAM and two-exon
GTF. The baseline binary was built from the pre-change `HEAD`; the modified
binary included diagnostics. Each direct counter measurement used a fresh
process, as in the reproduction command above.

| Measurement | Pre-diagnostics median | Diagnostics median | Difference |
|---|---:|---:|---:|
| Direct `count_stream` time, 5 runs | 0.118 s | 0.117 s | -0.8% |
| Direct process wall time, 5 runs | 0.15 s | 0.15 s | below timer resolution |
| Direct peak RSS, 5 runs | 97,840 KiB | 97,740 KiB | -100 KiB |
| Full CLI counting phase, 3 runs | 0.1068 s | 0.1108 s | +3.7% |
| Full CLI process wall time, 3 runs | 0.15 s | 0.15 s | below timer resolution |
| Full CLI peak RSS, 3 runs | 106,468 KiB | 107,260 KiB | +792 KiB |
| Ten output-only H5AD/Loom exports | 0.05 s | 0.07 s | +0.02 s total |

The direct counter path includes fixed counters and observed classifier outcomes,
but no durable checkpoint writes. The full CLI counting phase includes shard,
manifest and diagnostics-ledger commits; its elapsed time is derived from the
existing telemetry `records_per_second` at the final checkpoint commit. The
3.7% change is below the 5% initial counting target, but the separate sidecar
fsync cost was not isolated from the rest of checkpoint work. The ten-export
measurement averaged about 5 ms per baseline export and 7 ms per diagnostics
export; this one-cell workload is too small for a precise output-overhead
estimate.

For this single-batch, single-sample fixture, the diagnostics JSON was 5,539
bytes and the checkpoint diagnostics ledger was 2,252 bytes. The peak-memory
change was below 1 MiB. This workload exercises one very high-multiplicity UMI,
not many-cell/many-sample aggregation, and is not representative production
data. Performance and memory gates on representative BAMs remain open.

## Memory-aware barcode counting: 100,000 synthetic reads

Measured on 2026-11-30 with Linux 7.0.0-44-generic, an AMD Ryzen AI 7 450 and
Rust 1.99.0. The release fixture contained 100,000 reads, 1,000 barcode groups,
100 unique UMIs per group, and one annotated gene. Each output run generated
H5AD and Loom, used a 1,000-barcode batch and a 512 MiB count estimate, and
reused the same completed BAM sort. Five fresh processes were measured per
configuration. Every run reconciled to 100,000 matrix counts.

| Configuration | Count phase median | Process wall median | Peak RSS median | Diagnostics JSON |
|---|---:|---:|---:|---:|
| Pre-parallel diagnostics binary (`ed95a5e`) | 0.160 s | 0.202 s | 103,472 KiB | 5,584 bytes |
| Parallel implementation, 1 worker | 0.163 s | 0.202 s | 103,748 KiB | 5,584 bytes |
| Parallel implementation, 4 workers | 0.098 s | 0.152 s | 103,888 KiB | 5,584 bytes |

The one-worker count phase was 1.8% slower than the pre-parallel binary. Four
workers reduced the count phase by 38.7% and process wall time by 24.8%, with a
416 KiB peak-RSS increase over baseline. The count-phase throughput changed
from about 625,000 to 1,020,000 reads per second. Results are specific to this
small, single-gene synthetic workload; they do not establish production
performance or whole-job memory use. Representative BAM and constrained-memory
validation remain open.

The raw five-run measurements are available in
[`parallel-counting-100000.json`](../../../benchmarks/results/parallel-counting-100000.json).

### Reproduce

Build the fixture generator and current binary, then generate one dataset:

```sh
cargo build --locked --release --all-features --bin scindere --example compact_evidence_bench
target/release/examples/compact_evidence_bench generate-cells /tmp/parallel.bam /tmp/genes.gtf 100000 1000
```

Run each measurement in a fresh output directory with
[`scripts/benchmark_quantification.py`](https://github.com/Thokas99/scindere/blob/main/scripts/benchmark_quantification.py).
Use `--count-threads 1` or `--count-threads 4` for the modified binary. For the
baseline, build Scindere at `ed95a5e` and omit `--count-threads`. Keep all other
options and fixture files the same; the JSON file records the exact common
settings and raw measurements. It was recorded with `--output-format both`;
Loom output has since been removed, so omit that flag. New timings are not
comparable with the recorded ones.
