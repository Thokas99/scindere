# Development roadmap

This page tracks implemented work, remaining work and the evidence required to close each item. “Partial” means useful parts are shipped while listed limits remain.

## 1. Global memory accounting and resource-aware execution — Partial

- **Implemented:** Shared Slurm, cgroup v2 and host-memory snapshots with a 15% reserve; scheduler-aware sort limits; counting estimates for reads, evidence, dense scratch, cell keys and checkpoint conversion; adaptive complete-barcode batches; budgeted sparse-shard decoding and tiled H5AD/Loom export; additive resource telemetry.
- **Remaining:** Bound annotation loading and runtime overhead; calibrate estimates against process RSS and scheduler usage using constrained cgroups, Slurm jobs and representative BAMs. The estimate is not a process-wide RSS limit.
- **Validation:** Synthetic regressions cover shrinking budgets, oversized groups, checkpoint retention and exact resumed/tiled output. The item remains Partial until constrained cgroup/Slurm and representative-BAM measurement gates pass.

## 2. Compact molecule evidence — Partial

- **Implemented:** All three counter paths store per-molecule evidence in flat vectors and intersect sorted transcript indices. Count regressions cover eight logic modes, high-multiplicity UMIs and interleaved-sample resume. Public mapping and `Logic::count` APIs and checkpoint format v2 remain unchanged.
- **Evidence:** A 200,000-read synthetic case showed no measurable RSS change; see the [benchmark results](https://thokas99.github.io/scindere/docs/reference/benchmarks/).
- **Remaining:** Measure on representative BAMs and under constrained cgroups; test large barcode groups and exact resumed output.

## 3. Memory-aware parallel barcode counting — Partial

- **Implemented:** The generic `run` command accepts `--count-threads` (default 1). Complete raw-barcode groups are partitioned deterministically; workers share immutable annotation intervals and use local cursors, diagnostics and dense scratch. The remaining estimated molecule-evidence budget is divided among workers. Results are committed in input order into one unchanged checkpoint-v2 shard per flush, and thread count is not part of checkpoint identity.
- **Evidence:** Synthetic regressions compare serial and two-worker diagnostics, checkpoint cursors, cell order and exact H5AD/Loom counts across all eight logic modes. A completed parallel checkpoint resumes with a different worker count without changing its diagnostics report.
- **Remaining:** Measure throughput and memory on a large multi-cell synthetic workload and representative BAMs; inject interruption during parallel counting/checkpoint publication and verify deterministic recovery. The count-component estimate does not capture all thread stacks or transient overlap vectors.
- **Validation:** The roadmap item remains Partial until large-workload memory/performance and interrupted-run recovery gates pass.

## 4. Complete preprocessing and counting recovery — Partial

- **Implemented:** Counting resume, writer locks, shard validation, v1-to-v2 checkpoint migration, and reuse of completed staged sorts.
- **Remaining:** Resume interrupted spill/merge stages and strengthen input identity beyond path, length and modification time.
- **Validation:** Interrupt each boundary, corrupt manifests and shards, change inputs, and compare resumed output with an uninterrupted run. Fail closed on stale or corrupt data.

## 5. Scientific diagnostics and reporting — Implemented; performance validation limited

- **Implemented:** Stable record-, alignment- and molecule-level reason identifiers; accepted ambiguous/workflow layer outcomes; bounded run/sample aggregation; v2-compatible committed diagnostics sidecar and partial legacy recovery; offline versioned JSON report; checkpoint, H5AD and Loom provenance; matrix and accounting reconciliation.
- **Evidence:** Synthetic BAM regressions exercise all eight accepted mode names, known intron exclusions, malformed tags, interrupted sidecar writes, legacy v2 checkpoints, repeated offline export and both output formats. A 200,000-read synthetic benchmark compares the existing compact-evidence baseline to diagnostics-enabled counting; results and scope are recorded in the [benchmark report](https://thokas99.github.io/scindere/docs/reference/benchmarks/).
- **Remaining:** Validate counting overhead and peak memory with representative production BAMs and benchmark output/report generation on realistic multi-sample checkpoints. Synthetic measurements do not close those production gates.
- **Specification:** [Scientific diagnostics](https://thokas99.github.io/scindere/docs/user-guide/diagnostics/).

See [CONTRIBUTING.md](CONTRIBUTING.md) for validation commands, [output and checkpoint recovery](https://thokas99.github.io/scindere/docs/user-guide/output/) for compatibility rules, and the [Rust API](https://thokas99.github.io/scindere/api/scindere/) for library documentation. Archived implementation plans and design notes are retained outside the public docs tree.

## 6. Native 10x and BD Rhapsody commands — Unresolved input failure

- **Implemented:** The `runbd` command applies the documented BD Rhapsody WTA conventions (integer `CB` cell-label indexes, RSEC-adjusted `MA` molecular identifiers, `CN` putative-cell filtering) and discovers the Bioproduct BAM and RSEC barcode whitelist from a pipeline folder, reusing the shared counting, checkpoint, diagnostics and export paths. The `inspect` command reports the conventions a BAM uses. Corrected molecular identifiers are used without a raw-UMI fallback; reads lacking them are reported as input filters. The inherited minimum-molecule cell filter is exposed as `--min-molecules`, with whitelist runs unaffected, and `--no-sample-prefix` keeps native cell identifiers, refusing an export whose identifiers would collide.
- **Unresolved:** `runbd` on a synthetic BAM converted from a hand-written SAM that is not coordinate sorted failed with an I/O error (`No such file or directory (os error 2)`). The cause is not identified: the same command and flags succeed on a properly ordered synthetic BAM, and the equivalent code path is covered by passing regressions. Not investigated further.
- **Validation:** Synthetic regressions cover 10x and BD barcode extraction, UMI handling, cell filtering, count conservation, identifier handling and AnnData interoperability. Real-data validation is not covered.
- **Remaining:** Reproduce the unresolved BAM failure on ordered input and determine its cause, then validate both commands on representative 10x and BD Rhapsody BAMs.
- **Specification:** [Supported workflows](https://thokas99.github.io/scindere/docs/getting-started/supported-workflows/).
