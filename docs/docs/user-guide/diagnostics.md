---
title: Scientific diagnostics and provenance
---


Each completed run writes `<sample>.diagnostics.json` beside its H5AD/Loom
outputs. The report is derived from the completed checkpoint and can be
regenerated with `write-output`; it does not need the original BAM, GTF or
barcode file. Scientific diagnostics are separate from the operational JSONL
telemetry stream.

## Accounting units

The report keeps record, alignment, molecule and matrix units separate.

| Counter | Unit and definition |
|---|---|
| `input_records` | BAM alignment records scanned after the committed resume cursor. |
| `filtered_records` | Input records rejected before constructing a usable `Read`; exactly one first-failure reason is recorded for each. |
| `usable_alignments` | Alignment records that pass input checks and become `Read` values. |
| `mapped_alignments` | Usable alignment records with at least one annotation feature mapping. One read is counted once even if it maps in both strand directions. |
| `candidate_molecules` | Unique sample, barcode and UMI keys with at least one feature-overlapping alignment. Further reads for a key add evidence to that candidate. |
| `eligible_molecules` | Candidates with a cell identity in the active batch and passed to the selected classifier. |
| `classified_molecules` | Candidates with one terminal classification outcome, including the rare missing-cell-identity rejection. |
| `accepted_by_layer` | Accepted molecules before low-count output-cell filtering. An ambiguous molecule is accepted when assigned to the `ambiguous` layer. |
| `matrix_count_totals` | Sum of integer count values in each committed checkpoint layer after output-cell filtering. This is a count-value sum, not a matrix dimension or nonzero count. |

`mapped_alignment_observations_collapsed` is the number of additional mapped
alignment records that joined an existing candidate key:
`mapped_alignments - candidate_molecules`. It describes UMI-level evidence
collapsing; it is not a count of PCR duplicates inferred from sequence data.

For every built-in workflow the classifier assigns an accepted molecule to
exactly one layer and increments that layer once. Thus:

```text
candidate_molecules = classified_molecules
classified_molecules = sum(accepted_by_layer) + rejected_molecules
eligible_molecules = sum(accepted_by_layer)
                     + rejected_molecules - cell_identity_missing
candidate_molecules = eligible_molecules + cell_identity_missing
```

The last identity keeps a missing output-cell identity from being described as
eligible. Low-count output filtering occurs after classification. The report
reconciles accepted molecules with checkpoint layers by adding back
`filtered_cell_layer_counts` for each layer. The existing output filter uses
the sum of `spliced` and `unspliced` values and a strict `>80` threshold; its
scientific behavior is unchanged.

Input and annotation accounting reconcile separately:

```text
input_records = filtered_records + usable_alignments
usable_alignments = mapped_alignments + alignment_rejections
```

The second identity uses the mutually exclusive terminal alignment reason
counts. In `Discordant10X`, a repeat-masked strand can be rescued by the
opposite strand; such a read is counted as mapped if that path finds a feature.

## Reason identifiers

Reason identifiers are stable lowercase JSON keys. Input reasons count BAM
records and use first-failure precedence in the order below; a record is never
counted under two input reasons.

| Identifier | Definition and applicability |
|---|---|
| `unmapped` | BAM unmapped flag is set; all modes. |
| `multimapping_disabled` | Multimapping is disabled and `NH` is not 1; all modes. Missing or unreadable `NH` keeps the existing default of 1. |
| `invalid_cell_barcode` | The configured barcode tag is missing or unreadable; skipped when one-file-per-cell supplies the barcode. |
| `invalid_umi` | UMI extraction fails because the configured tag is missing/unreadable or its configured extension cannot be extracted. |
| `missing_sample_tag` | Sample demultiplexing is configured but the sample tag is missing or unreadable. The sample cannot be attributed. |
| `barcode_not_whitelisted` | A valid barcode is not retained by an enabled barcode whitelist. |
| `missing_reference_id` | A mapped record has no reference identifier. |
| `reference_not_in_header` | The reference identifier does not resolve in the BAM header. |
| `missing_alignment_position` | A mapped record has no alignment start. |
| `empty_alignment_segments` | CIGAR parsing produces no aligned segments. |
| `alignment_span_exceeded` | The parsed read span exceeds the existing 3,000,000-base limit. |

The current reader stringifies supported auxiliary values as it already does
for counting. For example, an integer barcode or UMI tag is not newly rejected
by diagnostics; it follows the existing barcode/UMI handling and whitelist
behavior.

Alignment rejections count usable alignment records that do not produce an
annotation mapping:

| Identifier | Definition and applicability |
|---|---|
| `repeat_masked` | The applicable repeat-mask path discards the read; `Discordant10X` can continue through its opposite-strand path. |
| `annotation_index_missing` | No feature index exists for the chromosome/strand path used by the workflow. |
| `no_feature_overlap` | An applicable feature index exists but the read overlaps no feature. |

Classification rejections count candidate molecules. The first three apply to
all built-in classifiers; the rule-specific entries apply only to the modes
listed.

| Identifier | Definition | Mode |
|---|---|---|
| `no_compatible_transcript` | The molecule has no remaining compatible transcript evidence. | All built-in modes |
| `multiple_gene_assignments` | Remaining transcript evidence names more than one gene. | All built-in modes |
| `gene_not_indexed` | The evidence gene has no output matrix index. | All built-in modes |
| `nonvalidated_intron_singleton` | A singleton in a nonvalidated intron is discarded. | `Intermediate10X` |
| `nonvalidated_intron` | Intron-only evidence without a validated intron is discarded. | `ValidatedIntrons10X`, `Stricter10X` |
| `validated_intron_singleton` | A singleton in a validated intron is discarded. | `Stricter10X` |
| `intron_only_without_observed_spanning` | Intron-only evidence does not span an observed exon/intron boundary. | `ObservedSpanning10X` |
| `unsupported_evidence_combination` | The built-in workflow has no acceptance rule for the remaining evidence combination. | All built-in modes |
| `cell_identity_missing` | A candidate key is not present in its active batch's cell index. | All built-in modes; an internal consistency failure path |

`Default` is reported as the selected CLI mode; it continues to use the existing
`Permissive10X` implementation. `Permissive10X`, `Discordant10X` and
`SmartSeq2` accept intron evidence according to their existing rules and do not
use the intron-exclusion reasons above. `SmartSeq2` can also accept the
workflow-specific `spanning` layer. No diagnostic reason changes a classifier
decision.

## Sample totals and completeness

When a sample tag is configured, counters are attributed to its existing
sample label. In a single-sample run, counters are attributed to the run's
sample ID. Records rejected before a sample can be identified go to
`unattributed`. No barcodes, sequences, input paths or per-molecule records are
written to the report.

Aggregation retains fixed counters, not a molecule or read log. Sample labels
are bounded to 256 distinct labels and 256 UTF-8 bytes per label. Additional
sample totals are moved to `unattributed`; `sample_attribution` becomes false
and the report status is `partial`.

`status` has three values:

- `complete`: every committed batch and source completion has a diagnostic
  record, all built-in classification outcomes are observed, and sample
  attribution stayed within its bound.
- `partial`: the checkpoint contains only suffix diagnostics (for example, a
  resumed legacy checkpoint), a custom classifier did not expose a known
  outcome, or sample attribution reached its bound. Completeness flags identify
  which totals are complete. Suffix counts are not historical run totals.
- `unavailable`: no diagnostic history exists. Diagnostic totals and rates are
  JSON `null`, not fabricated zeros; checkpoint matrix totals remain available.

The report's rates use these denominators:

| Rate | Numerator / denominator | Zero or unavailable denominator |
|---|---|---|
| `usable_alignment_rate` | `usable_alignments / input_records` | JSON `null` |
| `annotation_mapping_rate` | `mapped_alignments / usable_alignments` | JSON `null` |
| `accepted_per_eligible_molecule` | Sum of accepted layers / `eligible_molecules` | JSON `null` |

## Checkpoint persistence

The checkpoint remains format version 2. New manifests may include optional
`diagnostics_id`, `diagnostics_offset` and `diagnostics_complete` fields. The
identity names a `diagnostics-<id>.jsonl` sidecar in the checkpoint directory;
each record also carries that identity and a diagnostics schema version.

For each count batch Scindere writes the immutable count shard, appends and
syncs its bounded diagnostic delta, then atomically replaces the manifest with
the new shard, source cursor and sidecar byte offset. Source-completion records
store filtered records that did not produce a count batch. On resume, bytes
after the manifest's committed sidecar offset are truncated before more records
are appended. Missing, malformed, oversized or cross-checkpoint ledger data
fails closed during report generation. Reprocessed input starts at the last
committed cursor, so committed diagnostic deltas are not added twice.

This sidecar keeps the manifest and checkpoint version stable without placing
an ever-growing sample table in the manifest. The optional fields default when
reading old v2 manifests. Old checkpoints remain readable and resumable; their
historical diagnostics are unavailable. If counting resumes from one, only new
progress is recorded and the resulting report is `partial`, never a fabricated
complete zero history. The same checkpoint-backed report is used by repeated
exports, so export does not reopen the original BAM.

## Output provenance

H5AD stores provenance under `uns/scindere`: `scindere_version`,
`diagnostics_schema_version`, `classification_mode`,
`classification_settings_json`, `diagnostics_status` and
`checkpoint_format_version`. Loom stores namespaced `scindere_*` datasets under
`attrs` beside `LOOM_SPEC_VERSION`. The software version comes from the Cargo
package version. The count layers, dimensions and values are unchanged. Loom
`uint16` layers retain their existing saturation behavior; the report's matrix
totals are exact checkpoint `uint32` totals.

Operational progress and resource events remain in the separate JSONL
telemetry file. For the field-level report schema, see the generated
`diagnostics.json` output for a run; consumers should use `schema_version` and
ignore fields they do not recognize.
