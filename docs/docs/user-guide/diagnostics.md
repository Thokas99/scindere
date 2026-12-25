---
title: Diagnostics
---

Each completed run writes `<sample>.diagnostics.json` beside its H5AD file. `write-output` rebuilds it from the checkpoint, without the BAM, GTF or barcode file. It is not the JSONL telemetry stream.

## Read the report

| Key | What it tells you |
|---|---|
| `status` | `complete`, `partial` or `unavailable` |
| `rates` | Share of reads usable and mapped |
| `filtering.input_records_by_reason` | Why reads were rejected before counting |
| `rejections` | Why molecules were not assigned a layer |
| `samples` | The same counters for each sample |

## Accounting units

Records, alignments, molecules and matrix counts are separate units.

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

Built-in classifiers add each accepted molecule to exactly one layer, so:

```text
candidate_molecules = classified_molecules
classified_molecules = sum(accepted_by_layer) + rejected_molecules
eligible_molecules = sum(accepted_by_layer)
                     + rejected_molecules - cell_identity_missing
candidate_molecules = eligible_molecules + cell_identity_missing
```

Low-count cells are filtered after classification. To reconcile accepted molecules with checkpoint layers, add back `filtered_cell_layer_counts`. The filter applies only without a barcode whitelist: a cell stays if `spliced` plus `unspliced` exceeds `--min-molecules` (default 80).

Input and annotation accounting reconcile separately:

```text
input_records = filtered_records + usable_alignments
usable_alignments = mapped_alignments + alignment_rejections
```

Each rejected alignment has one reason. In `Discordant10X`, a repeat-masked read can be rescued on the opposite strand, and counts as mapped if it finds a feature there.

## Reason identifiers

Reasons are stable JSON keys. A BAM record counts under one input reason: the first that fails, in the order below.

| Identifier | Definition and applicability |
|---|---|
| `unmapped` | BAM unmapped flag is set; all modes. |
| `multimapping_disabled` | Multimapping is disabled and `NH` is not 1; all modes. Missing or unreadable `NH` keeps the existing default of 1. |
| `invalid_cell_barcode` | The configured barcode tag is missing or unreadable; skipped when one-file-per-cell supplies the barcode. |
| `invalid_umi` | UMI extraction fails because the configured tag is missing/unreadable or its configured extension cannot be extracted. |
| `not_putative_cell` | Putative-cell filtering is on and the tag value is not `T`, as in `runbd`. A read without the tag stops the run. |
| `missing_sample_tag` | Sample demultiplexing is configured but the sample tag is missing or unreadable. The sample cannot be attributed. |
| `barcode_not_whitelisted` | A valid barcode is not retained by an enabled barcode whitelist. |
| `missing_reference_id` | A mapped record has no reference identifier. |
| `reference_not_in_header` | The reference identifier does not resolve in the BAM header. |
| `missing_alignment_position` | A mapped record has no alignment start. |
| `empty_alignment_segments` | CIGAR parsing produces no aligned segments. |
| `alignment_span_exceeded` | The parsed read span exceeds the existing 3,000,000-base limit. |

Integer barcode and UMI tags are read as text, not rejected.

Alignment rejections count usable alignment records that do not produce an
annotation mapping:

| Identifier | Definition and applicability |
|---|---|
| `repeat_masked` | The applicable repeat-mask path discards the read; `Discordant10X` can continue through its opposite-strand path. |
| `annotation_index_missing` | No feature index exists for the chromosome/strand path used by the workflow. |
| `no_feature_overlap` | An applicable feature index exists but the read overlaps no feature. |

Classification rejections count candidate molecules.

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

`Default` is reported by that name and runs `Permissive10X`. `Permissive10X`, `Discordant10X` and `SmartSeq2` never report the intron reasons above.

## Sample totals and completeness

Counters go to the sample tag's label, or to the run's sample ID without a tag. Records rejected before a sample is known go to `unattributed`. The report holds no barcodes, sequences, input paths or molecules.

It tracks up to 256 sample labels of 256 bytes each. Beyond that, totals move to `unattributed`, `sample_attribution` turns false and `status` is `partial`.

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

## Output provenance

H5AD stores provenance under `uns/scindere`: `scindere_version`,
`diagnostics_schema_version`, `classification_mode`,
`classification_settings_json`, `diagnostics_status` and
`checkpoint_format_version`. Consumers of `diagnostics.json` should check
`schema_version` and ignore fields they do not know.
