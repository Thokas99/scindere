//! Scientific accounting collected alongside committed count batches.

use anyhow::{ensure, Context, Result};
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs::File,
    io::{BufRead, BufReader, Read},
    path::{Path, PathBuf},
};

pub(crate) const INPUT_FILTERS: [&str; 12] = [
    "unmapped",
    "multimapping_disabled",
    "invalid_cell_barcode",
    "invalid_umi",
    "missing_sample_tag",
    "barcode_not_whitelisted",
    "not_putative_cell",
    "missing_reference_id",
    "reference_not_in_header",
    "missing_alignment_position",
    "empty_alignment_segments",
    "alignment_span_exceeded",
];
pub(crate) const ALIGNMENT_FILTERS: [&str; 3] = [
    "repeat_masked",
    "annotation_index_missing",
    "no_feature_overlap",
];
pub(crate) const COUNT_LAYERS: [&str; 4] = ["spliced", "unspliced", "ambiguous", "spanning"];
pub(crate) const CLASSIFICATION_REJECTIONS: [&str; 9] = [
    "no_compatible_transcript",
    "multiple_gene_assignments",
    "gene_not_indexed",
    "nonvalidated_intron_singleton",
    "nonvalidated_intron",
    "validated_intron_singleton",
    "intron_only_without_observed_spanning",
    "unsupported_evidence_combination",
    "cell_identity_missing",
];
const MAX_SAMPLES: usize = 256;
const MAX_SAMPLE_NAME_BYTES: usize = 256;
pub(crate) const MAX_LEDGER_LINE_BYTES: u64 = 1024 * 1024;

#[derive(Clone, Copy, Debug)]
pub(crate) enum InputFilter {
    Unmapped,
    MultimappingDisabled,
    InvalidCellBarcode,
    InvalidUmi,
    MissingSampleTag,
    BarcodeNotWhitelisted,
    /// BD Rhapsody `CN` tag: invalid cell label or noise cell
    NotPutativeCell,
    MissingReferenceId,
    ReferenceNotInHeader,
    MissingAlignmentPosition,
    EmptyAlignmentSegments,
    AlignmentSpanExceeded,
}
impl InputFilter {
    fn index(self) -> usize {
        self as usize
    }
}

#[derive(Clone, Copy, Debug)]
pub(crate) enum AlignmentFilter {
    RepeatMasked,
    AnnotationIndexMissing,
    NoFeatureOverlap,
}
impl AlignmentFilter {
    fn index(self) -> usize {
        self as usize
    }
}

#[derive(Clone, Copy, Debug)]
pub(crate) enum CountLayer {
    Spliced,
    Unspliced,
    Ambiguous,
    Spanning,
}
impl CountLayer {
    fn index(self) -> usize {
        self as usize
    }

    pub(crate) fn from_name(name: &str) -> Option<Self> {
        Some(match name {
            "spliced" => Self::Spliced,
            "unspliced" => Self::Unspliced,
            "ambiguous" => Self::Ambiguous,
            "spanning" => Self::Spanning,
            _ => return None,
        })
    }
}

#[derive(Clone, Copy, Debug)]
pub(crate) enum ClassificationRejection {
    NoCompatibleTranscript,
    MultipleGeneAssignments,
    GeneNotIndexed,
    NonvalidatedIntronSingleton,
    NonvalidatedIntron,
    ValidatedIntronSingleton,
    IntronOnlyWithoutObservedSpanning,
    UnsupportedEvidenceCombination,
    CellIdentityMissing,
}
impl ClassificationRejection {
    fn index(self) -> usize {
        self as usize
    }

    pub(crate) fn from_name(name: &str) -> Option<Self> {
        Some(match name {
            "no_compatible_transcript" => Self::NoCompatibleTranscript,
            "multiple_gene_assignments" => Self::MultipleGeneAssignments,
            "gene_not_indexed" => Self::GeneNotIndexed,
            "nonvalidated_intron_singleton" => Self::NonvalidatedIntronSingleton,
            "nonvalidated_intron" => Self::NonvalidatedIntron,
            "validated_intron_singleton" => Self::ValidatedIntronSingleton,
            "intron_only_without_observed_spanning" => Self::IntronOnlyWithoutObservedSpanning,
            "unsupported_evidence_combination" => Self::UnsupportedEvidenceCombination,
            "cell_identity_missing" => Self::CellIdentityMissing,
            _ => return None,
        })
    }
}

#[derive(Clone, Copy, Debug)]
pub(crate) enum ClassificationOutcome {
    Accepted(CountLayer),
    Rejected(ClassificationRejection),
    Unobserved,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize, PartialEq, Eq)]
pub(crate) struct Counts {
    input_records: u64,
    input_filtered: [u64; INPUT_FILTERS.len()],
    usable_alignments: u64,
    mapped_alignments: u64,
    alignment_filtered: [u64; ALIGNMENT_FILTERS.len()],
    candidate_molecules: u64,
    eligible_molecules: u64,
    classified_molecules: u64,
    accepted_by_layer: [u64; COUNT_LAYERS.len()],
    rejected_molecules: [u64; CLASSIFICATION_REJECTIONS.len()],
    output_cells_filtered: u64,
    filtered_cell_layer_counts: [u64; COUNT_LAYERS.len()],
}

impl Counts {
    fn add(&mut self, other: &Self) -> Result<()> {
        self.input_records = plus(self.input_records, other.input_records)?;
        self.usable_alignments = plus(self.usable_alignments, other.usable_alignments)?;
        self.mapped_alignments = plus(self.mapped_alignments, other.mapped_alignments)?;
        self.candidate_molecules = plus(self.candidate_molecules, other.candidate_molecules)?;
        self.eligible_molecules = plus(self.eligible_molecules, other.eligible_molecules)?;
        self.classified_molecules = plus(self.classified_molecules, other.classified_molecules)?;
        self.output_cells_filtered = plus(self.output_cells_filtered, other.output_cells_filtered)?;
        for (left, right) in self.input_filtered.iter_mut().zip(other.input_filtered) {
            *left = plus(*left, right)?;
        }
        for (left, right) in self
            .alignment_filtered
            .iter_mut()
            .zip(other.alignment_filtered)
        {
            *left = plus(*left, right)?;
        }
        for (left, right) in self
            .accepted_by_layer
            .iter_mut()
            .zip(other.accepted_by_layer)
        {
            *left = plus(*left, right)?;
        }
        for (left, right) in self
            .rejected_molecules
            .iter_mut()
            .zip(other.rejected_molecules)
        {
            *left = plus(*left, right)?;
        }
        for (left, right) in self
            .filtered_cell_layer_counts
            .iter_mut()
            .zip(other.filtered_cell_layer_counts)
        {
            *left = plus(*left, right)?;
        }
        Ok(())
    }

    fn rejected_records(&self) -> Result<u64> {
        self.input_filtered
            .iter()
            .try_fold(0, |sum, &count| plus(sum, count))
    }

    fn rejected_molecule_total(&self) -> Result<u64> {
        self.rejected_molecules
            .iter()
            .try_fold(0, |sum, &count| plus(sum, count))
    }
}

/// A bounded delta committed with one checkpoint batch or source completion.
#[derive(Clone, Debug, Default, Serialize, Deserialize, PartialEq, Eq)]
pub(crate) struct DiagnosticsDelta {
    run: Counts,
    samples: BTreeMap<String, Counts>,
    unattributed: Counts,
    sample_tracking_truncated: bool,
    unobserved_classification: bool,
}

pub(crate) const CHECKPOINT_DIAGNOSTICS_SCHEMA_VERSION: u32 = 1;

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(tag = "record_type", rename_all = "snake_case")]
pub(crate) enum LedgerRecord {
    Batch {
        schema_version: u32,
        checkpoint_id: String,
        batch_index: usize,
        source_index: usize,
        offset: u64,
        diagnostics: DiagnosticsDelta,
    },
    SourceFinished {
        schema_version: u32,
        checkpoint_id: String,
        source_index: usize,
        diagnostics: DiagnosticsDelta,
    },
}

impl DiagnosticsDelta {
    fn update(
        &mut self,
        sample: Option<&str>,
        update: impl Fn(&mut Counts) -> Result<()>,
    ) -> Result<()> {
        update(&mut self.run)?;
        let sample_counts = match sample {
            Some(label) if self.samples.contains_key(label) => {
                self.samples.get_mut(label).expect("sample key was checked")
            }
            Some(label)
                if !label.is_empty()
                    && label.len() <= MAX_SAMPLE_NAME_BYTES
                    && self.samples.len() < MAX_SAMPLES =>
            {
                self.samples.entry(label.to_owned()).or_default()
            }
            Some(label) if !label.is_empty() => {
                self.sample_tracking_truncated = true;
                &mut self.unattributed
            }
            _ => &mut self.unattributed,
        };
        update(sample_counts)
    }

    pub(crate) fn input_filtered(
        &mut self,
        sample: Option<&str>,
        reason: InputFilter,
    ) -> Result<()> {
        self.update(sample, |counts| {
            counts.input_records = plus(counts.input_records, 1)?;
            let slot = &mut counts.input_filtered[reason.index()];
            *slot = plus(*slot, 1)?;
            Ok(())
        })
    }

    pub(crate) fn usable_alignment(&mut self, sample: Option<&str>) -> Result<()> {
        self.update(sample, |counts| {
            counts.input_records = plus(counts.input_records, 1)?;
            counts.usable_alignments = plus(counts.usable_alignments, 1)?;
            Ok(())
        })
    }

    pub(crate) fn alignment_filtered(
        &mut self,
        sample: Option<&str>,
        reason: AlignmentFilter,
    ) -> Result<()> {
        self.update(sample, |counts| {
            let slot = &mut counts.alignment_filtered[reason.index()];
            *slot = plus(*slot, 1)?;
            Ok(())
        })
    }

    pub(crate) fn mapped_alignment(&mut self, sample: Option<&str>) -> Result<()> {
        self.update(sample, |counts| {
            counts.mapped_alignments = plus(counts.mapped_alignments, 1)?;
            Ok(())
        })
    }

    pub(crate) fn candidate_molecule(&mut self, sample: Option<&str>) -> Result<()> {
        self.update(sample, |counts| {
            counts.candidate_molecules = plus(counts.candidate_molecules, 1)?;
            Ok(())
        })
    }

    pub(crate) fn classification(
        &mut self,
        sample: Option<&str>,
        outcome: ClassificationOutcome,
    ) -> Result<()> {
        if matches!(outcome, ClassificationOutcome::Unobserved) {
            self.unobserved_classification = true;
        }
        self.update(sample, |counts| match outcome {
            ClassificationOutcome::Accepted(layer) => {
                counts.eligible_molecules = plus(counts.eligible_molecules, 1)?;
                counts.classified_molecules = plus(counts.classified_molecules, 1)?;
                let slot = &mut counts.accepted_by_layer[layer.index()];
                *slot = plus(*slot, 1)?;
                Ok(())
            }
            ClassificationOutcome::Rejected(reason) => {
                if !matches!(reason, ClassificationRejection::CellIdentityMissing) {
                    counts.eligible_molecules = plus(counts.eligible_molecules, 1)?;
                }
                counts.classified_molecules = plus(counts.classified_molecules, 1)?;
                let slot = &mut counts.rejected_molecules[reason.index()];
                *slot = plus(*slot, 1)?;
                Ok(())
            }
            ClassificationOutcome::Unobserved => {
                counts.eligible_molecules = plus(counts.eligible_molecules, 1)?;
                counts.classified_molecules = plus(counts.classified_molecules, 1)?;
                let slot = &mut counts.rejected_molecules
                    [ClassificationRejection::UnsupportedEvidenceCombination.index()];
                *slot = plus(*slot, 1)?;
                Ok(())
            }
        })
    }

    pub(crate) fn cell_filtered(
        &mut self,
        sample: Option<&str>,
        layer_counts: [u64; COUNT_LAYERS.len()],
    ) -> Result<()> {
        self.update(sample, |counts| {
            counts.output_cells_filtered = plus(counts.output_cells_filtered, 1)?;
            for (left, right) in counts
                .filtered_cell_layer_counts
                .iter_mut()
                .zip(layer_counts)
            {
                *left = plus(*left, right)?;
            }
            Ok(())
        })
    }

    pub(crate) fn merge(&mut self, other: &Self) -> Result<()> {
        self.run.add(&other.run)?;
        self.unattributed.add(&other.unattributed)?;
        self.sample_tracking_truncated |= other.sample_tracking_truncated;
        self.unobserved_classification |= other.unobserved_classification;
        for (label, counts) in &other.samples {
            if let Some(existing) = self.samples.get_mut(label) {
                existing.add(counts)?;
            } else if label.len() > MAX_SAMPLE_NAME_BYTES || self.samples.len() >= MAX_SAMPLES {
                self.sample_tracking_truncated = true;
                self.unattributed.add(counts)?;
            } else {
                self.samples.insert(label.clone(), counts.clone());
            }
        }
        Ok(())
    }

    pub(crate) fn has_observations(&self) -> bool {
        self.run.input_records > 0
            || self.run.candidate_molecules > 0
            || self.run.output_cells_filtered > 0
    }
}

fn plus(left: u64, right: u64) -> Result<u64> {
    left.checked_add(right)
        .ok_or_else(|| anyhow::anyhow!("scientific diagnostics counter overflow"))
}

pub(crate) fn new_checkpoint_id() -> String {
    format!("{:032x}", rand::random::<u128>())
}

pub(crate) fn checkpoint_ledger_path(root: &Path, id: &str) -> Result<PathBuf> {
    ensure!(
        id.len() == 32 && id.bytes().all(|byte| byte.is_ascii_hexdigit()),
        "invalid checkpoint diagnostics identity"
    );
    Ok(root.join(format!("diagnostics-{id}.jsonl")))
}

pub(crate) struct DiagnosticsReport {
    pub(crate) value: serde_json::Value,
}

pub(crate) fn build_report(
    checkpoint: &crate::count_checkpoint::Checkpoint,
) -> Result<DiagnosticsReport> {
    let (mut totals, batch_indices, finished_sources) = read_ledger(checkpoint)?;
    let available = !batch_indices.is_empty() || !finished_sources.is_empty();
    let complete = checkpoint.manifest.diagnostics_complete
        && batch_indices.len() == checkpoint.manifest.batches.len()
        && finished_sources.len() == checkpoint.manifest.sources.len();
    if checkpoint.manifest.diagnostics_complete {
        ensure!(
            complete,
            "checkpoint claims complete diagnostics but committed records are missing"
        );
    }

    let matrix_totals = matrix_totals(checkpoint)?;
    reconcile_attribution(&totals)?;
    if complete {
        reconcile(
            &totals.run,
            &matrix_totals,
            !totals.unobserved_classification,
        )?;
    }

    let status = if !available {
        "unavailable"
    } else if complete && !totals.sample_tracking_truncated && !totals.unobserved_classification {
        "complete"
    } else {
        "partial"
    };
    let mode = classification_settings(&checkpoint.manifest.metadata.settings)
        .get("mode")
        .and_then(serde_json::Value::as_str)
        .map(str::to_owned);

    let value = report_value(
        &totals,
        &matrix_totals,
        ReportContext {
            mode: mode.as_deref(),
            status,
            complete,
            available,
            settings: classification_settings(&checkpoint.manifest.metadata.settings),
            checkpoint_version: checkpoint.manifest.version,
        },
    )?;
    Ok(DiagnosticsReport { value })
}

fn read_ledger(
    checkpoint: &crate::count_checkpoint::Checkpoint,
) -> Result<(DiagnosticsDelta, BTreeSet<usize>, BTreeSet<usize>)> {
    let mut totals = DiagnosticsDelta::default();
    let mut batches = BTreeSet::new();
    let mut sources = BTreeSet::new();
    let (Some(id), Some(offset)) = (
        checkpoint.manifest.diagnostics_id.as_deref(),
        checkpoint.manifest.diagnostics_offset,
    ) else {
        return Ok((totals, batches, sources));
    };
    let path = checkpoint_ledger_path(&checkpoint.root, id)?;
    let file = File::open(&path)
        .with_context(|| format!("Opening checkpoint diagnostics ledger {}", path.display()))?;
    ensure!(
        file.metadata()?.len() >= offset,
        "checkpoint diagnostics ledger is shorter than its committed offset"
    );
    let mut reader = BufReader::new(file);
    let mut remaining = offset;
    let mut last_batch = None;
    let mut last_source_offsets = BTreeMap::<usize, u64>::new();
    while remaining > 0 {
        let mut line = Vec::new();
        let bytes = reader
            .by_ref()
            .take(MAX_LEDGER_LINE_BYTES + 1)
            .read_until(b'\n', &mut line)?;
        ensure!(
            bytes > 0 && bytes as u64 <= MAX_LEDGER_LINE_BYTES && line.last() == Some(&b'\n'),
            "invalid or oversized checkpoint diagnostics record"
        );
        ensure!(
            bytes as u64 <= remaining,
            "checkpoint diagnostics offset ends inside a record"
        );
        remaining -= bytes as u64;
        line.pop();
        let record: LedgerRecord = serde_json::from_slice(&line)?;
        match record {
            LedgerRecord::Batch {
                schema_version,
                checkpoint_id,
                batch_index,
                source_index,
                offset,
                diagnostics,
            } => {
                ensure!(
                    schema_version == CHECKPOINT_DIAGNOSTICS_SCHEMA_VERSION
                        && checkpoint_id == id
                        && batch_index < checkpoint.manifest.batches.len()
                        && source_index < checkpoint.manifest.sources.len()
                        && !sources.contains(&source_index)
                        && offset <= checkpoint.manifest.sources[source_index].offset,
                    "checkpoint diagnostics record does not match committed counting state"
                );
                ensure!(
                    batches.insert(batch_index)
                        && last_batch.is_none_or(|previous| batch_index > previous),
                    "duplicate or out-of-order checkpoint diagnostics batch"
                );
                if let Some(previous) = last_source_offsets.insert(source_index, offset) {
                    ensure!(
                        offset >= previous,
                        "checkpoint diagnostics cursor moved backwards"
                    );
                }
                totals.merge(&diagnostics)?;
            }
            LedgerRecord::SourceFinished {
                schema_version,
                checkpoint_id,
                source_index,
                diagnostics,
            } => {
                ensure!(
                    schema_version == CHECKPOINT_DIAGNOSTICS_SCHEMA_VERSION
                        && checkpoint_id == id
                        && source_index < checkpoint.manifest.sources.len()
                        && checkpoint.manifest.sources[source_index].complete,
                    "checkpoint diagnostics source record does not match completed counting state"
                );
                ensure!(
                    sources.insert(source_index),
                    "duplicate source diagnostics record"
                );
                totals.merge(&diagnostics)?;
            }
        }
    }
    Ok((totals, batches, sources))
}

fn matrix_totals(
    checkpoint: &crate::count_checkpoint::Checkpoint,
) -> Result<BTreeMap<String, u64>> {
    let mut totals = BTreeMap::new();
    for (index, layer) in checkpoint.manifest.metadata.layers.iter().enumerate() {
        let mut total = 0u64;
        for batch in &checkpoint.manifest.batches {
            total = plus(total, batch.totals[index])?;
        }
        totals.insert(layer.clone(), total);
    }
    Ok(totals)
}

fn reconcile_attribution(diagnostics: &DiagnosticsDelta) -> Result<()> {
    let mut attributed = diagnostics.unattributed.clone();
    for counts in diagnostics.samples.values() {
        attributed.add(counts)?;
    }
    ensure!(
        attributed == diagnostics.run,
        "sample-level diagnostic totals do not reconcile with run totals"
    );
    Ok(())
}

fn reconcile(
    counts: &Counts,
    matrix_totals: &BTreeMap<String, u64>,
    classification_complete: bool,
) -> Result<()> {
    let filtered_records = counts.rejected_records()?;
    let mapped = counts
        .alignment_filtered
        .iter()
        .try_fold(counts.mapped_alignments, |sum, &count| plus(sum, count))?;
    ensure!(
        counts.input_records == plus(filtered_records, counts.usable_alignments)?,
        "diagnostic input-record accounting does not reconcile"
    );
    ensure!(
        mapped == counts.usable_alignments,
        "diagnostic alignment accounting does not reconcile"
    );
    if classification_complete {
        ensure!(
            counts.candidate_molecules == counts.classified_molecules,
            "diagnostic candidate molecules do not match terminal outcomes"
        );
        ensure!(
            counts.classified_molecules
                == plus(
                    counts
                        .accepted_by_layer
                        .iter()
                        .try_fold(0, |sum, &count| plus(sum, count))?,
                    counts.rejected_molecule_total()?,
                )?,
            "diagnostic classification outcomes do not reconcile"
        );
        let rejected_identity =
            counts.rejected_molecules[ClassificationRejection::CellIdentityMissing.index()];
        let rejected_eligible = counts
            .rejected_molecule_total()?
            .checked_sub(rejected_identity)
            .context("cell-identity rejection exceeds all molecule rejections")?;
        ensure!(
            counts.eligible_molecules
                == plus(
                    counts
                        .accepted_by_layer
                        .iter()
                        .try_fold(0, |sum, &count| plus(sum, count))?,
                    rejected_eligible,
                )?,
            "eligible molecule outcomes do not reconcile"
        );
        ensure!(
            counts.candidate_molecules == plus(counts.eligible_molecules, rejected_identity)?,
            "candidate and eligible molecule totals do not reconcile"
        );
        for (index, layer) in COUNT_LAYERS.iter().enumerate() {
            let matrix = matrix_totals.get(*layer).copied().unwrap_or(0);
            ensure!(
                counts.accepted_by_layer[index]
                    == plus(matrix, counts.filtered_cell_layer_counts[index])?,
                "diagnostic classification does not match checkpoint matrix layer {layer}"
            );
        }
    }
    Ok(())
}

fn classification_settings(settings: &str) -> BTreeMap<String, serde_json::Value> {
    let Ok(values) = serde_json::from_str::<Vec<serde_json::Value>>(settings) else {
        return BTreeMap::new();
    };
    let names = [
        "mode",
        "multimap",
        "umi_extension",
        "onefilepercell",
        "cell_barcode_tag",
        "umi_tag",
        "sample_tag",
    ];
    // After the provenance list, so that older checkpoints simply lack it.
    let five_prime = values.get(13).cloned();
    // Only present when on.
    let gene_umi = values.get(15).map(|_| serde_json::Value::Bool(true));
    values
        .into_iter()
        .skip(1)
        .take(names.len())
        .zip(names)
        .chain(five_prime.map(|value| (value, "five_prime")))
        .chain(gene_umi.map(|value| (value, "experimental_gene_umi")))
        .map(|(value, name)| (name.to_owned(), value))
        .collect()
}

struct ReportContext<'a> {
    mode: Option<&'a str>,
    status: &'a str,
    complete: bool,
    available: bool,
    settings: BTreeMap<String, serde_json::Value>,
    checkpoint_version: u32,
}

fn report_value(
    diagnostics: &DiagnosticsDelta,
    matrix_totals: &BTreeMap<String, u64>,
    context: ReportContext<'_>,
) -> Result<serde_json::Value> {
    let ReportContext {
        mode,
        status,
        complete,
        available,
        settings,
        checkpoint_version,
    } = context;
    let counts = if available {
        Some(counts_value(&diagnostics.run)?)
    } else {
        None
    };
    let samples = if available {
        Some(
            diagnostics
                .samples
                .iter()
                .map(|(name, counts)| Ok((name.clone(), counts_value(counts)?)))
                .collect::<Result<BTreeMap<_, _>>>()?,
        )
    } else {
        None
    };
    let unattributed = if available {
        Some(counts_value(&diagnostics.unattributed)?)
    } else {
        None
    };
    let rates = if available {
        let accepted = diagnostics
            .run
            .accepted_by_layer
            .iter()
            .try_fold(0, |sum, &count| plus(sum, count))?;
        serde_json::json!({
            "usable_alignment_rate": rate(diagnostics.run.usable_alignments, diagnostics.run.input_records),
            "annotation_mapping_rate": rate(diagnostics.run.mapped_alignments, diagnostics.run.usable_alignments),
            "accepted_per_eligible_molecule": rate(accepted, diagnostics.run.eligible_molecules),
        })
    } else {
        serde_json::Value::Null
    };
    let mut matrix_total = 0u64;
    for &value in matrix_totals.values() {
        matrix_total = plus(matrix_total, value)?;
    }
    let classification_complete = complete && !diagnostics.unobserved_classification;
    let layer_reconciliation = if classification_complete {
        Some(true)
    } else {
        None
    };
    let limitations = if available {
        let mut values = Vec::new();
        if !complete {
            values.push("some committed counting progress has no diagnostic records");
        }
        if diagnostics.sample_tracking_truncated {
            values.push(
                "sample attribution reached its configured cardinality or label-length bound",
            );
        }
        if diagnostics.unobserved_classification {
            values.push("a custom Logic implementation did not provide classification outcomes");
        }
        values
    } else {
        vec!["checkpoint predates scientific diagnostics or was written through the legacy API"]
    };
    Ok(serde_json::json!({
        "schema_version": 1,
        "scindere_version": env!("CARGO_PKG_VERSION"),
        "checkpoint_format_version": checkpoint_version,
        "classification_mode": mode,
        "classification_settings": settings,
        "status": status,
        "completeness": {
            "input_records": complete,
            "classification": classification_complete,
            "sample_attribution": !diagnostics.sample_tracking_truncated,
        },
        "totals": {
            "input_records": counts.as_ref().map(|c| c["input_records"].clone()),
            "filtered_records": counts.as_ref().map(|c| c["filtered_records"].clone()),
            "usable_alignments": counts.as_ref().map(|c| c["usable_alignments"].clone()),
            "annotation_mapped_alignments": counts.as_ref().map(|c| c["annotation_mapped_alignments"].clone()),
            "candidate_molecules": counts.as_ref().map(|c| c["candidate_molecules"].clone()),
            "eligible_molecules": counts.as_ref().map(|c| c["eligible_molecules"].clone()),
            "classified_molecules": counts.as_ref().map(|c| c["classified_molecules"].clone()),
            "rejected_molecules": counts.as_ref().map(|c| c["rejected_molecules"].clone()),
            "accepted_by_layer": counts.as_ref().map(|c| c["accepted_by_layer"].clone()),
            "matrix_count_totals": matrix_totals,
            "matrix_count_total": matrix_total,
        },
        "filtering": counts.as_ref().map(|c| serde_json::json!({
            "input_records_by_reason": c["input_filtered_by_reason"],
            "alignment_rejections_by_reason": c["alignment_filtered_by_reason"],
            "output_cells_filtered_low_counts": c["output_cells_filtered_low_counts"],
            "filtered_cell_layer_counts": c["filtered_cell_layer_counts"],
        })),
        "rejections": counts.as_ref().map(|c| c["rejected_by_reason"].clone()),
        "samples": samples,
        "unattributed": unattributed,
        "rates": rates,
        "reconciliation": {
            "input_records": if complete { Some(true) } else { None },
            "alignment_outcomes": if complete { Some(true) } else { None },
            "sample_totals": if available { Some(true) } else { None },
            "molecule_outcomes": if classification_complete { Some(true) } else { None },
            "matrix_layers": layer_reconciliation,
        },
        "limitations": limitations,
    }))
}

fn counts_value(counts: &Counts) -> Result<serde_json::Value> {
    let filtered_records = counts.rejected_records()?;
    let rejected_molecules = counts.rejected_molecule_total()?;
    let collapsed_mapped_alignments = counts
        .mapped_alignments
        .checked_sub(counts.candidate_molecules)
        .context("candidate molecules exceed mapped alignments")?;
    let input_filtered = INPUT_FILTERS
        .iter()
        .enumerate()
        .map(|(i, reason)| ((*reason).to_owned(), counts.input_filtered[i]))
        .collect::<BTreeMap<_, _>>();
    let alignment_filtered = ALIGNMENT_FILTERS
        .iter()
        .enumerate()
        .map(|(i, reason)| ((*reason).to_owned(), counts.alignment_filtered[i]))
        .collect::<BTreeMap<_, _>>();
    let accepted_by_layer = COUNT_LAYERS
        .iter()
        .enumerate()
        .map(|(i, layer)| ((*layer).to_owned(), counts.accepted_by_layer[i]))
        .collect::<BTreeMap<_, _>>();
    let rejected_by_reason = CLASSIFICATION_REJECTIONS
        .iter()
        .enumerate()
        .map(|(i, reason)| ((*reason).to_owned(), counts.rejected_molecules[i]))
        .collect::<BTreeMap<_, _>>();
    let filtered_cell_layer_counts = COUNT_LAYERS
        .iter()
        .enumerate()
        .map(|(i, layer)| ((*layer).to_owned(), counts.filtered_cell_layer_counts[i]))
        .collect::<BTreeMap<_, _>>();
    Ok(serde_json::json!({
        "input_records": counts.input_records,
        "filtered_records": filtered_records,
        "input_filtered_by_reason": input_filtered,
        "usable_alignments": counts.usable_alignments,
        "mapped_alignments": counts.mapped_alignments,
        "mapped_alignment_observations_collapsed": collapsed_mapped_alignments,
        "alignment_filtered_by_reason": alignment_filtered,
        "candidate_molecules": counts.candidate_molecules,
        "eligible_molecules": counts.eligible_molecules,
        "classified_molecules": counts.classified_molecules,
        "rejected_molecules": rejected_molecules,
        "accepted_by_layer": accepted_by_layer,
        "rejected_by_reason": rejected_by_reason,
        "output_cells_filtered_low_counts": counts.output_cells_filtered,
        "filtered_cell_layer_counts": filtered_cell_layer_counts,
    }))
}

fn rate(numerator: u64, denominator: u64) -> Option<f64> {
    (denominator != 0).then_some(numerator as f64 / denominator as f64)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stable_reason_identifiers_are_serialized_for_every_taxonomy_entry() {
        let mut diagnostics = DiagnosticsDelta::default();
        let input_filters = [
            InputFilter::Unmapped,
            InputFilter::MultimappingDisabled,
            InputFilter::InvalidCellBarcode,
            InputFilter::InvalidUmi,
            InputFilter::MissingSampleTag,
            InputFilter::BarcodeNotWhitelisted,
            InputFilter::NotPutativeCell,
            InputFilter::MissingReferenceId,
            InputFilter::ReferenceNotInHeader,
            InputFilter::MissingAlignmentPosition,
            InputFilter::EmptyAlignmentSegments,
            InputFilter::AlignmentSpanExceeded,
        ];
        for filter in input_filters {
            diagnostics.input_filtered(None, filter).unwrap();
        }
        for filter in [
            AlignmentFilter::RepeatMasked,
            AlignmentFilter::AnnotationIndexMissing,
            AlignmentFilter::NoFeatureOverlap,
        ] {
            diagnostics.alignment_filtered(None, filter).unwrap();
        }
        for (layer, reason) in [
            (
                CountLayer::Spliced,
                ClassificationRejection::NoCompatibleTranscript,
            ),
            (
                CountLayer::Unspliced,
                ClassificationRejection::MultipleGeneAssignments,
            ),
            (
                CountLayer::Ambiguous,
                ClassificationRejection::GeneNotIndexed,
            ),
            (
                CountLayer::Spanning,
                ClassificationRejection::NonvalidatedIntronSingleton,
            ),
        ] {
            diagnostics.mapped_alignment(Some("S")).unwrap();
            diagnostics.candidate_molecule(Some("S")).unwrap();
            diagnostics
                .classification(Some("S"), ClassificationOutcome::Accepted(layer))
                .unwrap();
            diagnostics.mapped_alignment(Some("S")).unwrap();
            diagnostics.candidate_molecule(Some("S")).unwrap();
            diagnostics
                .classification(Some("S"), ClassificationOutcome::Rejected(reason))
                .unwrap();
        }
        for reason in [
            ClassificationRejection::NonvalidatedIntron,
            ClassificationRejection::ValidatedIntronSingleton,
            ClassificationRejection::IntronOnlyWithoutObservedSpanning,
            ClassificationRejection::UnsupportedEvidenceCombination,
            ClassificationRejection::CellIdentityMissing,
        ] {
            diagnostics.mapped_alignment(None).unwrap();
            diagnostics.candidate_molecule(None).unwrap();
            diagnostics
                .classification(None, ClassificationOutcome::Rejected(reason))
                .unwrap();
        }
        let value = counts_value(&diagnostics.run).unwrap();
        for reason in INPUT_FILTERS {
            assert_eq!(value["input_filtered_by_reason"][reason], 1);
        }
        for reason in ALIGNMENT_FILTERS {
            assert_eq!(value["alignment_filtered_by_reason"][reason], 1);
        }
        for reason in CLASSIFICATION_REJECTIONS {
            assert_eq!(value["rejected_by_reason"][reason], 1);
            assert!(ClassificationRejection::from_name(reason).is_some());
        }
        for layer in COUNT_LAYERS {
            assert!(CountLayer::from_name(layer).is_some());
        }
    }

    #[test]
    fn sample_aggregation_is_order_independent_and_bounded() {
        let mut left = DiagnosticsDelta::default();
        let mut right = DiagnosticsDelta::default();
        for sample in ["S2", "S1"] {
            left.input_filtered(Some(sample), InputFilter::Unmapped)
                .unwrap();
        }
        for sample in ["S1", "S2"] {
            right
                .input_filtered(Some(sample), InputFilter::Unmapped)
                .unwrap();
        }
        assert_eq!(
            serde_json::to_value(counts_value(&left.run).unwrap()).unwrap(),
            serde_json::to_value(counts_value(&right.run).unwrap()).unwrap()
        );
        assert_eq!(
            left.samples.keys().collect::<Vec<_>>(),
            right.samples.keys().collect::<Vec<_>>()
        );

        let mut bounded = DiagnosticsDelta::default();
        for index in 0..=MAX_SAMPLES {
            bounded
                .input_filtered(Some(&format!("sample-{index}")), InputFilter::Unmapped)
                .unwrap();
        }
        assert_eq!(bounded.samples.len(), MAX_SAMPLES);
        assert!(bounded.sample_tracking_truncated);
        assert_eq!(bounded.unattributed.input_records, 1);
        assert_eq!(bounded.run.input_records, (MAX_SAMPLES + 1) as u64);
    }
}
