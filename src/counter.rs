//! Translated from velocyto/counter.py
//! Core BAM counting pipeline. pysam → noodles (pure Rust, behind "bam" feature).

use anyhow::Context;
use log::{debug, trace, warn};
#[cfg(feature = "bam")]
use ndarray::ShapeBuilder;
use rand::Rng;
use regex::Regex;
#[cfg(feature = "bam")]
use std::collections::hash_map::Entry;
use std::collections::{BTreeMap, HashMap, HashSet};
use std::io::{BufRead, BufReader};
#[cfg(feature = "bam")]
use std::time::Instant;

use crate::constants::{LONGEST_INTRON_ALLOWED, PATCH_INDELS, PLACEHOLDER_UMI_LEN};
use crate::diagnostics::{
    AlignmentFilter, ClassificationOutcome, ClassificationRejection, CountLayer, DiagnosticsDelta,
    InputFilter,
};
use crate::feature::Feature;
use crate::gene_info::GeneInfo;
use crate::indexes::FeatureIndex;
use crate::logic::Logic;
use crate::read::Read;
use crate::transcript_model::TranscriptModel;

#[cfg(feature = "bam")]
use crate::compact_evidence::{CompactMolitem, CompactSegmentMatch};
#[cfg(feature = "bam")]
use noodles_bam as bam;
#[cfg(feature = "bam")]
use noodles_bam::Record;
#[cfg(feature = "bam")]
use noodles_sam::alignment::record::cigar::op::Kind;
#[cfg(feature = "bam")]
use noodles_sam::alignment::record::Flags;
use rayon::prelude::*;

pub struct ExInCounter {
    pub sampleid: String,
    pub outputfolder: String,
    pub filter_mode: bool,
    pub valid_bcset: HashSet<String>,
    /// chromstrand → trid → TranscriptModel
    pub annotations_by_chrm_strand: HashMap<String, BTreeMap<String, TranscriptModel>>,
    /// chromstrand → list of repeat-mask Feature intervals
    pub mask_ivls_by_chromstrand: HashMap<String, Vec<Feature>>,
    pub geneid2ix: HashMap<String, usize>,
    pub genes: HashMap<String, GeneInfo>,
    pub umi_extension: UmiExtension,
    pub onefilepercell: bool,
    pub kind_of_report: char,
    pub every_n_report: usize,
    pub report_state: usize,
    pub logic: Box<dyn Logic>,
    pub cellbarcode_str: String,
    pub umibarcode_str: String,
    /// BAM tag carrying the sample identity (e.g. BD Rhapsody `ST`). When
    /// `Some`, reads are demultiplexed so the cell identity becomes
    /// `(sample, barcode)`; when `None`, behaviour is single-sample (unchanged).
    pub sample_tag: Option<String>,
    /// True when the cell-barcode tag holds an integer cell-label index
    /// (BD Rhapsody `CB`) rather than a nucleotide sequence.
    pub cb_is_integer: bool,
    /// 10x 5' library: reads are antisense to their transcript, except the first mate of a pair.
    pub five_prime: bool,
    /// Experimental (`runbd`): molecules of different genes that share a cell and
    /// UMI are counted separately instead of being intersected into nothing.
    pub experimental_gene_umi: bool,
    /// BAM tag whose `T`/`x` value marks a putative cell (BD Rhapsody `CN`).
    /// `None` when no such filter applies, which keeps all observed barcodes.
    pub putative_cell_tag: Option<String>,
    /// Spliced+unspliced molecules a cell must have to reach the output.
    /// `0` keeps every cell, which also disables barcode-collision checks
    /// between cells that differ only by their sample prefix.
    pub min_molecules: u32,
    /// When true, cell identifiers are `sampleid:sample:bc`-style; when false,
    /// the barcode alone identifies the cell.
    pub sample_prefix: bool,
    /// Flat global TranscriptModel list, built by build_feature_indexes
    pub tms_flat: Vec<TranscriptModel>,
    /// chromstrand → FeatureIndex, built once by build_feature_indexes / mark_up_introns
    pub feature_indexes: HashMap<String, FeatureIndex>,
    /// chromstrand → FeatureIndex for repeat masks, built in count
    pub mask_indexes: HashMap<String, FeatureIndex>,
    /// Set when the worker count was defaulted rather than asked for
    #[cfg_attr(not(feature = "bam"), allow(dead_code))]
    pub(crate) retry_one_worker: bool,
}

pub enum UmiExtension {
    No,
    Chr,
    Gene,
    Nbp(usize),
    WithoutUmi,
}

#[cfg(feature = "bam")]
#[derive(Clone, Copy)]
pub(crate) struct CountProgress {
    pub records_processed: u64,
    pub completed_barcodes: u64,
    pub completed_cells: u64,
    pub active_barcodes: usize,
    pub active_cells: usize,
    pub active_records: usize,
    pub estimated_read_bytes: usize,
    pub estimated_dense_bytes: usize,
    pub elapsed_seconds: f64,
    pub cursor: u64,
    pub batch_committed: bool,
}

#[cfg(feature = "bam")]
#[derive(Clone, Copy)]
struct BatchMemory {
    requested_limit: usize,
    effective_limit: usize,
    read_bytes: usize,
    evidence_bytes: usize,
    dense_bytes: usize,
    cell_key_bytes: usize,
    checkpoint_bytes: usize,
}

#[cfg(feature = "bam")]
impl BatchMemory {
    fn new(requested_limit: usize, effective_limit: usize) -> Self {
        Self {
            requested_limit,
            effective_limit,
            read_bytes: 0,
            evidence_bytes: 0,
            dense_bytes: 0,
            cell_key_bytes: 0,
            checkpoint_bytes: 0,
        }
    }

    fn estimated_bytes(&self) -> usize {
        self.read_bytes
            .saturating_add(self.evidence_bytes)
            .saturating_add(self.dense_bytes)
            .saturating_add(self.cell_key_bytes)
            .saturating_add(self.checkpoint_bytes)
    }

    /// Charges retained evidence bookkeeping, doubled like the evidence itself.
    fn charge(&mut self, bytes: usize) {
        self.evidence_bytes = self.evidence_bytes.saturating_add(2 * bytes);
    }

    fn already_allocated_bytes(&self) -> usize {
        (self.read_bytes / 2).saturating_add(self.cell_key_bytes)
    }

    fn check(&self, component: &str) -> anyhow::Result<()> {
        let estimate = self.estimated_bytes();
        anyhow::ensure!(
            estimate <= self.effective_limit,
            "count memory budget exceeded: component={component} estimated_bytes={estimate} requested_limit_bytes={} effective_limit_bytes={}; checkpoints retained",
            self.requested_limit,
            self.effective_limit
        );
        Ok(())
    }
}

#[cfg(feature = "bam")]
#[derive(Default)]
struct IndexCursors<'a> {
    features: HashMap<&'a str, usize>,
    masks: HashMap<&'a str, usize>,
}

#[cfg(feature = "bam")]
impl<'a> IndexCursors<'a> {
    fn feature(&mut self, key: &'a str) -> &mut usize {
        self.features.entry(key).or_default()
    }

    fn mask(&mut self, key: &'a str) -> &mut usize {
        self.masks.entry(key).or_default()
    }
}

#[cfg(feature = "bam")]
fn has_enclosing_mask<'a>(
    indexes: &'a HashMap<String, FeatureIndex>,
    cursors: &mut IndexCursors<'a>,
    key: &str,
    read: &Read,
) -> bool {
    let Some((index_key, index)) = indexes.get_key_value(key) else {
        return false;
    };
    index.has_ivls_enclosing_with_cursor(cursors.mask(index_key), read)
}

#[cfg(feature = "bam")]
fn find_feature_overlaps<'a>(
    indexes: &'a HashMap<String, FeatureIndex>,
    cursors: &mut IndexCursors<'a>,
    key: &str,
    read: &Read,
) -> Vec<CompactSegmentMatch> {
    let Some((index_key, index)) = indexes.get_key_value(key) else {
        return Vec::new();
    };
    // shortcut: overlap evidence is charged after materialization, bounding the transient to one mapping per worker; upgrade to a preflight visitor if this limit changes.
    index.find_overlapping_ivls_compact_with_cursor(cursors.feature(index_key), read)
}

#[cfg(feature = "bam")]
fn estimated_read_bytes(read: &Read) -> usize {
    std::mem::size_of::<Read>()
        .saturating_add(read.bc.len())
        .saturating_add(read.umi.len())
        .saturating_add(read.sample.len())
        .saturating_add(read.chrom.len())
        .saturating_add(read.segments.capacity().saturating_mul(16))
        .saturating_add(128)
        .saturating_mul(2)
}

#[cfg(feature = "bam")]
fn estimated_cell_key_bytes(capacity: usize) -> usize {
    std::mem::size_of::<String>()
        .saturating_add(capacity)
        .saturating_add(32)
}

#[cfg(feature = "bam")]
fn estimated_dense_bytes(genes: usize, cells: usize, layers: usize) -> usize {
    genes
        .saturating_mul(cells)
        .saturating_mul(layers)
        .saturating_mul(8)
}

#[cfg(feature = "bam")]
fn estimated_checkpoint_bytes(cell_key_bytes: usize, cells: usize, layers: usize) -> usize {
    // Sparse entries stream to gzip; account for copied keys and bounded writer buffers.
    cell_key_bytes
        .saturating_add(cells.saturating_mul(std::mem::size_of::<String>()))
        .saturating_add(layers.saturating_mul(2 * std::mem::size_of::<u64>()))
        .saturating_add(64 * 1024)
}

impl ExInCounter {
    /// Creates a new `ExInCounter`. Sets up UMI extension mode, barcode/UMI tag
    /// names, and report settings.
    ///
    /// Python: ExInCounter.__init__
    pub fn new(
        sampleid: String,
        logic: Box<dyn Logic>,
        valid_bcset: Option<HashSet<String>>,
        umi_extension: &str,
        onefilepercell: bool,
        dump_option: &str,
        outputfolder: String,
    ) -> anyhow::Result<Self> {
        let (filter_mode, valid_bcset) = match valid_bcset {
            Some(s) => (true, s),
            None => (false, HashSet::new()),
        };
        let umi_ext = if umi_extension.to_lowercase() == "no" {
            UmiExtension::No
        } else if umi_extension.to_lowercase() == "chr" {
            UmiExtension::Chr
        } else if umi_extension.to_lowercase() == "gene" || umi_extension.to_lowercase() == "gx" {
            UmiExtension::Gene
        } else if umi_extension.to_lowercase().ends_with("bp") {
            let nbp: usize = umi_extension[..umi_extension.len() - 2]
                .parse()
                .map_err(|_| anyhow::anyhow!("Invalid umi_extension: {umi_extension}"))?;
            UmiExtension::Nbp(nbp)
        } else if umi_extension.to_lowercase() == "without_umi" {
            UmiExtension::WithoutUmi
        } else {
            anyhow::bail!(
                "umi_extension {umi_extension} is not allowed. Use `no`, `Gene` or `[N]bp`"
            );
        };
        let (kind_of_report, every_n_report) = if dump_option.starts_with('p') {
            ('p', dump_option[1..].parse::<usize>().unwrap_or(0))
        } else {
            ('h', dump_option.parse::<usize>().unwrap_or(0))
        };
        Ok(ExInCounter {
            sampleid,
            outputfolder,
            filter_mode,
            valid_bcset,
            annotations_by_chrm_strand: HashMap::new(),
            mask_ivls_by_chromstrand: HashMap::new(),
            geneid2ix: HashMap::new(),
            genes: HashMap::new(),
            umi_extension: umi_ext,
            onefilepercell,
            kind_of_report,
            every_n_report,
            report_state: 0,
            logic,
            cellbarcode_str: "CB".to_string(),
            umibarcode_str: "UB".to_string(),
            sample_tag: None,
            cb_is_integer: false,
            five_prime: false,
            experimental_gene_umi: false,
            putative_cell_tag: None,
            min_molecules: 80,
            sample_prefix: true,
            tms_flat: Vec::new(),
            feature_indexes: HashMap::new(),
            mask_indexes: HashMap::new(),
            retry_one_worker: false,
        })
    }

    /// Strand of the transcript a read comes from.
    #[cfg(feature = "bam")]
    fn transcript_strand(&self, flags: Flags) -> char {
        let antisense = self.five_prime && !(flags.is_segmented() && flags.is_first_segment());
        if flags.is_reverse_complemented() != antisense {
            '-'
        } else {
            '+'
        }
    }

    // ── UMI / barcode extraction ──────────────────────────────────────────────

    /// Python: _no_extension
    #[cfg(feature = "bam")]
    fn no_extension(&self, read: &Record) -> anyhow::Result<String> {
        let umi_tag: [u8; 2] = self
            .umibarcode_str
            .as_bytes()
            .try_into()
            .map_err(|_| anyhow::anyhow!("UMI tag {} must be 2 chars", self.umibarcode_str))?;
        let tag = read
            .data()
            .get(&umi_tag)
            .ok_or_else(|| anyhow::anyhow!("UMI tag {} missing", self.umibarcode_str))?
            .map_err(|e| anyhow::anyhow!("UMI tag {} read error: {e}", self.umibarcode_str))?;
        Ok(aux_to_string(tag))
    }

    /// Python: _extension_Nbp
    #[cfg(feature = "bam")]
    fn extension_nbp(&self, read: &Record, nbp: usize) -> anyhow::Result<String> {
        let umi_tag: [u8; 2] = self
            .umibarcode_str
            .as_bytes()
            .try_into()
            .map_err(|_| anyhow::anyhow!("UMI tag {} must be 2 chars", self.umibarcode_str))?;
        let umi = aux_to_string(
            read.data()
                .get(&umi_tag)
                .ok_or_else(|| anyhow::anyhow!("UMI tag {} missing", self.umibarcode_str))?
                .map_err(|e| anyhow::anyhow!("UMI tag {} read error: {e}", self.umibarcode_str))?,
        );
        let seq = read.sequence();
        let clip: String = (0..nbp.min(seq.len()))
            .filter_map(|i| seq.get(i))
            .map(|b| b as char)
            .collect();
        Ok(format!("{umi}{clip}"))
    }

    /// Python: _extension_Gene
    #[cfg(feature = "bam")]
    fn extension_gene(&self, read: &Record) -> anyhow::Result<String> {
        let umi_tag: [u8; 2] = self
            .umibarcode_str
            .as_bytes()
            .try_into()
            .map_err(|_| anyhow::anyhow!("UMI tag {} must be 2 chars", self.umibarcode_str))?;
        let umi = aux_to_string(
            read.data()
                .get(&umi_tag)
                .ok_or_else(|| anyhow::anyhow!("UMI tag {} missing", self.umibarcode_str))?
                .map_err(|e| anyhow::anyhow!("UMI tag {} read error: {e}", self.umibarcode_str))?,
        );
        let gx = read
            .data()
            .get(b"GX")
            .and_then(|r| r.ok())
            .map(aux_to_string)
            .unwrap_or_else(|| "withoutGX".to_string());
        Ok(format!("{umi}_{gx}"))
    }

    /// Python: _placeholder_umi
    #[cfg(feature = "bam")]
    fn placeholder_umi(&self, _read: &Record) -> anyhow::Result<String> {
        let mut rng = rand::thread_rng();
        let s: String = (0..PLACEHOLDER_UMI_LEN)
            .map(|_| {
                let idx = rng.gen_range(0..36usize);
                if idx < 26 {
                    (b'A' + idx as u8) as char
                } else {
                    (b'0' + (idx - 26) as u8) as char
                }
            })
            .collect();
        Ok(s)
    }

    /// Python: _extension_chr
    #[cfg(feature = "bam")]
    fn extension_chr(&self, read: &Record) -> anyhow::Result<String> {
        let umi_tag: [u8; 2] = self
            .umibarcode_str
            .as_bytes()
            .try_into()
            .map_err(|_| anyhow::anyhow!("UMI tag {} must be 2 chars", self.umibarcode_str))?;
        let umi = aux_to_string(
            read.data()
                .get(&umi_tag)
                .ok_or_else(|| anyhow::anyhow!("UMI tag {} missing", self.umibarcode_str))?
                .map_err(|e| anyhow::anyhow!("UMI tag {} read error: {e}", self.umibarcode_str))?,
        );
        // noodles reference_sequence_id mirrors htslib tid (htslib uses -1 when absent).
        let rname = read
            .reference_sequence_id()
            .and_then(|r| r.ok())
            .map(|id| id as i64)
            .unwrap_or(-1);
        // htslib pos() is 0-based; noodles alignment_start() is 1-based, so subtract 1.
        let pos0 = read
            .alignment_start()
            .and_then(|r| r.ok())
            .map(|p| p.get() as i64 - 1)
            .unwrap_or(-1);
        let rstart = pos0 / 10_000_000;
        Ok(format!("{umi}_{rname}:{rstart}"))
    }

    /// A whitelist entry matches its exact barcode; a bare entry also matches
    /// that barcode with any GEM-group suffix (`-1`, `-2`), each a cell of its own.
    #[cfg(feature = "bam")]
    fn whitelisted(&self, bc: &str) -> bool {
        self.valid_bcset.contains(bc)
            || gem_stem(bc).is_some_and(|stem| self.valid_bcset.contains(stem))
    }

    /// Fails when no barcode in any BAM matches the whitelist; stops at the first match.
    #[cfg(feature = "bam")]
    pub fn require_whitelist_match(&self, bamfiles: &[String]) -> anyhow::Result<()> {
        let mut bam_suffixed = false;
        for bamfile in bamfiles {
            let mut reader = open_bam_threaded(bamfile)?;
            reader
                .read_header()
                .map_err(|e| anyhow::anyhow!("Cannot read BAM header {bamfile}: {e}"))?;
            let mut rec = Record::default();
            while reader.read_record(&mut rec)? != 0 {
                if let Ok(bc) = self.normal_cell_barcode_get(&rec) {
                    if self.whitelisted(&bc) {
                        return Ok(());
                    }
                    bam_suffixed |= gem_stem(&bc).is_some();
                }
            }
        }
        let hint = if !bam_suffixed && self.valid_bcset.iter().any(|bc| gem_stem(bc).is_some()) {
            ": the list entries carry a suffix (ACGT-1) and the BAM barcodes do not; \
             remove the suffix from the list"
        } else {
            ""
        };
        anyhow::bail!(
            "no {} barcode in the BAM matches the whitelist{hint}",
            self.cellbarcode_str
        )
    }

    /// Python: _normal_cell_barcode_get
    ///
    /// The BD Rhapsody `CB` tag is an integer cell-label index (1-384**3), so
    /// with `cb_is_integer` the decimal form of that index is the barcode;
    /// otherwise the tag holds a nucleotide string.
    #[cfg(feature = "bam")]
    fn normal_cell_barcode_get(&self, read: &Record) -> anyhow::Result<String> {
        let cb_tag: [u8; 2] = self
            .cellbarcode_str
            .as_bytes()
            .try_into()
            .map_err(|_| anyhow::anyhow!("CB tag {} must be 2 chars", self.cellbarcode_str))?;
        let tag = read
            .data()
            .get(&cb_tag)
            .ok_or_else(|| anyhow::anyhow!("CB tag {} missing", self.cellbarcode_str))?
            .map_err(|e| anyhow::anyhow!("CB tag {} read error: {e}", self.cellbarcode_str))?;
        self.barcode_value(tag)
    }

    /// The barcode held by a cell tag. A BD cell label is an integer tag or, as in
    /// real Bioproduct BAMs, its decimal string; both give the same barcode.
    #[cfg(feature = "bam")]
    fn barcode_value(
        &self,
        tag: noodles_sam::alignment::record::data::field::Value,
    ) -> anyhow::Result<String> {
        use noodles_sam::alignment::record::data::field::Value;
        if !self.cb_is_integer {
            return Ok(aux_to_string(tag));
        }
        let index = match &tag {
            // Canonical digits only: the sort groups strings by their bytes.
            Value::String(s) if !s.starts_with(b"0") && s.iter().all(u8::is_ascii_digit) => {
                std::str::from_utf8(s).ok().and_then(|s| s.parse().ok())
            }
            Value::String(s) if AsRef::<[u8]>::as_ref(s) == b"0" => Some(0),
            _ => tag.as_int(),
        }
        .with_context(|| {
            format!(
                "CB tag {} is not an integer cell-label index",
                self.cellbarcode_str
            )
        })?;
        anyhow::ensure!(
            index > 0,
            "CB tag {} is 0: no cell label detected",
            self.cellbarcode_str
        );
        Ok(index.to_string())
    }

    /// Reads that do not come from a putative cell (BD Rhapsody `CN` tag is
    /// `x`) are dropped before a molecule is formed.
    #[cfg(feature = "bam")]
    fn putative_cell(&self, read: &Record) -> anyhow::Result<bool> {
        let Some(tag) = &self.putative_cell_tag else {
            return Ok(true);
        };
        let cn_tag: [u8; 2] = tag
            .as_bytes()
            .try_into()
            .map_err(|_| anyhow::anyhow!("Putative-cell tag {tag} must be 2 chars"))?;
        let value = read
            .data()
            .get(&cn_tag)
            .ok_or_else(|| anyhow::anyhow!("Putative-cell tag {tag} missing"))?
            .map_err(|e| anyhow::anyhow!("Putative-cell tag {tag} read error: {e}"))?;
        Ok(aux_to_string(value) == "T")
    }

    // ── BAM peek ─────────────────────────────────────────────────────────────

    /// Python: peek — detect CB/UB vs XC/XM tag names from first `lines` reads
    #[cfg(feature = "bam")]
    pub fn peek(&mut self, bamfile: &str, lines: usize) -> anyhow::Result<()> {
        debug!("Peeking into {bamfile}");
        let mut reader = std::fs::File::open(bamfile)
            .map(bam::io::Reader::new)
            .map_err(|e| anyhow::anyhow!("Cannot open BAM {bamfile}: {e}"))?;
        reader
            .read_header()
            .map_err(|e| anyhow::anyhow!("Cannot read BAM header {bamfile}: {e}"))?;
        let mut cellranger = 0usize;
        let mut dropseq = 0usize;
        let mut failed = 0usize;
        let mut rec = Record::default();
        let mut i = 0usize;
        loop {
            match reader.read_record(&mut rec) {
                Ok(0) => break,
                Ok(_) => {}
                Err(e) => return Err(anyhow::anyhow!("BAM read error: {e}")),
            }
            if rec.flags().is_unmapped() {
                continue;
            }
            if rec.data().get(b"CB").is_some_and(|r| r.is_ok())
                && rec.data().get(b"UB").is_some_and(|r| r.is_ok())
            {
                cellranger += 1;
            } else if rec.data().get(b"XC").is_some_and(|r| r.is_ok())
                && rec.data().get(b"XM").is_some_and(|r| r.is_ok())
            {
                dropseq += 1;
            } else {
                warn!("Not found cell and umi barcode in entry {i} of the bam file");
                failed += 1;
            }
            if cellranger > lines {
                self.cellbarcode_str = "CB".to_string();
                self.umibarcode_str = "UB".to_string();
                break;
            } else if dropseq > lines {
                self.cellbarcode_str = "XC".to_string();
                self.umibarcode_str = "XM".to_string();
                break;
            } else if failed > 5 * lines {
                anyhow::bail!(
                    "The bam file does not contain cell and umi barcodes appropriately formatted."
                );
            }
            i += 1;
        }
        Ok(())
    }

    /// Python: peek_umi_only — detect UB vs XM from first `lines` reads
    #[cfg(feature = "bam")]
    pub fn peek_umi_only(&mut self, bamfile: &str, lines: usize) -> anyhow::Result<()> {
        debug!("Peeking into {bamfile}");
        let mut reader = std::fs::File::open(bamfile)
            .map(bam::io::Reader::new)
            .map_err(|e| anyhow::anyhow!("Cannot open BAM {bamfile}: {e}"))?;
        reader
            .read_header()
            .map_err(|e| anyhow::anyhow!("Cannot read BAM header {bamfile}: {e}"))?;
        let mut cellranger = 0usize;
        let mut dropseq = 0usize;
        let mut failed = 0usize;
        let mut rec = Record::default();
        let mut i = 0usize;
        loop {
            match reader.read_record(&mut rec) {
                Ok(0) => break,
                Ok(_) => {}
                Err(e) => return Err(anyhow::anyhow!("BAM read error: {e}")),
            }
            if rec.flags().is_unmapped() {
                continue;
            }
            if rec.data().get(b"UB").is_some_and(|r| r.is_ok()) {
                cellranger += 1;
            } else if rec.data().get(b"XM").is_some_and(|r| r.is_ok()) {
                dropseq += 1;
            } else {
                warn!("Not found umi barcode in entry {i} of the bam file");
                failed += 1;
            }
            if cellranger > lines {
                self.umibarcode_str = "UB".to_string();
                break;
            } else if dropseq > lines {
                self.umibarcode_str = "XM".to_string();
                break;
            } else if failed > 5 * lines {
                anyhow::bail!(
                    "The bam file does not contain umi barcodes appropriately formatted."
                );
            }
            i += 1;
        }
        Ok(())
    }

    // ── CIGAR parsing ─────────────────────────────────────────────────────────

    /// Python: parse_cigar_tuple
    /// Returns (segments, ref_skip, clip5, clip3)
    pub fn parse_cigar_tuple(
        cigartuples: &[(u32, u32)],
        pos: i64,
    ) -> (Vec<(i64, i64)>, bool, i64, i64) {
        Self::parse_cigar_ops(cigartuples.iter().copied(), pos)
    }

    fn parse_cigar_ops(
        cigartuples: impl IntoIterator<Item = (u32, u32)>,
        pos: i64,
    ) -> (Vec<(i64, i64)>, bool, i64, i64) {
        let mut segments: Vec<(i64, i64)> = Vec::new();
        let mut hole_to_remove: std::collections::BTreeSet<usize> =
            std::collections::BTreeSet::new();
        let mut ref_skip = false;
        let mut clip5: i64 = 0;
        let mut clip3: i64 = 0;
        let mut p = pos;
        let mut cigar = cigartuples.into_iter().peekable();
        let mut previous_op = None;

        while let Some((op, len)) = cigar.next() {
            let length = len as i64;
            let prev_ok = previous_op == Some(0);
            let next_ok = cigar.peek().is_some_and(|(next_op, _)| *next_op == 0);
            match op {
                0 => {
                    // BAM_CMATCH, and `=`/`X`, whose adjacent runs are one segment.
                    match segments.last_mut() {
                        Some(last) if prev_ok => last.1 += length,
                        _ => segments.push((p, p + length - 1)),
                    }
                    p += length;
                }
                3 => {
                    // BAM_CREF_SKIP (splice)
                    ref_skip = true;
                    p += length;
                }
                2 => {
                    // BAM_CDEL
                    if length <= PATCH_INDELS {
                        if prev_ok && next_ok {
                            hole_to_remove.insert(segments.len().saturating_sub(1));
                        }
                    }
                    p += length;
                }
                4 => {
                    // BAM_CSOFT_CLIP: clipped bases consume no reference.
                    if p == pos {
                        clip5 = length;
                    } else {
                        clip3 = length;
                    }
                }
                1 => {
                    // BAM_CINS
                    if length <= PATCH_INDELS {
                        if prev_ok && next_ok {
                            hole_to_remove.insert(segments.len().saturating_sub(1));
                        }
                    }
                }
                5 => {
                    // BAM_CHARD_CLIP
                    warn!("Hard clip was encountered! All mapping are assumed soft clipped");
                }
                _ => {}
            }
            previous_op = Some(op);
        }

        // Merge segments separated by small indels
        let holes: Vec<usize> = hole_to_remove.into_iter().collect();
        for (a, &b) in holes.iter().enumerate() {
            let adjusted = b - a;
            if adjusted + 1 < segments.len() {
                let fused_end = segments[adjusted + 1].1;
                segments.remove(adjusted + 1);
                segments[adjusted].1 = fused_end;
            }
        }

        (segments, ref_skip, clip5, clip3)
    }

    // ── GTF / annotation parsing ──────────────────────────────────────────────

    /// Reads a repeat-masking GTF file and populates `mask_ivls_by_chromstrand`.
    ///
    /// Adjacent or overlapping repeat intervals within `tolerance` bases are merged
    /// into a single `Feature`. Chromosome names go through [`normalize_chrom`].
    ///
    /// Python: read_repeats
    pub fn read_repeats(&mut self, gtf_file: &str, tolerance: i64) -> anyhow::Result<()> {
        debug!("Reading {gtf_file}, the file will be sorted in memory");
        let mut gtf_lines: Vec<String> = open_gtf(gtf_file)?
            .lines()
            .collect::<std::io::Result<_>>()
            .with_context(|| format!("Reading GTF {gtf_file}"))?;
        gtf_lines.retain(|l| !l.starts_with('#'));

        // Schwartzian transform — same rationale as in read_transcriptmodels.
        let sort_keys: Vec<(String, bool, i64)> = gtf_lines
            .iter()
            .map(|line| {
                let mut it = line.splitn(8, '\t');
                let chrom = it.next().unwrap_or("").to_string();
                let _ = it.next();
                let _ = it.next();
                let pos: i64 = it.next().unwrap_or("0").parse().unwrap_or(0);
                let _ = it.next();
                let _ = it.next();
                let strand_plus = it.next().map_or(false, |s| s == "+");
                (chrom, strand_plus, pos)
            })
            .collect();
        let mut order: Vec<usize> = (0..gtf_lines.len()).collect();
        order.sort_by(|&a, &b| {
            sort_keys[a]
                .cmp(&sort_keys[b])
                .then(gtf_lines[a].cmp(&gtf_lines[b]))
        });
        drop(sort_keys);
        let gtf_lines: Vec<String> = order
            .into_iter()
            .map(|i| std::mem::take(&mut gtf_lines[i]))
            .collect();

        if gtf_lines.is_empty() {
            return Ok(());
        }

        let mut repeat_ivls_list: Vec<Feature> = Vec::new();
        let first = parse_gtf_fields(&gtf_lines[0]);
        let mut curr_start = first.3;
        let mut curr_end = first.4;
        let mut curr_n: i64 = 1;
        let mut curr_chromstrand = format!("{}{}", normalize_chrom(&first.0), first.6);

        for line in &gtf_lines[1..] {
            let fields = parse_gtf_fields(line);
            let chrom = normalize_chrom(&fields.0);
            let start = fields.3;
            let end = fields.4;
            let strand = fields.6.clone();
            let chromstrand = format!("{chrom}{strand}");

            // The pending interval belongs to the chromosome strand being left.
            if chromstrand != curr_chromstrand {
                repeat_ivls_list.push(Feature::new(curr_start, curr_end, b'r', curr_n, None));
                self.mask_ivls_by_chromstrand.insert(
                    std::mem::replace(&mut curr_chromstrand, chromstrand),
                    std::mem::take(&mut repeat_ivls_list),
                );
                (curr_start, curr_end, curr_n) = (start, end, 1);
                continue;
            }

            if start > curr_end + tolerance {
                // Close the pending interval and push it into the current list.
                repeat_ivls_list.push(Feature::new(curr_start, curr_end, b'r', curr_n, None));
                curr_start = start;
                curr_end = end;
                curr_n = 1;
            } else {
                // Extend the current merged interval.
                curr_end = end;
                curr_n += 1;
            }
        }
        // Flush the last pending interval.
        repeat_ivls_list.push(Feature::new(curr_start, curr_end, b'r', curr_n, None));
        self.mask_ivls_by_chromstrand
            .insert(curr_chromstrand, repeat_ivls_list);

        let n: usize = self
            .mask_ivls_by_chromstrand
            .values()
            .map(|v| v.len())
            .sum();
        for list in self.mask_ivls_by_chromstrand.values_mut() {
            list.sort();
        }
        debug!("Processed masked annotation .gtf and generated {n} intervals to mask!");
        Ok(())
    }

    /// Python: assign_indexes_to_genes
    /// `gene_order` lists gene IDs in the order their first transcript was encountered in the
    /// sorted GTF — this is exactly Python's OrderedDict insertion order.
    pub fn assign_indexes_to_genes(
        &mut self,
        features: &BTreeMap<String, TranscriptModel>,
        gene_order: &[String],
    ) {
        debug!("Assigning indexes to genes");
        // Group once; a scan of all transcripts per gene is quadratic.
        let mut by_gene: HashMap<&str, Vec<&TranscriptModel>> = HashMap::new();
        for tm in features.values() {
            by_gene.entry(&tm.geneid).or_default().push(tm);
        }
        // Iterate in GTF-encounter order so gene indices match Python exactly.
        // gene_order[i] is the gene ID whose first transcript appeared i-th in the sorted GTF.
        for trmodel in gene_order
            .iter()
            .flat_map(|gid| by_gene.get(gid.as_str()).into_iter().flatten())
        {
            if let Some(gi) = self.genes.get_mut(&trmodel.geneid) {
                if gi.start > trmodel.start() {
                    gi.start = trmodel.start();
                }
                if gi.end < trmodel.end() {
                    gi.end = trmodel.end();
                }
            } else {
                let ix = self.geneid2ix.len();
                self.geneid2ix.insert(trmodel.geneid.clone(), ix);
                self.genes.insert(
                    trmodel.geneid.clone(),
                    GeneInfo::new(
                        trmodel.genename.clone(),
                        trmodel.geneid.clone(),
                        &trmodel.chromstrand,
                        trmodel.start(),
                        trmodel.end(),
                    ),
                );
            }
        }
    }

    /// Python: peek_and_correct
    pub fn peek_and_correct(&self, gtf_lines: Vec<String>) -> Vec<String> {
        let regex_exonno = Regex::new(r#"exon_number "*?([\w]+)"#).unwrap();
        let regex_trid = Regex::new(r#"transcript_id "([^"]+)""#).unwrap();

        let mut flag = false;
        for lin in gtf_lines.iter().take(500) {
            let parts: Vec<&str> = lin.splitn(9, '\t').collect();
            if parts.len() < 9 {
                continue;
            }
            if parts[2] == "exon" && regex_exonno.find(parts[8]).is_none() {
                flag = true;
                break;
            }
        }
        if !flag {
            return gtf_lines;
        }

        warn!("The entry exon_number was not present in the gtf file. It will be inferred from the position.");

        let mut lines_minus: Vec<(String, i64, i64, String)> = Vec::new();
        let mut lines_plus: Vec<(String, i64, i64, String)> = Vec::new();

        for lin in &gtf_lines {
            let parts: Vec<&str> = lin.splitn(9, '\t').collect();
            if parts.len() < 9 || parts[2] != "exon" {
                continue;
            }
            let start: i64 = parts[3].parse().unwrap_or(0);
            let end: i64 = parts[4].parse().unwrap_or(0);
            let strand = parts[6];
            let trid = regex_trid
                .captures(parts[8])
                .and_then(|c| c.get(1))
                .map(|m| m.as_str().to_string())
                .unwrap_or_default();
            if strand == "-" {
                lines_minus.push((trid, start, end, lin.clone()));
            } else {
                lines_plus.push((trid, start, end, lin.clone()));
            }
        }

        lines_plus.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
        lines_minus.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));

        let mut modified: Vec<String> = Vec::new();
        let mut current_trid = String::new();
        let mut exon_n = 1usize;
        for (trid, _start, _end, lin) in &lines_plus {
            if *trid != current_trid {
                current_trid = trid.clone();
                exon_n = 1;
            } else {
                exon_n += 1;
            }
            let trimmed = lin.trim_end_matches('\n');
            modified.push(format!("{trimmed} exon_number \"{exon_n}\";\n"));
        }
        // Python bug-faithful: minus lines also appended to modified_lines_plus
        exon_n = 1;
        current_trid = String::new();
        for (trid, _start, _end, lin) in lines_minus.iter().rev() {
            if *trid != current_trid {
                current_trid = trid.clone();
                exon_n = 1;
            } else {
                exon_n += 1;
            }
            let trimmed = lin.trim_end_matches('\n');
            modified.push(format!("{trimmed} exon_number \"{exon_n}\";\n"));
        }
        modified
    }

    /// Python: read_transcriptmodels
    pub fn read_transcriptmodels(&mut self, gtf_file: &str) -> anyhow::Result<()> {
        let regex_trid = Regex::new(r#"transcript_id "([^"]+)""#).unwrap();
        let regex_trname = Regex::new(r#"transcript_name "([^"]+)""#).unwrap();
        let regex_geneid = Regex::new(r#"gene_id "([^"]+)""#).unwrap();
        let regex_genename = Regex::new(r#"gene_name "([^"]+)""#).unwrap();
        let regex_exonno = Regex::new(r#"exon_number "*?([\w]+)"#).unwrap();

        // Read only exon lines up front: the main loop only uses feature_type == "exon".
        // Filtering during collection avoids allocating ~3× as many Strings for CDS/UTR/gene lines.
        let mut raw_lines = Vec::new();
        for line in open_gtf(gtf_file)?.lines() {
            let line = line.with_context(|| format!("Reading GTF {gtf_file}"))?;
            if !line.starts_with('#') && line.splitn(4, '\t').nth(2) == Some("exon") {
                raw_lines.push(line);
            }
        }

        let raw_lines = self.peek_and_correct(raw_lines);

        // Schwartzian transform: extract (chrom, strand_plus, pos) keys once O(n),
        // then sort indices O(n log n) comparing only those small keys.
        // The old sort_by(sorting_key) re-parsed and cloned each line on every comparison
        // call — O(n log n) full-line clones — which dominated runtime for large GTFs.
        let sort_keys: Vec<(&str, bool, i64)> = raw_lines
            .iter()
            .map(|line| {
                let mut it = line.splitn(8, '\t');
                let chrom = it.next().unwrap_or("");
                let _ = it.next(); // source
                let _ = it.next(); // feature
                let pos: i64 = it.next().unwrap_or("0").parse().unwrap_or(0);
                let _ = it.next(); // end
                let _ = it.next(); // score
                let strand_plus = it.next().map_or(false, |s| s == "+");
                (chrom, strand_plus, pos)
            })
            .collect();
        let mut order: Vec<usize> = (0..raw_lines.len()).collect();
        // Stable sort with full-line tiebreaker matches Python's sorted(..., key=sorting_key).
        // Python's key is (chrom, strand_plus, start, full_line); for ties on the first three
        // fields the full line is compared lexicographically.  sort_unstable_by ignores ties,
        // which produces a different gene-encounter order for same-start exons.
        order.par_sort_by(|&a, &b| {
            sort_keys[a]
                .cmp(&sort_keys[b])
                .then(raw_lines[a].cmp(&raw_lines[b]))
        });
        drop(sort_keys);
        let mut raw_lines = raw_lines;
        let gtf_lines: Vec<String> = order
            .into_iter()
            .map(|i| std::mem::take(&mut raw_lines[i]))
            .collect();
        drop(raw_lines);

        let mut curr_chromstrand: Option<String> = None;
        let mut features: BTreeMap<String, TranscriptModel> = BTreeMap::new();
        let mut gene_order: Vec<String> = Vec::new();
        let mut seen_geneids: std::collections::HashSet<String> = std::collections::HashSet::new();
        let mut nth_line = 0usize;

        for line in &gtf_lines {
            nth_line += 1;
            let parts: Vec<&str> = line.splitn(9, '\t').collect();
            if parts.len() < 9 {
                continue;
            }
            let raw_chrom = parts[0];
            let feature_type = parts[2];
            let start_str = parts[3];
            let end_str = parts[4];
            let strand = parts[6];
            let tags = parts[8];

            let chrom = normalize_chrom(raw_chrom);
            let chromstrand = format!("{chrom}{strand}");

            if Some(&chromstrand) != curr_chromstrand.as_ref() {
                if let Some(ref cs) = curr_chromstrand {
                    if self.annotations_by_chrm_strand.contains_key(&chromstrand) {
                        anyhow::bail!(
                            "Genome annotation gtf file is not sorted correctly! \
                             Run: sort -k1,1 -k7,7 -k4,4n -o [GTF_OUTFILE] [GTF_INFILE]"
                        );
                    }
                    debug!("Done with {cs} [line {}]", nth_line - 1);
                    self.assign_indexes_to_genes(&features, &gene_order);
                    self.annotations_by_chrm_strand.insert(cs.clone(), features);
                    debug!("Seen {} genes until now", self.geneid2ix.len());
                }
                features = BTreeMap::new();
                gene_order = Vec::new();
                seen_geneids = std::collections::HashSet::new();
                debug!("Parsing Chromosome {chrom} strand {strand} [line {nth_line}]");
                curr_chromstrand = Some(chromstrand.clone());
            }

            if feature_type == "exon" {
                let trid = regex_trid
                    .captures(tags)
                    .and_then(|c| c.get(1))
                    .map(|m| m.as_str().to_string())
                    .unwrap_or_default();
                let geneid = regex_geneid
                    .captures(tags)
                    .and_then(|c| c.get(1))
                    .map(|m| m.as_str().to_string())
                    .unwrap_or_default();
                let exonno_str = regex_exonno
                    .captures(tags)
                    .and_then(|c| c.get(1))
                    .map(|m| m.as_str().to_string())
                    .ok_or_else(|| {
                        anyhow::anyhow!(
                            "The genome annotation .gtf file does not contain exon_number."
                        )
                    })?;
                let exonno: i64 = exonno_str.parse().unwrap_or(1);
                let start: i64 = start_str.parse().unwrap_or(0);
                let end: i64 = end_str.parse().unwrap_or(0);

                if seen_geneids.insert(geneid.clone()) {
                    gene_order.push(geneid.clone());
                }
                let tm = features.entry(trid.clone()).or_insert_with(|| {
                    let trname = regex_trname
                        .captures(tags)
                        .and_then(|c| c.get(1))
                        .map(|m| m.as_str().to_string())
                        .unwrap_or_else(|| trid.clone());
                    let genename = regex_genename
                        .captures(tags)
                        .and_then(|c| c.get(1))
                        .map(|m| m.as_str().to_string())
                        .unwrap_or_else(|| geneid.clone());
                    TranscriptModel::new(
                        trid.clone(),
                        trname,
                        geneid,
                        genename,
                        chromstrand.clone(),
                    )
                });
                tm.append_exon(Feature::new(start, end, b'e', exonno, None));
            }
        }

        // flush last chromosome
        if let Some(cs) = curr_chromstrand {
            self.assign_indexes_to_genes(&features, &gene_order);
            self.annotations_by_chrm_strand.insert(cs.clone(), features);
            debug!("Done with {cs} [line {}]", nth_line.saturating_sub(1));
        }
        anyhow::ensure!(
            !self.geneid2ix.is_empty(),
            "no exon records in GTF {gtf_file}"
        );

        debug!(
            "Fixing corner cases of transcript models containing intron longer than {}Kbp",
            LONGEST_INTRON_ALLOWED / 1000
        );
        for tmodels in self.annotations_by_chrm_strand.values_mut() {
            for tm in tmodels.values_mut() {
                tm.chop_if_long_intron(LONGEST_INTRON_ALLOWED);
            }
        }

        // Re-sort by start position within each chromstrand (mirrors Python OrderedDict resort)
        for tmodels in self.annotations_by_chrm_strand.values_mut() {
            let mut vec: Vec<(String, TranscriptModel)> =
                std::mem::take(tmodels).into_iter().collect();
            vec.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap_or(std::cmp::Ordering::Equal));
            *tmodels = vec.into_iter().collect();
        }

        Ok(())
    }

    /// Build tms_flat and feature_indexes once.
    /// Assigns transcript_model_idx on all features so mark_up_introns can propagate is_validated.
    pub fn build_feature_indexes(&mut self) {
        let mut chromstrand_keys: Vec<String> =
            self.annotations_by_chrm_strand.keys().cloned().collect();
        chromstrand_keys.sort();

        // Assign global tm_idx to each TM's features in annotations_by_chrm_strand
        let mut global_idx = 0usize;
        for cs in &chromstrand_keys {
            let tmodels = self.annotations_by_chrm_strand.get_mut(cs).unwrap();
            for (_trid, tm) in tmodels.iter_mut() {
                for feat in &mut tm.list_features {
                    feat.transcript_model_idx = Some(global_idx);
                }
                global_idx += 1;
            }
        }

        // Build tms_flat in the same order (clone after idx assignment)
        self.tms_flat = Vec::new();
        for cs in &chromstrand_keys {
            for tm in self.annotations_by_chrm_strand[cs].values() {
                self.tms_flat.push(tm.clone());
            }
        }

        // Build feature_indexes: flatten all features per chromstrand IN START-POSITION ORDER.
        // Python's annotations_by_chrm_strand is an OrderedDict sorted by TM start position.
        // Rust's BTreeMap sorts by trid. Sort TMs by start position so the stable sort in
        // FeatureIndex::new breaks ties (same start,end) identically to Python.
        self.feature_indexes = HashMap::new();
        for cs in &chromstrand_keys {
            let mut sorted_tms: Vec<&TranscriptModel> =
                self.annotations_by_chrm_strand[cs].values().collect();
            // Python's secondary sort key for equal-start TMs is GTF insertion order, which
            // equals the first-exon-end of each TM (the lex sort of the full GTF line breaks
            // start ties by the end field). Use (start, end_of_first_feature) to match Python.
            sorted_tms.sort_by(|a, b| {
                let a_start = a.list_features.first().map_or(0, |f| f.start);
                let b_start = b.list_features.first().map_or(0, |f| f.start);
                let a_end = a.list_features.first().map_or(0, |f| f.end);
                let b_end = b.list_features.first().map_or(0, |f| f.end);
                a_start.cmp(&b_start).then(a_end.cmp(&b_end))
            });
            let mut all_features: Vec<Feature> = Vec::new();
            for tm in sorted_tms {
                all_features.extend(tm.list_features.iter().cloned());
            }
            let fi = FeatureIndex::new(all_features);
            self.feature_indexes.insert(cs.clone(), fi);
        }
    }

    // ── Main pipeline methods ─────────────────────────────────────────────────

    /// Marks up introns that have reads supporting exon-intron junctions.
    /// Processes a BAM file to identify which introns are supported by reads
    /// spanning the exon-intron boundary. Sets `is_validated` on matching
    /// `Feature` entries so that `count()` can distinguish confident unspliced
    /// molecules.
    ///
    /// Python: mark_up_introns
    #[cfg(feature = "bam")]
    pub fn mark_up_introns(&mut self, bamfile: &str, multimap: bool) -> anyhow::Result<()> {
        if !self.logic.perform_validation_markup() {
            return Ok(());
        }

        if self.feature_indexes.is_empty() {
            self.build_feature_indexes();
        }
        // The scan cursor left by a previous BAM would skip this one's early introns.
        for fi in self.feature_indexes.values_mut() {
            fi.reset();
        }

        let mut currchrom = String::new();
        let mut set_chromosomes_seen: HashSet<String> = HashSet::new();

        let mut reader = open_bam_threaded(bamfile)?;
        let header = reader
            .read_header()
            .map_err(|e| anyhow::anyhow!("Cannot read BAM header {bamfile}: {e}"))?;
        let mut rec = Record::default();
        let mut i = 0usize;

        loop {
            match reader.read_record(&mut rec) {
                Ok(0) => {
                    check_bam_eof(&mut reader, bamfile)?;
                    break;
                }
                Ok(_) => {}
                Err(e) => return Err(anyhow::anyhow!("BAM read error: {e}")),
            }
            i += 1;
            if i % 10_000_000 == 0 {
                debug!("Read first {} million reads", i / 1_000_000);
            }
            if rec.flags().is_unmapped() {
                continue;
            }
            if !multimap
                && rec
                    .data()
                    .get(b"NH")
                    .and_then(|r| r.ok())
                    .map(aux_to_i64)
                    .unwrap_or(1)
                    != 1
            {
                continue;
            }
            if !self.putative_cell(&rec)? {
                continue;
            }
            if self.filter_mode {
                let cb_tag: [u8; 2] = self.cellbarcode_str.as_bytes().try_into().map_err(|_| {
                    anyhow::anyhow!("CB tag {} must be 2 chars", self.cellbarcode_str)
                })?;
                let tag = match rec.data().get(&cb_tag).and_then(|r| r.ok()) {
                    Some(tag) => tag,
                    None => continue,
                };
                // An unreadable label is left to counting, which reports it.
                let Ok(bc) = self.barcode_value(tag) else {
                    continue;
                };
                if !self.whitelisted(&bc) {
                    continue;
                }
            }

            let tid = match rec.reference_sequence_id() {
                Some(Ok(id)) => id,
                _ => continue,
            };
            let chrom_bytes: &[u8] = match header.reference_sequences().get_index(tid) {
                Some((name, _)) => name.as_ref(),
                None => continue,
            };
            let chrom = normalize_chrom(std::str::from_utf8(chrom_bytes).unwrap_or(""));
            let strand = self.transcript_strand(rec.flags());
            // noodles alignment_start() is 1-based, matching the old htslib `pos() + 1`.
            let pos = match rec.alignment_start() {
                Some(Ok(p)) => p.get() as i64,
                _ => continue,
            };

            let (segments, ref_skipped, clip5, clip3) = Self::parse_cigar_ops(
                rec.cigar().iter().filter_map(|op| op.ok()).map(|op| {
                    let l = op.len() as u32;
                    match op.kind() {
                        Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => (0u32, l),
                        Kind::Insertion => (1u32, l),
                        Kind::Deletion => (2u32, l),
                        Kind::Skip => (3u32, l),
                        Kind::SoftClip => (4u32, l),
                        Kind::HardClip => (5u32, l),
                        _ => (255u32, l),
                    }
                }),
                pos,
            );
            if segments.is_empty() {
                continue;
            }

            let read_obj = Read::new(
                String::new(),
                String::new(),
                String::new(),
                chrom.clone(),
                strand,
                pos,
                segments,
                Some(clip5),
                Some(clip3),
                ref_skipped,
            );

            // Discard reads with implausibly large genomic spans (matches Python iter_alignments).
            if read_obj.span() > 3_000_000 {
                warn!("Trashing read, too long span: {}", read_obj.span());
                continue;
            }

            // Don't consider spliced reads in markup
            if read_obj.is_spliced() {
                continue;
            }

            if chrom != currchrom {
                if set_chromosomes_seen.contains(&chrom) {
                    anyhow::bail!(
                        "Input .bam file should be chromosome-sorted. \
                         (Hint: use `samtools sort {bamfile}`)"
                    );
                }
                set_chromosomes_seen.insert(chrom.clone());
                debug!("Marking up chromosome {chrom}");
                currchrom = chrom.clone();
            }

            let cs_key = format!("{chrom}{strand}");
            if !self.annotations_by_chrm_strand.contains_key(&cs_key) {
                continue;
            }

            // SAFETY: tms_flat is not mutated inside this loop body
            let tms: &[TranscriptModel] =
                unsafe { std::slice::from_raw_parts(self.tms_flat.as_ptr(), self.tms_flat.len()) };
            if let Some(iif) = self.feature_indexes.get_mut(&cs_key) {
                iif.mark_overlapping_ivls(&read_obj, tms);
            }
        }

        // Copy is_validated back to annotations and tms_flat
        self.sync_validated_to_annotations();
        Ok(())
    }

    /// Propagate is_validated from feature_indexes back to annotations_by_chrm_strand and tms_flat.
    #[cfg(feature = "bam")]
    fn sync_validated_to_annotations(&mut self) {
        for (cs, fi) in &self.feature_indexes {
            if let Some(tmodels) = self.annotations_by_chrm_strand.get_mut(cs) {
                for ivl in &fi.ivls {
                    if !ivl.is_validated {
                        continue;
                    }
                    if let Some(tm_idx) = ivl.transcript_model_idx {
                        if tm_idx < self.tms_flat.len() {
                            let trid = self.tms_flat[tm_idx].trid.clone();
                            if let Some(tm) = tmodels.get_mut(&trid) {
                                for feat in &mut tm.list_features {
                                    if feat.start == ivl.start && feat.end == ivl.end {
                                        feat.is_validated = true;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        // Rebuild tms_flat from updated annotations
        let mut chromstrand_keys: Vec<String> =
            self.annotations_by_chrm_strand.keys().cloned().collect();
        chromstrand_keys.sort();
        let mut flat: Vec<TranscriptModel> = Vec::new();
        for cs in &chromstrand_keys {
            for tm in self.annotations_by_chrm_strand[cs].values() {
                flat.push(tm.clone());
            }
        }
        self.tms_flat = flat;
    }

    /// Counts spliced, unspliced, and ambiguous molecules.
    /// Processes BAM reads in cell batches and returns `(dict_list_arrays,
    /// cell_bcs_order)` where each entry in `dict_list_arrays` is a layer name
    /// (e.g. `"spliced"`) mapping to a list of per-batch count matrices.
    ///
    /// Python: count — main counting loop
    #[cfg(feature = "bam")]
    pub fn count(
        &mut self,
        bamfile: &str,
        multimap: bool,
        cell_batch_size: usize,
    ) -> anyhow::Result<(HashMap<String, Vec<ndarray::Array2<u32>>>, Vec<String>)> {
        let mut layers: HashMap<String, Vec<ndarray::Array2<u32>>> = self
            .logic
            .layers()
            .iter()
            .map(|name| (name.to_string(), Vec::new()))
            .collect();
        let mut keys = Vec::new();
        self.count_stream(
            bamfile,
            multimap,
            cell_batch_size,
            0,
            usize::MAX,
            |batch, bcs, _| {
                for (name, arr) in batch {
                    layers.get_mut(&name).unwrap().push(arr);
                }
                keys.extend(bcs);
                Ok(())
            },
        )?;
        Ok((layers, keys))
    }

    /// Emit complete raw-barcode groups; `next` is the cursor before lookahead.
    /// The caller must durably commit a batch before returning success.
    #[cfg(feature = "bam")]
    pub fn count_stream(
        &mut self,
        bamfile: &str,
        multimap: bool,
        cell_batch_size: usize,
        start_offset: u64,
        max_batch_bytes: usize,
        mut emit: impl FnMut(
            crate::count_checkpoint::DenseLayers,
            Vec<String>,
            u64,
        ) -> anyhow::Result<()>,
    ) -> anyhow::Result<()> {
        self.count_stream_with_progress(
            bamfile,
            multimap,
            cell_batch_size,
            start_offset,
            max_batch_bytes,
            None,
            emit,
        )
    }

    /// Count like `count_stream`, optionally reporting low-frequency progress.
    #[cfg(feature = "bam")]
    // Keep the existing public `count_stream` callback contract unchanged.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn count_stream_with_progress(
        &mut self,
        bamfile: &str,
        multimap: bool,
        cell_batch_size: usize,
        start_offset: u64,
        max_batch_bytes: usize,
        mut progress: Option<&mut dyn FnMut(CountProgress) -> anyhow::Result<()>>,
        mut emit: impl FnMut(
            crate::count_checkpoint::DenseLayers,
            Vec<String>,
            u64,
        ) -> anyhow::Result<()>,
    ) -> anyhow::Result<()> {
        self.count_stream_with_budget(
            bamfile,
            multimap,
            cell_batch_size,
            start_offset,
            max_batch_bytes,
            || max_batch_bytes,
            progress,
            emit,
        )
    }

    /// Count with a live batch limit sampled between complete raw-barcode groups.
    #[cfg(feature = "bam")]
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn count_stream_with_budget(
        &mut self,
        bamfile: &str,
        multimap: bool,
        cell_batch_size: usize,
        start_offset: u64,
        requested_limit_bytes: usize,
        budget_bytes: impl FnMut() -> usize,
        progress: Option<&mut dyn FnMut(CountProgress) -> anyhow::Result<()>>,
        mut emit: impl FnMut(
            crate::count_checkpoint::DenseLayers,
            Vec<String>,
            u64,
        ) -> anyhow::Result<()>,
    ) -> anyhow::Result<()> {
        self.count_stream_with_diagnostics_with_budget(
            bamfile,
            multimap,
            cell_batch_size,
            start_offset,
            requested_limit_bytes,
            budget_bytes,
            progress,
            |layers, keys, offset, _diagnostics| emit(layers, keys, offset),
        )
        .map(|_| ())
    }

    /// Count and attach bounded scientific accounting to each committed cursor.
    #[cfg(feature = "bam")]
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn count_stream_with_diagnostics_with_budget(
        &mut self,
        bamfile: &str,
        multimap: bool,
        cell_batch_size: usize,
        start_offset: u64,
        requested_limit_bytes: usize,
        mut budget_bytes: impl FnMut() -> usize,
        mut progress: Option<&mut dyn FnMut(CountProgress) -> anyhow::Result<()>>,
        mut emit: impl FnMut(
            crate::count_checkpoint::DenseLayers,
            Vec<String>,
            u64,
            DiagnosticsDelta,
        ) -> anyhow::Result<()>,
    ) -> anyhow::Result<DiagnosticsDelta> {
        self.count_stream_with_threads_and_diagnostics_with_budget(
            bamfile,
            multimap,
            cell_batch_size,
            start_offset,
            requested_limit_bytes,
            1,
            budget_bytes,
            progress,
            |mut parts, offset, diagnostics| {
                anyhow::ensure!(
                    parts.len() == 1,
                    "serial counting returned multiple partitions"
                );
                let (layers, keys) = parts.pop().expect("one count partition");
                emit(layers, keys, offset, diagnostics)
            },
        )
    }

    #[cfg(feature = "bam")]
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn count_stream_with_threads_and_diagnostics_with_budget(
        &mut self,
        bamfile: &str,
        multimap: bool,
        cell_batch_size: usize,
        start_offset: u64,
        requested_limit_bytes: usize,
        count_threads: usize,
        mut budget_bytes: impl FnMut() -> usize,
        mut progress: Option<&mut dyn FnMut(CountProgress) -> anyhow::Result<()>>,
        mut emit: impl FnMut(
            Vec<(crate::count_checkpoint::DenseLayers, Vec<String>)>,
            u64,
            DiagnosticsDelta,
        ) -> anyhow::Result<()>,
    ) -> anyhow::Result<DiagnosticsDelta> {
        anyhow::ensure!(
            cell_batch_size > 0 && requested_limit_bytes > 0 && count_threads > 0,
            "counting limits must be positive"
        );
        let pool_threads = count_threads.min(cell_batch_size);
        let counting_pool = if pool_threads > 1 {
            Some(
                rayon::ThreadPoolBuilder::new()
                    .num_threads(pool_threads)
                    .build()
                    .context("creating barcode counting thread pool")?,
            )
        } else {
            None
        };
        // Reuse or build feature_indexes; reset scanning positions
        if self.feature_indexes.is_empty() {
            self.build_feature_indexes();
        } else {
            for fi in self.feature_indexes.values_mut() {
                fi.reset();
            }
        }

        // Build mask_indexes from mask_ivls
        self.mask_indexes = HashMap::new();
        for (cs, ivls) in &self.mask_ivls_by_chromstrand {
            self.mask_indexes
                .insert(cs.clone(), FeatureIndex::new(ivls.clone()));
        }

        // Log intron validation summary
        let mut n_is_intron = 0usize;
        let mut n_is_intron_valid = 0usize;
        let mut unique_valid: HashSet<(i64, i64)> = HashSet::new();
        for fi in self.feature_indexes.values() {
            for ivl in &fi.ivls {
                if ivl.kind == b'i' {
                    n_is_intron += 1;
                }
                if ivl.is_validated {
                    n_is_intron_valid += 1;
                    unique_valid.insert((ivl.start, ivl.end));
                }
            }
        }
        debug!("Validated {n_is_intron_valid} introns (of which unique intervals {}) out of {n_is_intron} total.",
               unique_valid.len());

        // `cell_batch` holds composite "{sample}|{bc}" cell identities and drives
        // column allocation; `cell_batch_bcs` holds the raw cell barcodes and
        // drives the flush boundary. They are decoupled because the BAM is sorted
        // by cell barcode only: all reads of one barcode are contiguous, but their
        // sample tags are interleaved. Flushing on the raw barcode guarantees every
        // read of a barcode (across all samples) lands in one batch, so a single
        // (sample, barcode) cell is never split across batches — which would
        // corrupt UMI deduplication.
        let mut cell_batch: HashMap<String, usize> = HashMap::new();
        let mut cell_batch_bcs: HashSet<String> = HashSet::new();
        let mut cell_batch_order: Vec<String> = Vec::new();
        let mut cell_batch_group_cell_counts: Vec<usize> = Vec::new();
        let mut cell_batch_diagnostics: Vec<DiagnosticsDelta> = Vec::new();
        let mut reads_to_count: Vec<Read> = Vec::new();
        let mut pending_diagnostics = DiagnosticsDelta::default();
        let mut nth = 0usize;
        let mut no_sample_tag_count = 0usize;
        let mut records_processed = 0u64;
        let mut completed_barcodes = 0u64;
        let mut completed_cells = 0u64;
        let count_started = Instant::now();

        let mut reader = open_bam_threaded(bamfile)?;
        let header = reader
            .read_header()
            .map_err(|e| anyhow::anyhow!("Cannot read BAM header {bamfile}: {e}"))?;
        let mut rec = Record::default();

        let mut batch_memory = BatchMemory::new(requested_limit_bytes, requested_limit_bytes);
        let mut next_record_offset = 0u64;
        let mut exhausted = false;
        if start_offset != 0 {
            noodles_bgzf::io::Seek::seek_to_virtual_position(
                reader.get_mut(),
                noodles_bgzf::VirtualPosition::from(start_offset),
            )?;
        }

        // A batch that does not fit is read again from its first record and closed
        // earlier, so only a barcode that does not fit on its own stops the run.
        let mut batch_start = u64::from(reader.get_ref().virtual_position());
        let mut batch_cap = cell_batch_size;
        let mut rewind = false;
        let fewer_barcodes = |error: anyhow::Error, keep: usize, barcode: &str| {
            anyhow::ensure!(
                keep > 0,
                "{error}. Barcode {barcode:?} does not fit on its own: give --memory a larger value, or run with more free or allocated memory"
            );
            debug!("closing the batch after {keep} barcodes: {error}");
            Ok(keep)
        };

        loop {
            if std::mem::take(&mut rewind) {
                reader = open_bam_threaded(bamfile)?;
                reader.read_header()?;
                noodles_bgzf::io::Seek::seek_to_virtual_position(
                    reader.get_mut(),
                    noodles_bgzf::VirtualPosition::from(batch_start),
                )?;
                exhausted = false;
                pending_diagnostics = DiagnosticsDelta::default();
                cell_batch.clear();
                cell_batch_bcs.clear();
                cell_batch_order.clear();
                cell_batch_group_cell_counts.clear();
                cell_batch_diagnostics.clear();
                batch_memory =
                    BatchMemory::new(requested_limit_bytes, batch_memory.effective_limit);
                reset_read_buffer(&mut reads_to_count, batch_memory.effective_limit);
                for index in self.feature_indexes.values_mut() {
                    index.reset();
                }
                for index in self.mask_indexes.values_mut() {
                    index.reset();
                }
            }
            // Fetch next valid Read
            let r_opt: Option<Read> = if exhausted {
                None
            } else {
                let mut found = None;
                loop {
                    next_record_offset = u64::from(reader.get_ref().virtual_position());
                    match reader.read_record(&mut rec) {
                        Ok(0) => {
                            check_bam_eof(&mut reader, bamfile)?;
                            exhausted = true;
                            break;
                        }
                        Ok(_) => {
                            if let Some(callback) = progress.as_mut() {
                                records_processed = records_processed.saturating_add(1);
                                if records_processed.is_multiple_of(100_000) {
                                    let dense_bytes = self
                                        .geneid2ix
                                        .len()
                                        .saturating_mul(cell_batch.len() + 1)
                                        .saturating_mul(self.logic.layers().len())
                                        .saturating_mul(8);
                                    (**callback)(CountProgress {
                                        records_processed,
                                        completed_barcodes,
                                        completed_cells,
                                        active_barcodes: cell_batch_bcs.len(),
                                        active_cells: cell_batch.len(),
                                        active_records: reads_to_count.len(),
                                        estimated_read_bytes: batch_memory.read_bytes,
                                        estimated_dense_bytes: dense_bytes,
                                        elapsed_seconds: count_started.elapsed().as_secs_f64(),
                                        cursor: next_record_offset,
                                        batch_committed: false,
                                    })?;
                                }
                            }
                        }
                        Err(e) => return Err(anyhow::anyhow!("BAM read error: {e}")),
                    }
                    if rec.flags().is_unmapped() {
                        let sample = diagnostics_sample(self, &rec);
                        pending_diagnostics
                            .input_filtered(sample.as_deref(), InputFilter::Unmapped)?;
                        continue;
                    }
                    if !multimap
                        && rec
                            .data()
                            .get(b"NH")
                            .and_then(|r| r.ok())
                            .map(aux_to_i64)
                            .unwrap_or(1)
                            != 1
                    {
                        let sample = diagnostics_sample(self, &rec);
                        pending_diagnostics
                            .input_filtered(sample.as_deref(), InputFilter::MultimappingDisabled)?;
                        continue;
                    }
                    let bc_res = if self.onefilepercell {
                        Ok(std::path::Path::new(bamfile)
                            .file_name()
                            .and_then(|n| n.to_str())
                            .unwrap_or(bamfile)
                            .to_string())
                    } else {
                        self.normal_cell_barcode_get(&rec)
                    };
                    let umi_res = self.extract_umi(&rec);
                    let (bc, umi) = match (bc_res, umi_res) {
                        (Ok(b), Ok(u)) => (b, u),
                        (Err(e1), _) => {
                            debug!("bc_err: {e1}");
                            let sample = diagnostics_sample(self, &rec);
                            pending_diagnostics.input_filtered(
                                sample.as_deref(),
                                InputFilter::InvalidCellBarcode,
                            )?;
                            continue;
                        }
                        (_, Err(e2)) => {
                            debug!("umi_err: {e2}");
                            let sample = diagnostics_sample(self, &rec);
                            pending_diagnostics
                                .input_filtered(sample.as_deref(), InputFilter::InvalidUmi)?;
                            continue;
                        }
                    };
                    // BD Rhapsody putative cells: `CN` = `T` marks a putative
                    // cell, `x` an invalid cell label or a noise cell. With no
                    // such tag configured this is a no-op.
                    if !self.putative_cell(&rec)? {
                        let sample = diagnostics_sample(self, &rec);
                        pending_diagnostics
                            .input_filtered(sample.as_deref(), InputFilter::NotPutativeCell)?;
                        continue;
                    }
                    // Sample demultiplexing (e.g. BD Rhapsody `ST`). When no
                    // sample tag is configured, or the read lacks it, `sample`
                    // is the empty string and the cell identity collapses to the
                    // barcode alone (single-sample behaviour, unchanged).
                    // When demultiplexing is active, a read with no sample tag has
                    // no defined sample of origin (typically undetermined/multiplet
                    // noise), so it is dropped rather than pooled into a phantom
                    // sample-less cell. With demultiplexing off, `sample` is "".
                    let sample = match &self.sample_tag {
                        Some(tag) => {
                            let sample_tag: [u8; 2] = tag
                                .as_bytes()
                                .try_into()
                                .map_err(|_| anyhow::anyhow!("Sample tag {tag} must be 2 chars"))?;
                            match rec.data().get(&sample_tag).and_then(|r| r.ok()) {
                                Some(aux) => aux_to_string(aux),
                                None => {
                                    no_sample_tag_count += 1;
                                    pending_diagnostics
                                        .input_filtered(None, InputFilter::MissingSampleTag)?;
                                    continue;
                                }
                            }
                        }
                        None => String::new(),
                    };
                    if self.filter_mode && !self.whitelisted(&bc) {
                        let label = if sample.is_empty() {
                            self.sampleid.as_str()
                        } else {
                            sample.as_str()
                        };
                        pending_diagnostics
                            .input_filtered(Some(label), InputFilter::BarcodeNotWhitelisted)?;
                        continue;
                    }
                    let tid = match rec.reference_sequence_id() {
                        Some(Ok(id)) => id,
                        _ => {
                            let label = if sample.is_empty() {
                                self.sampleid.as_str()
                            } else {
                                sample.as_str()
                            };
                            pending_diagnostics
                                .input_filtered(Some(label), InputFilter::MissingReferenceId)?;
                            continue;
                        }
                    };
                    let chrom_bytes: &[u8] = match header.reference_sequences().get_index(tid) {
                        Some((name, _)) => name.as_ref(),
                        None => {
                            let label = if sample.is_empty() {
                                self.sampleid.as_str()
                            } else {
                                sample.as_str()
                            };
                            pending_diagnostics
                                .input_filtered(Some(label), InputFilter::ReferenceNotInHeader)?;
                            continue;
                        }
                    };
                    let chrom = normalize_chrom(std::str::from_utf8(chrom_bytes).unwrap_or(""));
                    let strand = self.transcript_strand(rec.flags());
                    // noodles alignment_start() is 1-based, matching old htslib `pos() + 1`.
                    let pos = match rec.alignment_start() {
                        Some(Ok(p)) => p.get() as i64,
                        _ => {
                            let label = if sample.is_empty() {
                                self.sampleid.as_str()
                            } else {
                                sample.as_str()
                            };
                            pending_diagnostics.input_filtered(
                                Some(label),
                                InputFilter::MissingAlignmentPosition,
                            )?;
                            continue;
                        }
                    };
                    let (segments, ref_skipped, clip5, clip3) = Self::parse_cigar_ops(
                        rec.cigar().iter().filter_map(|op| op.ok()).map(|op| {
                            let l = op.len() as u32;
                            match op.kind() {
                                Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                                    (0u32, l)
                                }
                                Kind::Insertion => (1u32, l),
                                Kind::Deletion => (2u32, l),
                                Kind::Skip => (3u32, l),
                                Kind::SoftClip => (4u32, l),
                                Kind::HardClip => (5u32, l),
                                _ => (255u32, l),
                            }
                        }),
                        pos,
                    );
                    if segments.is_empty() {
                        let label = if sample.is_empty() {
                            self.sampleid.as_str()
                        } else {
                            sample.as_str()
                        };
                        pending_diagnostics
                            .input_filtered(Some(label), InputFilter::EmptyAlignmentSegments)?;
                        continue;
                    }
                    let read_obj = Read::new(
                        bc,
                        umi,
                        sample,
                        chrom,
                        strand,
                        pos,
                        segments,
                        Some(clip5),
                        Some(clip3),
                        ref_skipped,
                    );
                    if read_obj.span() > 3_000_000 {
                        warn!("Trashing read, too long span");
                        let label = if read_obj.sample.is_empty() {
                            self.sampleid.as_str()
                        } else {
                            read_obj.sample.as_str()
                        };
                        pending_diagnostics
                            .input_filtered(Some(label), InputFilter::AlignmentSpanExceeded)?;
                        continue;
                    }
                    found = Some(read_obj);
                    break;
                }
                found
            };

            let raw_barcode_boundary = r_opt
                .as_ref()
                .is_none_or(|read| !cell_batch_bcs.contains(&read.bc));
            if pending_diagnostics.has_observations() {
                let target = cell_batch_diagnostics.len().checked_sub(1);
                if let Some(index) = target {
                    cell_batch_diagnostics[index].merge(&pending_diagnostics)?;
                    pending_diagnostics = DiagnosticsDelta::default();
                } else if r_opt.is_none() {
                    break;
                }
            }
            let mut next_cell_key = r_opt
                .as_ref()
                .map(|read| [&read.sample, "|", &read.bc].concat());
            let mut projected_memory = batch_memory;
            let next_read_bytes = r_opt.as_ref().map(estimated_read_bytes).unwrap_or(0);
            if let Some(read) = &r_opt {
                let new_cell = !cell_batch.contains_key(next_cell_key.as_ref().unwrap());
                let new_raw_barcode = !cell_batch_bcs.contains(&read.bc);
                projected_memory.cell_key_bytes =
                    projected_memory
                        .cell_key_bytes
                        .saturating_add(estimated_cell_key_bytes(
                            next_cell_key.as_ref().unwrap().len(),
                        ));
                if new_raw_barcode {
                    projected_memory.cell_key_bytes = projected_memory
                        .cell_key_bytes
                        .saturating_add(estimated_cell_key_bytes(read.bc.len()).saturating_mul(2));
                }
                projected_memory.read_bytes =
                    projected_memory.read_bytes.saturating_add(next_read_bytes);
                projected_memory.dense_bytes = estimated_dense_bytes(
                    self.geneid2ix.len(),
                    cell_batch.len().saturating_add(usize::from(new_cell)),
                    self.logic.layers().len(),
                );
                projected_memory.checkpoint_bytes = estimated_checkpoint_bytes(
                    projected_memory.cell_key_bytes,
                    cell_batch.len().saturating_add(usize::from(new_cell)),
                    self.logic.layers().len(),
                );
            }

            if raw_barcode_boundary && (!cell_batch_bcs.is_empty() || r_opt.is_some()) {
                // Live RSS already includes the read/key buffers held by this batch.
                let effective_limit = budget_bytes()
                    .saturating_add(batch_memory.already_allocated_bytes())
                    .min(requested_limit_bytes);
                anyhow::ensure!(
                    effective_limit > 0,
                    "count memory budget exhausted: component=resource_budget requested_limit_bytes={requested_limit_bytes} effective_limit_bytes=0; checkpoints retained"
                );
                batch_memory.effective_limit = effective_limit;
                projected_memory.effective_limit = effective_limit;
                if !cell_batch_bcs.is_empty() {
                    if let Err(error) = batch_memory.check("current_batch") {
                        let keep = cell_batch_bcs.len() - 1;
                        batch_cap = fewer_barcodes(error, keep, &cell_batch_order[0])?;
                        rewind = true;
                        continue;
                    }
                }
            }

            // Leave room for evidence and serialization while keeping each raw barcode whole.
            let flush = match &r_opt {
                None => !cell_batch_bcs.is_empty(),
                Some(_) => {
                    raw_barcode_boundary
                        && !cell_batch_bcs.is_empty()
                        && (cell_batch_bcs.len() >= batch_cap
                            || projected_memory.estimated_bytes()
                                >= batch_memory.effective_limit / 2)
                }
            };

            if flush {
                nth += 1;
                let batch_raw_barcodes = cell_batch_bcs.len();
                let batch_records = reads_to_count.len();
                let mut flush_memory = batch_memory;
                if r_opt.is_some() {
                    flush_memory.read_bytes =
                        flush_memory.read_bytes.saturating_add(next_read_bytes);
                    flush_memory.cell_key_bytes =
                        flush_memory
                            .cell_key_bytes
                            .saturating_add(estimated_cell_key_bytes(
                                next_cell_key.as_ref().unwrap().len(),
                            ));
                }
                if let Err(error) = flush_memory.check("read_buffer") {
                    let keep = batch_raw_barcodes - 1;
                    batch_cap = fewer_barcodes(error, keep, &cell_batch_order[0])?;
                    rewind = true;
                    continue;
                }
                let batch_read_bytes = flush_memory.read_bytes;
                let batch_dense_bytes = batch_memory.dense_bytes;
                let effective_limit = batch_memory.effective_limit;
                debug!(
                    "Counting for batch {nth}, containing {} cells and {} reads",
                    cell_batch.len(),
                    reads_to_count.len()
                );

                let mut indexed_cells: Vec<_> = cell_batch
                    .drain()
                    .map(|(cell, index)| (index, cell))
                    .collect();
                indexed_cells.sort_unstable_by_key(|(index, _)| *index);
                let cell_order: Vec<_> = indexed_cells
                    .into_iter()
                    .enumerate()
                    .map(|(index, (observed, cell))| {
                        anyhow::ensure!(
                            index == observed,
                            "cell insertion order is not contiguous"
                        );
                        Ok(cell)
                    })
                    .collect::<anyhow::Result<_>>()?;

                let mut counted = self.count_cell_batch_partitions(
                    counting_pool.as_ref(),
                    &cell_batch_order,
                    &cell_batch_group_cell_counts,
                    &cell_order,
                    &mut reads_to_count,
                    flush_memory,
                    &cell_batch_diagnostics,
                );
                // Workers split the evidence budget: retry with all of it, so batches
                // (and with them the output) are the same as with one thread.
                if self.retry_one_worker
                    && counting_pool.is_some()
                    && matches!(&counted, Err(e) if e.to_string().contains("component=molecule_evidence"))
                {
                    counted = self.count_cell_batch_partitions(
                        None,
                        &cell_batch_order,
                        &cell_batch_group_cell_counts,
                        &cell_order,
                        &mut reads_to_count,
                        flush_memory,
                        &cell_batch_diagnostics,
                    );
                }
                match counted {
                    Ok((parts, batch_diagnostics)) => {
                        if !self.filter_mode {
                            warn!("The barcode selection mode is off, no cell events will be identified by <80 counts");
                        }
                        let emitted_cells = parts.iter().map(|(_, cells)| cells.len()).sum();
                        emit(parts, next_record_offset, batch_diagnostics)?;
                        completed_barcodes =
                            completed_barcodes.saturating_add(batch_raw_barcodes as u64);
                        completed_cells = completed_cells.saturating_add(emitted_cells as u64);
                        if let Some(callback) = progress.as_mut() {
                            (**callback)(CountProgress {
                                records_processed,
                                completed_barcodes,
                                completed_cells,
                                active_barcodes: batch_raw_barcodes,
                                active_cells: emitted_cells,
                                active_records: batch_records,
                                estimated_read_bytes: batch_read_bytes,
                                estimated_dense_bytes: batch_dense_bytes,
                                elapsed_seconds: count_started.elapsed().as_secs_f64(),
                                cursor: next_record_offset,
                                batch_committed: true,
                            })?;
                        }
                    }
                    Err(error) if error.to_string().contains("count memory budget exceeded") => {
                        let keep = batch_raw_barcodes / 2;
                        batch_cap = fewer_barcodes(error, keep, &cell_batch_order[0])?;
                        rewind = true;
                        continue;
                    }
                    Err(error) => return Err(error),
                }
                cell_batch.clear();
                cell_batch_bcs.clear();
                cell_batch_order.clear();
                cell_batch_group_cell_counts.clear();
                cell_batch_diagnostics.clear();
                batch_start = next_record_offset;
                batch_cap = cell_batch_size;
                batch_memory = BatchMemory::new(requested_limit_bytes, effective_limit);
                reset_read_buffer(&mut reads_to_count, effective_limit);
                for fi in self.feature_indexes.values_mut() {
                    fi.reset();
                }
                for mi in self.mask_indexes.values_mut() {
                    mi.reset();
                }
            }

            match r_opt {
                Some(r) => {
                    let cell_key = next_cell_key.take().unwrap();
                    let new_cell = !cell_batch.contains_key(&cell_key);
                    if new_cell {
                        batch_memory.cell_key_bytes =
                            batch_memory
                                .cell_key_bytes
                                .saturating_add(estimated_cell_key_bytes(
                                    r.sample.len().saturating_add(1).saturating_add(r.bc.len()),
                                ));
                    }
                    if !cell_batch_bcs.contains(&r.bc) {
                        batch_memory.cell_key_bytes = batch_memory
                            .cell_key_bytes
                            .saturating_add(estimated_cell_key_bytes(r.bc.len()).saturating_mul(2));
                    }
                    batch_memory.dense_bytes = estimated_dense_bytes(
                        self.geneid2ix.len(),
                        cell_batch.len().saturating_add(usize::from(new_cell)),
                        self.logic.layers().len(),
                    );
                    batch_memory.checkpoint_bytes = estimated_checkpoint_bytes(
                        batch_memory.cell_key_bytes,
                        cell_batch.len().saturating_add(usize::from(new_cell)),
                        self.logic.layers().len(),
                    );
                    let over = batch_memory
                        .check("cell_keys_and_dense_scratch")
                        .and_then(|()| {
                            batch_memory.read_bytes = batch_memory
                                .read_bytes
                                .saturating_add(estimated_read_bytes(&r));
                            batch_memory.check("read_buffer")
                        });
                    if let Err(error) = over {
                        let earlier =
                            cell_batch_bcs.len() - usize::from(cell_batch_bcs.contains(&r.bc));
                        batch_cap = fewer_barcodes(error, earlier, &r.bc)?;
                        rewind = true;
                        continue;
                    }
                    if cell_batch_bcs.insert(r.bc.clone()) {
                        cell_batch_order.push(r.bc.clone());
                        cell_batch_group_cell_counts.push(0);
                        cell_batch_diagnostics.push(DiagnosticsDelta::default());
                        if pending_diagnostics.has_observations() {
                            let last = cell_batch_diagnostics.last_mut().unwrap();
                            last.merge(&pending_diagnostics)?;
                            pending_diagnostics = DiagnosticsDelta::default();
                        }
                    }
                    let sample = if r.sample.is_empty() {
                        self.sampleid.as_str()
                    } else {
                        r.sample.as_str()
                    };
                    cell_batch_diagnostics
                        .last_mut()
                        .context("missing diagnostics for raw barcode")?
                        .usable_alignment(Some(sample))?;
                    if new_cell {
                        cell_batch.insert(cell_key, cell_batch.len());
                        let group_cells = cell_batch_group_cell_counts
                            .last_mut()
                            .context("missing cell count for raw barcode")?;
                        *group_cells = group_cells.saturating_add(1);
                    }
                    reads_to_count.push(r);
                }
                None => break,
            }
        }

        if self.sample_tag.is_some() {
            debug!("{no_sample_tag_count} reads dropped: missing sample tag");
        }
        debug!("Counting done!");
        Ok(pending_diagnostics)
    }

    #[cfg(feature = "bam")]
    fn filter_output_cells(
        &self,
        layers: &mut HashMap<String, ndarray::Array2<u32>>,
        cells: &mut Vec<String>,
        diagnostics: &mut DiagnosticsDelta,
    ) -> anyhow::Result<()> {
        if self.filter_mode {
            return Ok(());
        }
        let threshold = self.min_molecules;
        if threshold == 0 {
            return Ok(());
        }
        let spliced = layers
            .get("spliced")
            .map(|array| array.sum_axis(ndarray::Axis(0)));
        let unspliced = layers
            .get("unspliced")
            .map(|array| array.sum_axis(ndarray::Axis(0)));
        let totals: ndarray::Array1<u32> = match (spliced, unspliced) {
            (Some(s), Some(u)) => s + u,
            (Some(s), None) => s,
            (None, Some(u)) => u,
            (None, None) => ndarray::Array1::zeros(cells.len()),
        };
        // A cell passes when it exceeds the threshold, so `--min-molecules 0`
        // keeps every cell and the boundary value itself is excluded.
        let keep: Vec<bool> = totals.iter().map(|&value| value > threshold).collect();
        let n_kept = keep.iter().filter(|&&value| value).count();
        debug!(
            "{} of {} barcodes pass >{threshold} count threshold",
            n_kept,
            cells.len()
        );
        for (column, keep_cell) in keep.iter().enumerate() {
            if *keep_cell {
                continue;
            }
            let sample = cells[column]
                .split_once('|')
                .map(|(sample, _)| sample)
                .unwrap_or("");
            let sample = if sample.is_empty() {
                self.sampleid.as_str()
            } else {
                sample
            };
            let mut layer_counts = [0u64; 4];
            for (name, array) in layers.iter() {
                let slot = match name.as_str() {
                    "spliced" => Some(0),
                    "unspliced" => Some(1),
                    "ambiguous" => Some(2),
                    "spanning" => Some(3),
                    _ => None,
                };
                if let Some(slot) = slot {
                    layer_counts[slot] =
                        array.column(column).iter().try_fold(0u64, |sum, &value| {
                            sum.checked_add(u64::from(value))
                                .context("filtered cell count overflow")
                        })?;
                }
            }
            diagnostics.cell_filtered(Some(sample), layer_counts)?;
        }
        *cells = std::mem::take(cells)
            .into_iter()
            .enumerate()
            .filter_map(|(index, cell)| keep[index].then_some(cell))
            .collect();
        for array in layers.values_mut() {
            let indices: Vec<usize> = keep
                .iter()
                .enumerate()
                .filter_map(|(index, &value)| value.then_some(index))
                .collect();
            *array = array.select(ndarray::Axis(1), &indices);
        }
        Ok(())
    }

    #[cfg(feature = "bam")]
    #[allow(clippy::too_many_arguments)]
    fn count_cell_batch_partitions(
        &self,
        thread_pool: Option<&rayon::ThreadPool>,
        barcode_order: &[String],
        group_cell_counts: &[usize],
        cell_order: &[String],
        reads: &mut [Read],
        memory: BatchMemory,
        group_diagnostics: &[DiagnosticsDelta],
    ) -> anyhow::Result<(
        Vec<(crate::count_checkpoint::DenseLayers, Vec<String>)>,
        DiagnosticsDelta,
    )> {
        anyhow::ensure!(
            barcode_order.len() == group_cell_counts.len()
                && barcode_order.len() == group_diagnostics.len(),
            "raw-barcode partition metadata mismatch"
        );

        let mut groups = Vec::with_capacity(barcode_order.len());
        let (mut read_start, mut cell_start) = (0usize, 0usize);
        for (index, barcode) in barcode_order.iter().enumerate() {
            let start = read_start;
            while read_start < reads.len() && reads[read_start].bc == *barcode {
                read_start += 1;
            }
            anyhow::ensure!(
                start < read_start,
                "missing reads for raw barcode {barcode:?}"
            );
            let cell_end = cell_start.saturating_add(group_cell_counts[index]);
            groups.push((start, read_start, cell_start, cell_end));
            cell_start = cell_end;
        }
        anyhow::ensure!(
            read_start == reads.len() && cell_start == cell_order.len(),
            "raw-barcode groups differ from buffered reads or cell keys"
        );

        let worker_count = barcode_order.len().min(
            thread_pool
                .map(rayon::ThreadPool::current_num_threads)
                .unwrap_or(1),
        );
        anyhow::ensure!(worker_count > 0, "cannot count an empty barcode batch");

        let mut tasks = Vec::with_capacity(worker_count);
        let mut group_start = 0usize;
        let mut remaining_reads = reads.len();
        for worker in 0..worker_count {
            let workers_left = worker_count - worker;
            let max_end = groups.len() - (workers_left - 1);
            let target_reads = remaining_reads.div_ceil(workers_left);
            let mut group_end = group_start;
            let mut partition_reads = 0usize;
            while group_end < max_end
                && (group_end == group_start || partition_reads < target_reads)
            {
                partition_reads =
                    partition_reads.saturating_add(groups[group_end].1 - groups[group_end].0);
                group_end += 1;
            }
            let read_range = (groups[group_start].0, groups[group_end - 1].1);
            let cell_range = (groups[group_start].2, groups[group_end - 1].3);
            let cells = &cell_order[cell_range.0..cell_range.1];
            let cell_key_bytes = cells
                .iter()
                .fold(0usize, |sum, key| {
                    sum.saturating_add(estimated_cell_key_bytes(key.len()))
                })
                .saturating_add(barcode_order[group_start..group_end].iter().fold(
                    0usize,
                    |sum, barcode| {
                        sum.saturating_add(
                            estimated_cell_key_bytes(barcode.len()).saturating_mul(2),
                        )
                    },
                ));
            let checkpoint_overhead = 64 * 1024usize
                + self
                    .logic
                    .layers()
                    .len()
                    .saturating_mul(2 * std::mem::size_of::<u64>());
            let checkpoint_bytes = cell_key_bytes
                .saturating_add(cells.len().saturating_mul(std::mem::size_of::<String>()))
                .saturating_add(checkpoint_overhead / worker_count)
                .saturating_add(usize::from(worker < checkpoint_overhead % worker_count));
            let mut diagnostics = DiagnosticsDelta::default();
            for group in &group_diagnostics[group_start..group_end] {
                diagnostics.merge(group)?;
            }
            let worker_memory = BatchMemory {
                requested_limit: memory.requested_limit,
                effective_limit: 0,
                read_bytes: 0,
                evidence_bytes: 0,
                dense_bytes: estimated_dense_bytes(
                    self.geneid2ix.len(),
                    cells.len(),
                    self.logic.layers().len(),
                ),
                cell_key_bytes,
                checkpoint_bytes,
            };
            tasks.push((read_range, cell_range, worker_memory, diagnostics));
            remaining_reads = remaining_reads.saturating_sub(partition_reads);
            group_start = group_end;
        }

        let fixed_bytes = tasks
            .iter()
            .fold(memory.read_bytes, |sum, (_, _, worker, _)| {
                sum.saturating_add(worker.dense_bytes)
                    .saturating_add(worker.cell_key_bytes)
                    .saturating_add(worker.checkpoint_bytes)
            });
        anyhow::ensure!(
            fixed_bytes <= memory.effective_limit,
            "count memory budget exceeded: component=parallel_partition_buffers estimated_bytes={fixed_bytes} effective_limit_bytes={}; checkpoints retained",
            memory.effective_limit
        );
        // Evidence is held one barcode at a time, so each worker's share follows its
        // largest barcode: a heavy cell then does not overflow an equal split.
        let largest = |&(start, end): &(usize, usize)| {
            groups
                .iter()
                .filter(|group| group.0 >= start && group.1 <= end)
                .map(|group| group.1 - group.0)
                .max()
                .unwrap_or(1) as u128
        };
        let weights: Vec<u128> = tasks.iter().map(|task| largest(&task.0)).collect();
        let total: u128 = weights.iter().sum();
        let evidence = (memory.effective_limit - fixed_bytes) as u128;
        for ((_, _, worker, _), weight) in tasks.iter_mut().zip(weights) {
            worker.effective_limit = worker
                .dense_bytes
                .saturating_add(worker.cell_key_bytes)
                .saturating_add(worker.checkpoint_bytes)
                .saturating_add((evidence * weight / total) as usize);
        }

        let mut read_chunks = Vec::with_capacity(worker_count);
        let mut remaining = &mut reads[..];
        for (read_range, _, _, _) in &tasks {
            let length = read_range.1 - read_range.0;
            let (chunk, tail) = remaining.split_at_mut(length);
            read_chunks.push(chunk);
            remaining = tail;
        }
        anyhow::ensure!(remaining.is_empty(), "parallel read partition mismatch");

        let count_partition = |reads: &mut [Read],
                               task: (
            (usize, usize),
            (usize, usize),
            BatchMemory,
            DiagnosticsDelta,
        )|
         -> anyhow::Result<(
            crate::count_checkpoint::DenseLayers,
            Vec<String>,
            DiagnosticsDelta,
        )> {
            let (_, cell_range, memory, mut diagnostics) = task;
            let (mut layers, mut cells) = self.count_cell_batch_inner(
                &cell_order[cell_range.0..cell_range.1],
                reads,
                memory,
                &mut diagnostics,
            )?;
            self.filter_output_cells(&mut layers, &mut cells, &mut diagnostics)?;
            Ok((layers, cells, diagnostics))
        };
        let outputs: Vec<_> = match thread_pool {
            Some(pool) => pool.install(|| {
                read_chunks
                    .into_par_iter()
                    .zip(tasks.into_par_iter())
                    .map(|(reads, task)| count_partition(reads, task))
                    .collect::<anyhow::Result<Vec<_>>>()
            })?,
            None => read_chunks
                .into_iter()
                .zip(tasks)
                .map(|(reads, task)| count_partition(reads, task))
                .collect::<anyhow::Result<Vec<_>>>()?,
        };

        let mut diagnostics = DiagnosticsDelta::default();
        let mut parts = Vec::with_capacity(outputs.len());
        for (layers, cells, worker_diagnostics) in outputs {
            diagnostics.merge(&worker_diagnostics)?;
            parts.push((layers, cells));
        }
        Ok((parts, diagnostics))
    }

    /// Counts one raw barcode at a time: molecules never span raw barcodes, so
    /// molecule evidence is held for only one of them, however large the batch.
    #[cfg(feature = "bam")]
    fn count_cell_batch_inner(
        &self,
        cell_order: &[String],
        reads_to_count: &mut [Read],
        memory: BatchMemory,
        diagnostics: &mut DiagnosticsDelta,
    ) -> anyhow::Result<(HashMap<String, ndarray::Array2<u32>>, Vec<String>)> {
        memory.check("dense_scratch_checkpoint_conversion")?;
        let shape = (self.geneid2ix.len(), cell_order.len());
        let mut layers: HashMap<String, ndarray::Array2<u32>> = self
            .logic
            .layers()
            .iter()
            // column-major: consumers walk one cell (column) at a time
            .map(|name| (name.to_string(), ndarray::Array2::zeros(shape.f())))
            .collect();
        let bc2idx: HashMap<&str, usize> = cell_order
            .iter()
            .enumerate()
            .map(|(i, cell)| (cell.as_str(), i))
            .collect();

        let (mut molecules, mut failures) = (0usize, 0usize);
        for reads in reads_to_count.chunk_by_mut(|a, b| a.bc == b.bc) {
            let collect = if !self.logic.stranded() {
                Self::count_cell_batch_non_stranded_inner
            } else if self.logic.accept_discordant() {
                Self::count_cell_batch_stranded_discordant_inner
            } else {
                Self::count_cell_batch_stranded_inner
            };
            let molitems = collect(
                self,
                reads,
                memory,
                diagnostics,
                &mut IndexCursors::default(),
            )?;
            molecules += molitems.len();
            failures += self.count_molecules(molitems, &bc2idx, &mut layers, diagnostics)?;
        }
        debug!("logic.count results: molecules={molecules} failures={failures}");
        if molecules > 0 && failures > molecules / 4 {
            warn!(
                "More than 25% ({:.1}%) of molitems trashed",
                100.0 * failures as f64 / molecules as f64
            );
        }
        Ok((layers, cell_order.to_vec()))
    }

    /// Python: _count_cell_batch_stranded
    #[cfg(feature = "bam")]
    fn count_cell_batch_stranded_inner<'a>(
        &'a self,
        reads_to_count: &mut [Read],
        mut memory: BatchMemory,
        diagnostics: &mut DiagnosticsDelta,
        cursors: &mut IndexCursors<'a>,
    ) -> anyhow::Result<HashMap<String, CompactMolitem>> {
        let mut molitems: HashMap<String, CompactMolitem> = HashMap::new();
        let mut umi_genes = self.experimental_gene_umi.then(UmiGenes::new);
        // sort references: moving whole `Read`s is a visible cost
        let mut sorted: Vec<&Read> = reads_to_count.iter().collect();
        sorted.sort_by(|a, b| (&a.chrom, a.start(), a.end()).cmp(&(&b.chrom, b.start(), b.end())));
        let mut repeats_reads_count = 0usize;
        let mut no_key_count = 0usize;
        let mut no_overlap_count = 0usize;
        let mut mapped_count = 0usize;
        let mut cs_key = String::new();
        for r in sorted {
            let sample = if r.sample.is_empty() {
                self.sampleid.as_str()
            } else {
                r.sample.as_str()
            };
            cs_key.clear();
            cs_key.push_str(&r.chrom);
            cs_key.push(r.strand);
            let mask_enclosed = has_enclosing_mask(&self.mask_indexes, cursors, &cs_key, r);
            if mask_enclosed {
                repeats_reads_count += 1;
                diagnostics.alignment_filtered(Some(sample), AlignmentFilter::RepeatMasked)?;
                continue;
            }
            if !self.feature_indexes.contains_key(&cs_key) {
                no_key_count += 1;
                diagnostics
                    .alignment_filtered(Some(sample), AlignmentFilter::AnnotationIndexMissing)?;
                continue;
            }
            let mappings_record = find_feature_overlaps(&self.feature_indexes, cursors, &cs_key, r);
            if !mappings_record.is_empty() {
                diagnostics.mapped_alignment(Some(sample))?;
                let bcumi = [&r.sample, "|", &r.bc, "$", &r.umi].concat();
                self.add_read(
                    &mut molitems,
                    &mut umi_genes,
                    bcumi,
                    mappings_record,
                    &mut memory,
                )?;
                mapped_count += 1;
            } else {
                no_overlap_count += 1;
                diagnostics.alignment_filtered(Some(sample), AlignmentFilter::NoFeatureOverlap)?;
            }
        }
        trace!(
            "batch: {repeats_reads_count} repeat-masked, {no_key_count} no-key, \
                {no_overlap_count} no-overlap, {mapped_count} mapped"
        );
        Ok(molitems)
    }

    /// Python: _count_cell_batch_stranded_discordant
    #[cfg(feature = "bam")]
    fn count_cell_batch_stranded_discordant_inner<'a>(
        &'a self,
        reads_to_count: &mut [Read],
        mut memory: BatchMemory,
        diagnostics: &mut DiagnosticsDelta,
        cursors: &mut IndexCursors<'a>,
    ) -> anyhow::Result<HashMap<String, CompactMolitem>> {
        let mut molitems: HashMap<String, CompactMolitem> = HashMap::new();
        let mut umi_genes = self.experimental_gene_umi.then(UmiGenes::new);
        // sort references: moving whole `Read`s is a visible cost
        let mut sorted: Vec<&Read> = reads_to_count.iter().collect();
        sorted.sort_by(|a, b| (&a.chrom, a.start(), a.end()).cmp(&(&b.chrom, b.start(), b.end())));
        let mut repeats_reads_count = 0usize;
        for r in sorted {
            let sample = if r.sample.is_empty() {
                self.sampleid.as_str()
            } else {
                r.sample.as_str()
            };
            let cs_key = format!("{}{}", r.chrom, r.strand);
            let cs_rev_key = format!("{}{}", r.chrom, reverse_strand(r.strand));
            let mask_enclosed = has_enclosing_mask(&self.mask_indexes, cursors, &cs_key, r);
            let mappings_record = if mask_enclosed {
                repeats_reads_count += 1;
                let rev_mask = has_enclosing_mask(&self.mask_indexes, cursors, &cs_rev_key, r);
                if rev_mask {
                    diagnostics.alignment_filtered(Some(sample), AlignmentFilter::RepeatMasked)?;
                    continue;
                }
                find_feature_overlaps(&self.feature_indexes, cursors, &cs_rev_key, r)
            } else {
                find_feature_overlaps(&self.feature_indexes, cursors, &cs_key, r)
            };
            if mappings_record.is_empty() {
                if mask_enclosed {
                    diagnostics.alignment_filtered(Some(sample), AlignmentFilter::RepeatMasked)?;
                } else {
                    diagnostics.alignment_filtered(
                        Some(sample),
                        if !self.feature_indexes.contains_key(&cs_key) {
                            AlignmentFilter::AnnotationIndexMissing
                        } else {
                            AlignmentFilter::NoFeatureOverlap
                        },
                    )?;
                }
            } else {
                diagnostics.mapped_alignment(Some(sample))?;
            }
            if !mappings_record.is_empty() {
                let bcumi = [&r.sample, "|", &r.bc, "$", &r.umi].concat();
                self.add_read(
                    &mut molitems,
                    &mut umi_genes,
                    bcumi,
                    mappings_record,
                    &mut memory,
                )?;
            }
        }
        trace!("{repeats_reads_count} reads not considered because fully enclosed in repeat masked regions");
        Ok(molitems)
    }

    /// Python: _count_cell_batch_non_stranded
    #[cfg(feature = "bam")]
    fn count_cell_batch_non_stranded_inner<'a>(
        &'a self,
        reads_to_count: &mut [Read],
        mut memory: BatchMemory,
        diagnostics: &mut DiagnosticsDelta,
        cursors: &mut IndexCursors<'a>,
    ) -> anyhow::Result<HashMap<String, CompactMolitem>> {
        let mut molitems: HashMap<String, CompactMolitem> = HashMap::new();
        // sort references: moving whole `Read`s is a visible cost
        let mut sorted: Vec<&Read> = reads_to_count.iter().collect();
        sorted.sort_by(|a, b| (&a.chrom, a.start(), a.end()).cmp(&(&b.chrom, b.start(), b.end())));
        let mut repeats_reads_count = 0usize;
        for r in sorted {
            let sample = if r.sample.is_empty() {
                self.sampleid.as_str()
            } else {
                r.sample.as_str()
            };
            let cs_key = format!("{}{}", r.chrom, r.strand);
            let cs_rev_key = format!("{}{}", r.chrom, reverse_strand(r.strand));
            let mask_fwd = has_enclosing_mask(&self.mask_indexes, cursors, &cs_key, r);
            let mask_rev = has_enclosing_mask(&self.mask_indexes, cursors, &cs_rev_key, r);
            if mask_fwd || mask_rev {
                repeats_reads_count += 1;
                diagnostics.alignment_filtered(Some(sample), AlignmentFilter::RepeatMasked)?;
                continue;
            }
            let mappings_record = find_feature_overlaps(&self.feature_indexes, cursors, &cs_key, r);
            let has_forward_mapping = !mappings_record.is_empty();
            if !mappings_record.is_empty() {
                let bcumi = [&r.sample, "|", &r.bc, "$", &r.umi].concat();
                add_evidence(&mut molitems, bcumi, mappings_record, &mut memory)?;
            }
            let mappings_record_r =
                find_feature_overlaps(&self.feature_indexes, cursors, &cs_rev_key, r);
            let has_mapping = has_forward_mapping || !mappings_record_r.is_empty();
            if !has_mapping {
                let has_index = self.feature_indexes.contains_key(&cs_key)
                    || self.feature_indexes.contains_key(&cs_rev_key);
                diagnostics.alignment_filtered(
                    Some(sample),
                    if has_index {
                        AlignmentFilter::NoFeatureOverlap
                    } else {
                        AlignmentFilter::AnnotationIndexMissing
                    },
                )?;
            } else {
                diagnostics.mapped_alignment(Some(sample))?;
            }
            if !mappings_record_r.is_empty() {
                let bcumi = [&r.sample, "|", &r.bc, "$", &r.umi].concat();
                add_evidence(&mut molitems, bcumi, mappings_record_r, &mut memory)?;
            }
        }
        trace!("{repeats_reads_count} reads in repeat masked regions");
        Ok(molitems)
    }

    /// Adds a read to its molecule. With `umi_genes`, the reads of one cell and UMI
    /// form one molecule per set of overlapping compatible genes; a read compatible
    /// with genes of two molecules joins them into one with no common transcript.
    #[cfg(feature = "bam")]
    fn add_read(
        &self,
        molitems: &mut HashMap<String, CompactMolitem>,
        umi_genes: &mut Option<UmiGenes>,
        bcumi: String,
        mapping: Vec<CompactSegmentMatch>,
        memory: &mut BatchMemory,
    ) -> anyhow::Result<()> {
        let Some(umi_genes) = umi_genes else {
            return add_evidence(molitems, bcumi, mapping, memory);
        };
        let mut genes: Vec<usize> = mapping
            .iter()
            .filter_map(|m| m.feature.transcript_model_idx)
            .filter_map(|i| self.geneid2ix.get(&self.tms_flat[i].geneid).copied())
            .collect();
        genes.sort_unstable();
        genes.dedup();
        let Some(&first) = genes.first() else {
            return Ok(());
        };
        if !umi_genes.contains_key(&bcumi) {
            memory.charge(std::mem::size_of::<(String, Vec<GeneMolecule>)>() + bcumi.len());
        }
        let molecules = umi_genes.entry(bcumi.clone()).or_default();
        let mut overlapping = molecules
            .iter()
            .enumerate()
            .filter(|(_, (held, _))| held.iter().any(|g| genes.binary_search(g).is_ok()))
            .map(|(i, _)| i)
            .collect::<Vec<_>>();
        let Some(keep) = (!overlapping.is_empty()).then(|| overlapping.remove(0)) else {
            // Molecules hold disjoint genes, so a new one's first gene is a unique name.
            let name = format!("{bcumi}${first}");
            memory.charge(std::mem::size_of::<GeneMolecule>() + name.len() + 8 * genes.len());
            molecules.push((genes, name.clone()));
            return add_evidence(molitems, name, mapping, memory);
        };
        let joined = !overlapping.is_empty();
        for i in overlapping.into_iter().rev() {
            let (held, name) = molecules.remove(i);
            genes.extend(held);
            molitems.remove(&name);
        }
        let (held, name) = &mut molecules[keep];
        let before = held.len();
        held.append(&mut genes);
        held.sort_unstable();
        held.dedup();
        memory.charge(8 * held.len().saturating_sub(before));
        if joined {
            // The joined molecules had no transcript in common.
            if let Some(molecule) = molitems.get_mut(name) {
                molecule.reject();
            }
        }
        add_evidence(molitems, name.clone(), mapping, memory)
    }

    /// Adds one raw barcode's molecules to the batch columns; returns the rejected count.
    #[cfg(feature = "bam")]
    fn count_molecules(
        &self,
        molitems: HashMap<String, CompactMolitem>,
        bc2idx: &HashMap<&str, usize>,
        dict_layers_columns: &mut HashMap<String, ndarray::Array2<u32>>,
        diagnostics: &mut DiagnosticsDelta,
    ) -> anyhow::Result<usize> {
        let mut failures = 0usize;
        for (bcumi, molitem) in molitems {
            let bc = bcumi.split('$').next().unwrap_or("");
            let sample = bc.split_once('|').map(|(sample, _)| sample).unwrap_or("");
            let sample = if sample.is_empty() {
                self.sampleid.as_str()
            } else {
                sample
            };
            diagnostics.candidate_molecule(Some(sample))?;
            if let Some(&bcidx) = bc2idx.get(bc) {
                let molitem = molitem.materialize();
                let mut observed = None;
                self.logic.count_with_diagnostics(
                    &molitem,
                    bcidx,
                    dict_layers_columns,
                    &self.geneid2ix,
                    &self.tms_flat,
                    &mut observed,
                );
                let outcome = match observed {
                    Some((name, true)) => CountLayer::from_name(name)
                        .map(ClassificationOutcome::Accepted)
                        .unwrap_or(ClassificationOutcome::Unobserved),
                    Some((name, false)) => ClassificationRejection::from_name(name)
                        .map(ClassificationOutcome::Rejected)
                        .unwrap_or(ClassificationOutcome::Unobserved),
                    None => ClassificationOutcome::Unobserved,
                };
                if matches!(outcome, ClassificationOutcome::Rejected(_)) {
                    failures += 1;
                }
                diagnostics.classification(Some(sample), outcome)?;
            } else {
                diagnostics.classification(
                    Some(sample),
                    ClassificationOutcome::Rejected(ClassificationRejection::CellIdentityMissing),
                )?;
            }
        }
        Ok(failures)
    }

    /// What counting reads from the sorted BAM besides position, flags and
    /// CIGAR: everything else is left out of the copy.
    #[cfg(feature = "bam")]
    pub(crate) fn sorted_fields(&self) -> Vec<String> {
        let mut fields = vec![
            self.cellbarcode_str.clone(),
            self.umibarcode_str.clone(),
            "NH".to_string(),
        ];
        fields.extend(self.sample_tag.clone());
        fields.extend(self.putative_cell_tag.clone());
        match self.umi_extension {
            UmiExtension::Gene => fields.push("GX".to_string()),
            UmiExtension::Nbp(_) => fields.push("SEQ".to_string()),
            _ => {}
        }
        fields
    }

    /// UMI extraction dispatch
    #[cfg(feature = "bam")]
    fn extract_umi(&self, rec: &Record) -> anyhow::Result<String> {
        match &self.umi_extension {
            UmiExtension::No => self.no_extension(rec),
            UmiExtension::Chr => self.extension_chr(rec),
            UmiExtension::Gene => self.extension_gene(rec),
            UmiExtension::Nbp(n) => self.extension_nbp(rec, *n),
            UmiExtension::WithoutUmi => self.placeholder_umi(rec),
        }
    }
}

// ─── Utility functions ────────────────────────────────────────────────────────

/// BAM reader that inflates BGZF blocks on worker threads, off the parsing thread.
#[cfg(feature = "bam")]
fn open_bam_threaded(
    path: &str,
) -> anyhow::Result<bam::io::Reader<noodles_bgzf::io::MultithreadedReader<std::fs::File>>> {
    let file =
        std::fs::File::open(path).map_err(|e| anyhow::anyhow!("Cannot open BAM {path}: {e}"))?;
    // shortcut: at most 4 inflate workers, tie to a CLI limit if oversubscription matters
    let workers = std::thread::available_parallelism().map_or(1, |n| n.get().min(4));
    Ok(bam::io::Reader::from(
        noodles_bgzf::io::MultithreadedReader::with_worker_count(
            std::num::NonZero::new(workers).context("no inflate workers")?,
            file,
        ),
    ))
}

/// The threaded reader ends quietly when its file thread fails (truncated or
/// corrupt block, disk error); the error only comes out of `finish()`.
#[cfg(feature = "bam")]
fn check_bam_eof(
    reader: &mut bam::io::Reader<noodles_bgzf::io::MultithreadedReader<std::fs::File>>,
    path: &str,
) -> anyhow::Result<()> {
    reader
        .get_mut()
        .finish()
        .with_context(|| format!("BAM read error in {path}"))?;
    Ok(())
}

/// Opens a GTF, plain or gzip (bgzip and other multi-member files too), told apart by content.
pub(crate) fn open_gtf(path: &str) -> anyhow::Result<Box<dyn BufRead>> {
    let open = || -> std::io::Result<Box<dyn BufRead>> {
        let mut file = BufReader::with_capacity(1 << 20, std::fs::File::open(path)?);
        if !file.fill_buf()?.starts_with(&[0x1f, 0x8b]) {
            return Ok(Box::new(file));
        }
        let gzip = flate2::bufread::MultiGzDecoder::new(file);
        Ok(Box::new(BufReader::with_capacity(1 << 20, gzip)))
    };
    open().with_context(|| format!("Cannot open GTF {path}"))
}

/// Chromosome name shared by BAM, GTF and mask lookups: `chr` is dropped, `chrM`
/// becomes `MT` and a UCSC scaffold keeps its accession.
///
/// Python: chrom normalization in iter_alignments
pub fn normalize_chrom(chrom: &str) -> String {
    let rest = match chrom.get(..3) {
        Some(prefix) if prefix.eq_ignore_ascii_case("chr") => &chrom[3..],
        _ => return chrom.to_string(),
    };
    if rest == "M" {
        return "MT".to_string();
    }
    // Only `chr` names are split: GRCh38_chr1/GRCm39_chr1 or scaffold_1 would
    // merge distinct contigs. BD antibody/SampleTag contigs are pipe-delimited.
    if rest.contains('_') && !rest.contains('|') {
        // mm9/hg18 `chr1_random` has no accession; keep it whole so contigs stay apart.
        rest.split('_')
            .nth(1)
            .filter(|&part| part != "random")
            .unwrap_or(rest)
            .to_string()
    } else {
        rest.to_string()
    }
}

/// Python: reverse() for strand character
pub fn reverse_strand(s: char) -> char {
    if s == '+' {
        '-'
    } else {
        '+'
    }
}

fn parse_gtf_fields(
    line: &str,
) -> (
    String,
    String,
    String,
    i64,
    i64,
    String,
    String,
    String,
    String,
) {
    let parts: Vec<&str> = line.splitn(9, '\t').collect();
    let get = |i: usize| parts.get(i).copied().unwrap_or("").to_string();
    (
        get(0),
        get(1),
        get(2),
        parts.get(3).and_then(|s| s.parse().ok()).unwrap_or(0),
        parts.get(4).and_then(|s| s.parse().ok()).unwrap_or(0),
        get(5),
        get(6),
        get(7),
        get(8),
    )
}

#[cfg(feature = "bam")]
fn diagnostics_sample<'a>(
    counter: &'a ExInCounter,
    record: &Record,
) -> Option<std::borrow::Cow<'a, str>> {
    let Some(tag) = &counter.sample_tag else {
        return Some(std::borrow::Cow::Borrowed(&counter.sampleid));
    };
    let tag: [u8; 2] = tag.as_bytes().try_into().ok()?;
    record
        .data()
        .get(&tag)
        .and_then(|value| value.ok())
        .map(|value| std::borrow::Cow::Owned(aux_to_string(value)))
}

#[cfg(feature = "bam")]
fn aux_to_i64(aux: noodles_sam::alignment::record::data::field::Value) -> i64 {
    use noodles_sam::alignment::record::data::field::Value;
    match aux {
        Value::UInt8(v) => v as i64,
        Value::UInt16(v) => v as i64,
        Value::UInt32(v) => v as i64,
        Value::Int8(v) => v as i64,
        Value::Int16(v) => v as i64,
        Value::Int32(v) => v as i64,
        _ => 1,
    }
}

/// `ACGT` for `ACGT-1`: the barcode without its numeric GEM-group suffix, if it has one.
#[cfg(feature = "bam")]
fn gem_stem(bc: &str) -> Option<&str> {
    let (stem, well) = bc.rsplit_once('-')?;
    (!well.is_empty() && well.bytes().all(|b| b.is_ascii_digit())).then_some(stem)
}

#[cfg(feature = "bam")]
fn aux_to_string(aux: noodles_sam::alignment::record::data::field::Value) -> String {
    use noodles_sam::alignment::record::data::field::Value;
    match aux {
        Value::String(s) => s.to_string(),
        Value::Character(c) => (c as char).to_string(),
        other => format!("{other:?}"),
    }
}

#[cfg(feature = "bam")]
fn reset_read_buffer(reads: &mut Vec<Read>, budget: usize) {
    reads.clear();
    // shortcut: retain at most 1/16 of the configured budget as empty Read slots; tune from production telemetry if allocation churn dominates.
    if reads.capacity().saturating_mul(std::mem::size_of::<Read>()) > budget / 16 {
        *reads = Vec::new();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::logic::logic_from_name;

    fn make_counter() -> ExInCounter {
        ExInCounter::new(
            "test".to_string(),
            logic_from_name("Default"),
            None,
            "no",
            false,
            "0",
            "/tmp".to_string(),
        )
        .unwrap()
    }

    #[test]
    fn streaming_cigar_parser_preserves_splice_indel_and_clip_semantics() {
        let cigar = [
            (4, 3),
            (0, 10),
            (1, 2),
            (0, 5),
            (3, 20),
            (0, 6),
            (2, 1),
            (0, 4),
            (4, 8),
        ];
        // BAM POS is the first aligned base: the leading clip must not move it.
        let expected = (vec![(100, 114), (135, 145)], true, 3, 8);
        assert_eq!(ExInCounter::parse_cigar_tuple(&cigar, 100), expected);
        assert_eq!(
            ExInCounter::parse_cigar_ops(cigar.into_iter(), 100),
            expected
        );
    }

    #[test]
    fn repeat_mask_intervals_do_not_leak_across_strands_or_chromosomes() {
        let dir = tempfile::tempdir().unwrap();
        let gtf = dir.path().join("rmsk.gtf");
        let line = |chrom, start, end, strand| {
            format!("{chrom}\tt\texon\t{start}\t{end}\t.\t{strand}\t.\tx\n")
        };
        std::fs::write(
            &gtf,
            line("chr1", 1000, 2000, "-")
                + &line("chr1", 100, 200, "+")
                + &line("chr2", 900, 950, "+"),
        )
        .unwrap();
        let mut counter = make_counter();
        counter.read_repeats(gtf.to_str().unwrap(), 0).unwrap();
        for (key, span) in [("1-", (1000, 2000)), ("1+", (100, 200)), ("2+", (900, 950))] {
            let got: Vec<_> = counter.mask_ivls_by_chromstrand[key]
                .iter()
                .map(|f| (f.start, f.end))
                .collect();
            assert_eq!(got, [span], "{key}");
        }
    }

    // ── default tag names ─────────────────────────────────────────────────────

    #[test]
    fn exincounter_default_cb_tag_is_cb() {
        assert_eq!(make_counter().cellbarcode_str, "CB");
    }

    #[test]
    fn exincounter_default_ub_tag_is_ub() {
        assert_eq!(make_counter().umibarcode_str, "UB");
    }

    #[cfg(feature = "bam")]
    #[test]
    fn read_batch_buffer_releases_only_large_high_water_capacity() {
        let budget = 16 * 1024 * 1024;
        let keep_limit = budget / 16;
        let mut large = Vec::<Read>::with_capacity(keep_limit / std::mem::size_of::<Read>() + 1);
        assert!(large.capacity() * std::mem::size_of::<Read>() > keep_limit);
        reset_read_buffer(&mut large, budget);
        assert_eq!(large.capacity() * std::mem::size_of::<Read>(), 0);

        let mut small = Vec::<Read>::with_capacity(4);
        reset_read_buffer(&mut small, budget);
        assert!(small.capacity() >= 4);
    }

    // ── explicit tag override ─────────────────────────────────────────────────

    #[test]
    fn cb_tag_override_is_reflected() {
        let mut counter = make_counter();
        counter.cellbarcode_str = "CR".to_string();
        assert_eq!(counter.cellbarcode_str, "CR");
    }

    #[test]
    fn ub_tag_override_is_reflected() {
        let mut counter = make_counter();
        counter.umibarcode_str = "UR".to_string();
        assert_eq!(counter.umibarcode_str, "UR");
    }

    #[test]
    fn both_tag_overrides_are_independent() {
        let mut counter = make_counter();
        counter.cellbarcode_str = "GE".to_string();
        counter.umibarcode_str = "GM".to_string();
        assert_eq!(counter.cellbarcode_str, "GE");
        assert_eq!(counter.umibarcode_str, "GM");
    }

    #[test]
    fn gtf_mask_and_bam_share_one_chromosome_naming() {
        let names = [
            "chr1",
            "chrM",
            "chr1_KI270706v1_random",
            "GRCh38_chr1",
            "GRCm39_chr1",
            "NC_000001.11",
            "chr1_random",
            "chr2_random",
            "scaffold_1",
        ];
        let gtf: String = names
            .iter()
            .enumerate()
            .map(|(i, name)| {
                format!("{name}\tt\texon\t100\t199\t.\t+\t.\tgene_id \"G{i}\"; transcript_id \"T{i}\"; exon_number \"1\";\n")
            })
            .collect();
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("genes.gtf");
        std::fs::write(&path, gtf).unwrap();
        let mut counter = make_counter();
        counter
            .read_transcriptmodels(path.to_str().unwrap())
            .unwrap();
        counter.read_repeats(path.to_str().unwrap(), 0).unwrap();

        // These are the keys the BAM side looks up.
        let mut expected: Vec<String> = names
            .iter()
            .map(|name| format!("{}+", normalize_chrom(name)))
            .collect();
        expected.sort();
        assert_eq!(normalize_chrom("chrM"), "MT");
        let mut unique = expected.clone();
        unique.dedup();
        assert_eq!(unique, expected, "contigs must stay distinct");
        for keys in [
            counter
                .annotations_by_chrm_strand
                .keys()
                .collect::<Vec<_>>(),
            counter.mask_ivls_by_chromstrand.keys().collect(),
        ] {
            let mut keys: Vec<String> = keys.into_iter().cloned().collect();
            keys.sort();
            assert_eq!(keys, expected);
        }
    }

    #[test]
    fn genes_are_indexed_in_gtf_order_across_their_transcripts() {
        // Gene b comes first in the file; gene a's transcripts sit either side of b's by ID.
        let gtf: String = [("b", "t2", 100), ("a", "t3", 300), ("a", "t1", 500)]
            .iter()
            .map(|(gene, tr, start)| {
                format!("1\tt\texon\t{start}\t{}\t.\t+\t.\tgene_id \"{gene}\"; transcript_id \"{tr}\"; exon_number \"1\";\n", start + 99)
            })
            .collect();
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("genes.gtf");
        std::fs::write(&path, gtf).unwrap();
        let mut counter = make_counter();
        counter
            .read_transcriptmodels(path.to_str().unwrap())
            .unwrap();
        assert_eq!((counter.geneid2ix["b"], counter.geneid2ix["a"]), (0, 1));
        assert_eq!(
            (counter.genes["a"].start, counter.genes["a"].end),
            (300, 599)
        );
    }

    // ── h5ad output ───────────────────────────────────────────────────────────

    #[cfg(feature = "bam")]
    #[test]
    fn evidence_charge_tracks_what_molecules_retain() {
        let mapping = |transcript| {
            vec![CompactSegmentMatch::new(
                (10, 19),
                0,
                false,
                Feature::new(1, 100, b'e', 1, Some(transcript)),
            )]
        };
        let mut molitems = HashMap::new();
        let mut memory = BatchMemory::new(1 << 20, 1 << 20);
        add_evidence(&mut molitems, "a".into(), Vec::new(), &mut memory).unwrap();
        assert_eq!((molitems.len(), memory.evidence_bytes), (0, 0));
        add_evidence(&mut molitems, "a".into(), mapping(1), &mut memory).unwrap();
        let one = memory.evidence_bytes;
        add_evidence(&mut molitems, "a".into(), mapping(1), &mut memory).unwrap();
        assert!(memory.evidence_bytes > one);
        // A disjoint transcript set releases the molecule's evidence.
        add_evidence(&mut molitems, "a".into(), mapping(2), &mut memory).unwrap();
        assert!(memory.evidence_bytes < one);
        let mut tiny = BatchMemory::new(1, 1);
        assert!(add_evidence(&mut molitems, "b".into(), mapping(1), &mut tiny).is_err());
    }
}

/// The compatible genes (sorted indices) and key of one molecule of a UMI.
#[cfg(feature = "bam")]
type GeneMolecule = (Vec<usize>, String);
/// The molecules of each `(sample, cell, UMI)`; only kept when splitting by gene.
#[cfg(feature = "bam")]
type UmiGenes = HashMap<String, Vec<GeneMolecule>>;

/// Adds one read's evidence to its molecule and charges the heap retained, twice
/// over for hash-table growth, allocator slack and the molecule being materialized.
#[cfg(feature = "bam")]
fn add_evidence(
    molitems: &mut HashMap<String, CompactMolitem>,
    bcumi: String,
    mapping: Vec<CompactSegmentMatch>,
    memory: &mut BatchMemory,
) -> anyhow::Result<()> {
    if mapping.is_empty() {
        return Ok(());
    }
    let molecule = match molitems.entry(bcumi) {
        Entry::Occupied(entry) => entry.into_mut(),
        Entry::Vacant(entry) => {
            let bytes = std::mem::size_of::<(String, CompactMolitem)>() + entry.key().capacity();
            memory.evidence_bytes = memory.evidence_bytes.saturating_add(2 * bytes);
            entry.insert(CompactMolitem::default())
        }
    };
    let before = molecule.heap_bytes();
    molecule.add_mapping(mapping);
    memory.evidence_bytes = memory
        .evidence_bytes
        .saturating_sub(2 * before)
        .saturating_add(2 * molecule.heap_bytes());
    memory.check("molecule_evidence")
}
