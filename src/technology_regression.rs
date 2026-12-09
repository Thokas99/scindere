//! Technology-level regressions for the 10x Chromium and BD Rhapsody WTA
//! commands: barcode extraction, UMI handling, cell filtering, count
//! conservation and H5AD structure across both platforms.
//!
//! Both platforms count the same fixture molecules, so their outputs must be
//! equal except for the cell identifiers the conventions dictate.

use crate::commands::run::{run_inner_with_options, CountingOptions};
use crate::counter::ExInCounter;
use crate::logic::logic_from_name;
use noodles_sam::alignment::io::Write;
use std::collections::{BTreeMap, HashSet};
use std::path::Path;

/// GTF with one transcript on each strand plus a second transcript spanning
/// the same exons, so spliced/unspliced/ambiguous classification is exercised.
fn gtf(dir: &Path) -> String {
    let path = dir.join("genes.gtf");
    std::fs::write(
        &path,
        concat!(
            "chr1\ttest\texon\t100\t199\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"Gene1\"; exon_number \"1\";\n",
            "chr1\ttest\texon\t300\t399\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"Gene1\"; exon_number \"2\";\n",
            "chr1\ttest\texon\t100\t249\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T2\"; gene_name \"Gene1\"; exon_number \"1\";\n",
            "chr1\ttest\texon\t300\t399\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T2\"; gene_name \"Gene1\"; exon_number \"2\";\n",
        ),
    )
    .unwrap();
    path.to_string_lossy().into_owned()
}

/// Writes a SAM string to a BAM next to the other fixtures.
fn write_bam(path: &Path, sam: &str) -> String {
    let mut reader = noodles_sam::io::Reader::new(std::io::Cursor::new(sam));
    let header = reader.read_header().unwrap();
    let mut writer = noodles_bam::io::Writer::new(std::fs::File::create(path).unwrap());
    writer.write_header(&header).unwrap();
    for record in reader.record_bufs(&header) {
        writer
            .write_alignment_record(&header, &record.unwrap())
            .unwrap();
    }
    writer.try_finish().unwrap();
    path.to_string_lossy().into_owned()
}

/// Read positions reused for spliced (exonic), unspliced (intronic) and
/// ambiguous (intronic but overlapping a gene on the other strand) evidence.
const SPLICED: u32 = 120;
const UNSPLICED: u32 = 210;
const JUNCTION: u32 = 180;

/// A 10x-style read set: `CB:Z:` nucleotide barcodes, `UB:Z:` UMIs, all reads
/// pass cell filtering implicitly because there is no `CN` tag.
fn tenx_sam() -> String {
    let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n");
    for bc in ["AAAA", "CCCC"] {
        sam.push_str(&read_lines(bc));
    }
    sam
}

/// The same molecules written with BD conventions: `CB:i:` integer cell-label
/// indexes, `MA:Z:` RSEC-adjusted UMIs, and `CN:Z:` putative-cell flags.
/// Cells 1 and 2 correspond to AAA and CCC of the 10x fixture; cell 3 is a
/// noise cell label (`CN:Z:x`) and must be dropped.
fn bd_sam() -> String {
    let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n");
    for cb in [1u32, 2] {
        sam.push_str(&read_lines_with_tags(
            &format!("{cb}"),
            "CB",
            "MA",
            Some("T"),
        ));
    }
    // Noise cell: dropped when `CN` is not `T`.
    for (pos, tag) in [(SPLICED, "exon"), (UNSPLICED, "intron")] {
        sam.push_str(&format!(
            "noise{tag}\t0\tchr1\t{pos}\t255\t30M\t*\t0\t0\t*\t*\tCB:i:3\tMA:Z:noise\tCN:Z:x\tNH:i:1\n"
        ));
    }
    sam
}

/// SAM lines for one cell barcode in 10x conventions (`CB:Z:`/`UB:Z:`).
/// The read positions give one UMI per observed molecule class, matching the
/// spliced, unspliced and junction evidence the classification rules consume.
fn read_lines(cell: &str) -> String {
    read_lines_with_tags(cell, "CB", "UB", None)
}

/// SAM lines for one cell barcode in the given conventions. `cb_type` selects
/// the SAM tag kind: `"Z"` for a nucleotide barcode (10x), `"i"` for an integer
/// cell-label index (BD Rhapsody). `putative` appends the BD `CN` tag.
fn read_lines_with_tags(cell: &str, cb: &str, umi: &str, putative: Option<&str>) -> String {
    let cb_type = if cb == "CB" && cell.parse::<u32>().is_ok() {
        "i"
    } else {
        "Z"
    };
    let mut lines = String::new();
    for (i, (pos, cigar, molecule)) in [
        (SPLICED, "30M", "exon"),
        (UNSPLICED, "30M", "intron"),
        (JUNCTION, "20M100N20M", "junction"),
    ]
    .iter()
    .enumerate()
    {
        let cn = putative.map_or(String::new(), |v| format!("\tCN:Z:{v}"));
        lines.push_str(&format!(
            "{cell}r{i}\t0\tchr1\t{pos}\t255\t{cigar}\t*\t0\t0\t*\t*\t{cb}:{cb_type}:{cell}\t{umi}:Z:{molecule}{cn}\tNH:i:1\n"
        ));
    }
    lines
}

/// Runs the shared pipeline with platform conventions and returns the per-cell
/// layer totals read back from the emitted H5AD.
#[allow(clippy::too_many_arguments)]
fn run_and_read_layers(
    bam: &str,
    gtffile: &str,
    sampleid: &str,
    bcfile: Option<&Path>,
    cb_is_integer: bool,
    putative_cell_tag: Option<&str>,
    cb_tag: &str,
    ub_tag: &str,
    counting: &CountingOptions,
) -> BTreeMap<String, BTreeMap<String, u32>> {
    let dir = tempfile::tempdir().unwrap();
    let output = dir.path().join(format!("{sampleid}.h5ad"));
    let bcfile = bcfile.map(|p| p.to_string_lossy().into_owned());
    run_inner_with_options(
        &[bam.to_string()],
        gtffile,
        bcfile.as_deref(),
        Some(dir.path().to_str().unwrap()),
        Some(sampleid),
        None,
        false,
        "Default",
        false,
        "no",
        false,
        1,
        1,
        "0",
        "uint32",
        &[],
        Some(cb_tag),
        Some(ub_tag),
        None,
        "h5ad",
        cb_is_integer,
        putative_cell_tag,
        counting,
        &mut None,
    )
    .unwrap();
    let table = read_h5ad_layers(&output, "spliced")
        .into_iter()
        .chain(read_h5ad_layers(&output, "unspliced"))
        .chain(read_h5ad_layers(&output, "ambiguous"))
        .fold(
            BTreeMap::<String, BTreeMap<String, u32>>::new(),
            |mut cells, (cell, layer, gene, value)| {
                cells
                    .entry(cell.clone())
                    .or_default()
                    .insert(format!("{layer}:{gene}"), value);
                cells
            },
        );
    drop(output);
    table
}

/// Reads one layer of an H5AD into `(cell, layer, gene, count)` rows.
fn read_h5ad_layers(path: &Path, layer: &str) -> Vec<(String, String, String, u32)> {
    let file = hdf5::File::open(path).unwrap();
    let cells: Vec<String> = file
        .dataset("obs/_index")
        .unwrap()
        .read_raw::<hdf5::types::VarLenUnicode>()
        .unwrap()
        .iter()
        .map(ToString::to_string)
        .collect();
    let genes: Vec<String> = file
        .dataset("var/Accession")
        .unwrap()
        .read_raw::<hdf5::types::VarLenUnicode>()
        .unwrap()
        .iter()
        .map(ToString::to_string)
        .collect();
    let ptr = file
        .dataset(&format!("layers/{layer}/indptr"))
        .unwrap()
        .read_raw::<i64>()
        .unwrap();
    let indices = file
        .dataset(&format!("layers/{layer}/indices"))
        .unwrap()
        .read_raw::<i32>()
        .unwrap();
    let data = file
        .dataset(&format!("layers/{layer}/data"))
        .unwrap()
        .read_raw::<u32>()
        .unwrap();
    let mut rows = Vec::new();
    for (cell, id) in cells.into_iter().enumerate() {
        for i in ptr[cell] as usize..ptr[cell + 1] as usize {
            rows.push((
                id.clone(),
                layer.to_string(),
                genes[indices[i] as usize].clone(),
                data[i],
            ));
        }
    }
    rows
}

#[test]
fn tenx_and_bd_conventions_count_identical_molecules() {
    let dir = tempfile::tempdir().unwrap();
    let annotation = gtf(dir.path());
    let tenx_bam = write_bam(&dir.path().join("tenx.bam"), &tenx_sam());
    let bd_bam = write_bam(&dir.path().join("bd.bam"), &bd_sam());
    let tenx_bc = dir.path().join("tenx_barcodes.tsv");
    std::fs::write(&tenx_bc, "AAAA\nCCCC\n").unwrap();
    let bd_bc = dir.path().join("bd_barcodes.tsv");
    std::fs::write(&bd_bc, "1\n2\n").unwrap();

    let tenx = run_and_read_layers(
        &tenx_bam,
        &annotation,
        "tenx",
        Some(&tenx_bc),
        false,
        None,
        "CB",
        "UB",
        &CountingOptions::default(),
    );
    let bd = run_and_read_layers(
        &bd_bam,
        &annotation,
        "bd",
        Some(&bd_bc),
        true,
        Some("CN"),
        "CB",
        "MA",
        &CountingOptions::default(),
    );

    // The same two cells, named by their platform convention.
    let tenx_cells: Vec<&String> = tenx.keys().collect();
    let bd_cells: Vec<&String> = bd.keys().collect();
    assert_eq!(tenx_cells.len(), 2, "tenx cells: {tenx:?}");
    assert_eq!(bd_cells.len(), 2, "bd cells: {bd:?}");
    for cell in &tenx_cells {
        assert!(cell.starts_with("tenx:"), "{cell}");
    }
    for cell in &bd_cells {
        assert!(
            cell.starts_with("bd:1") || cell.starts_with("bd:2"),
            "bd cell keeps the integer label: {cell}"
        );
    }
    // Count conservation: identical per-cell, per-gene, per-layer totals.
    let tenx_totals: Vec<u32> = tenx.values().flat_map(|c| c.values().copied()).collect();
    let bd_totals: Vec<u32> = bd.values().flat_map(|c| c.values().copied()).collect();
    assert_eq!(tenx_totals, bd_totals);
    assert!(!tenx_totals.is_empty());
    // BD's noise cell label must not appear.
    assert!(!bd_cells.iter().any(|c| c.ends_with(":3")));
}

#[test]
fn bd_whitelist_filters_cell_label_indexes() {
    let dir = tempfile::tempdir().unwrap();
    let annotation = gtf(dir.path());
    let bd_bam = write_bam(&dir.path().join("bd.bam"), &bd_sam());
    let whitelist = dir.path().join("barcodes.tsv");
    std::fs::write(&whitelist, "2\n").unwrap();

    let cells = run_and_read_layers(
        &bd_bam,
        &annotation,
        "bd",
        Some(&whitelist),
        true,
        Some("CN"),
        "CB",
        "MA",
        &CountingOptions::default(),
    );
    assert_eq!(cells.len(), 1);
    assert!(cells.keys().next().unwrap().ends_with(":2"));
}

#[test]
fn bd_without_putative_cell_tag_counts_every_cell_label() {
    let dir = tempfile::tempdir().unwrap();
    let annotation = gtf(dir.path());
    let bd_bam = write_bam(&dir.path().join("bd.bam"), &bd_sam());
    let whitelist = dir.path().join("barcodes.tsv");
    std::fs::write(&whitelist, "1\n2\n3\n").unwrap();
    let cells = run_and_read_layers(
        &bd_bam,
        &annotation,
        "bd",
        Some(&whitelist),
        true,
        None,
        "CB",
        "MA",
        &CountingOptions::default(),
    );
    let ids: Vec<&String> = cells.keys().collect();
    assert_eq!(ids.len(), 3, "noise label is kept when CN is not used");
    assert!(ids.iter().any(|c| c.ends_with(":3")));
}

#[test]
fn integer_cell_labels_of_different_widths_do_not_collide() {
    let dir = tempfile::tempdir().unwrap();
    let annotation = gtf(dir.path());
    // Cell labels 9 and 10 order differently as text than as numbers, so the
    // BAM sorter must key on the decimal value, never a truncated or padded
    // form, and every label must keep its own cell identity.
    let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n");
    for cb in [9u32, 10, 384 * 384] {
        sam.push_str(&format!(
            "r{cb}\t0\tchr1\t{SPLICED}\t255\t30M\t*\t0\t0\t*\t*\tCB:i:{cb}\tMA:Z:u\tCN:Z:T\tNH:i:1\n"
        ));
    }
    let bam = write_bam(&dir.path().join("widths.bam"), &sam);
    let whitelist = dir.path().join("barcodes.tsv");
    std::fs::write(&whitelist, "9\n10\n147456\n").unwrap();
    let cells = run_and_read_layers(
        &bam,
        &annotation,
        "bd",
        Some(&whitelist),
        true,
        Some("CN"),
        "CB",
        "MA",
        &CountingOptions::default(),
    );
    let mut ids: Vec<String> = cells.keys().cloned().collect();
    ids.sort();
    assert_eq!(ids.len(), 3, "{ids:?}");
    assert!(ids.iter().any(|c| c.ends_with(":9")));
    assert!(ids.iter().any(|c| c.ends_with(":10")));
    assert!(ids.iter().any(|c| c.ends_with(":147456")));
}

#[test]
fn h5ad_layers_expose_spliced_unspliced_and_ambiguous() {
    let dir = tempfile::tempdir().unwrap();
    let annotation = gtf(dir.path());
    let bd_bam = write_bam(&dir.path().join("bd.bam"), &bd_sam());
    let whitelist = dir.path().join("barcodes.tsv");
    std::fs::write(&whitelist, "1\n2\n").unwrap();
    let output = dir.path().join("out");
    run_inner_with_options(
        &[bd_bam],
        &annotation,
        Some(whitelist.to_str().unwrap()),
        Some(output.to_str().unwrap()),
        Some("sample"),
        None,
        false,
        "Default",
        false,
        "no",
        false,
        1,
        1,
        "0",
        "uint32",
        &[],
        Some("CB"),
        Some("MA"),
        None,
        "h5ad",
        true,
        Some("CN"),
        &CountingOptions::default(),
        &mut None,
    )
    .unwrap();
    let h5ad = output.join("sample.h5ad");
    let file = hdf5::File::open(&h5ad).unwrap();
    for layer in ["spliced", "unspliced", "ambiguous"] {
        assert!(file.dataset(&format!("layers/{layer}/data")).is_ok());
        assert!(file.dataset(&format!("layers/{layer}/indptr")).is_ok());
    }
    // `X` is the layer sum, as AnnData consumers expect.
    assert!(file.dataset("X/data").is_ok());
    assert!(file.dataset("obs/_index").is_ok());
    assert!(file.dataset("var/Accession").is_ok());
}

/// Runs the pipeline for one fixture and returns its diagnostics report.
fn run_diagnostics(
    bam: &str,
    gtffile: &str,
    sampleid: &str,
    bcfile: Option<&Path>,
    counting: &CountingOptions,
) -> (tempfile::TempDir, serde_json::Value) {
    let dir = tempfile::tempdir().unwrap();
    let bcfile = bcfile.map(|p| p.to_string_lossy().into_owned());
    run_inner_with_options(
        &[bam.to_string()],
        gtffile,
        bcfile.as_deref(),
        Some(dir.path().to_str().unwrap()),
        Some(sampleid),
        None,
        false,
        "Default",
        false,
        "no",
        false,
        1,
        1,
        "0",
        "uint32",
        &[],
        Some("CB"),
        Some("MA"),
        None,
        "h5ad",
        true,
        Some("CN"),
        counting,
        &mut None,
    )
    .unwrap();
    let report: serde_json::Value = serde_json::from_slice(
        &std::fs::read(dir.path().join(format!("{sampleid}.diagnostics.json"))).unwrap(),
    )
    .unwrap();
    (dir, report)
}

/// BD Rhapsody molecular identifiers are RSEC-corrected (`MA`). A read that
/// lacks that tag is reported as an invalid UMI rather than silently grouped
/// with, or replaced by, the raw sequence.
#[test]
fn bd_missing_corrected_umi_is_reported_not_fallback() {
    let dir = tempfile::tempdir().unwrap();
    let annotation = gtf(dir.path());
    let mut sam = bd_sam();
    sam.push_str(
        "raw\t0\tchr1\t120\t255\t30M\t*\t0\t0\t*\t*\tCB:i:1\tMR:Z:raw_molecule\tCN:Z:T\tNH:i:1\n",
    );
    let bam = write_bam(&dir.path().join("bd.bam"), &sam);
    let whitelist = dir.path().join("barcodes.tsv");
    std::fs::write(&whitelist, "1\n2\n").unwrap();
    let (_keep, report) = run_diagnostics(
        &bam,
        &annotation,
        "sample",
        Some(&whitelist),
        &CountingOptions::default(),
    );
    assert_eq!(
        report["totals"]["input_records"], 9,
        "nine aligned reads: six putative-cell reads, two noise-label reads, one raw-only read"
    );
    // The read is reported as an input-record rejection before any molecule is
    // formed; its sample is not yet known, so it is unattributed.
    assert_eq!(
        report["filtering"]["input_records_by_reason"]["invalid_umi"], 1,
        "a read with only a raw UMI is an input record, not a molecule"
    );
    // Six molecules: three per intact cell (one per UMI). The raw-only read
    // contributes none, so no molecule may borrow the raw sequence.
    assert_eq!(report["totals"]["candidate_molecules"], 6);
    assert_eq!(
        report["totals"]["input_records"],
        6 + 2 + 1,
        "six intact reads, two noise-label reads, one raw-only read"
    );
}

/// `--min-molecules 0` keeps every cell, so the inherited >80 threshold does
/// not remove low-count observations.
#[test]
fn min_molecules_zero_keeps_every_cell() {
    let dir = tempfile::tempdir().unwrap();
    let annotation = gtf(dir.path());
    // Each cell carries one spliced molecule (position 120) and one ambiguous
    // molecule (junction); the noise label is removed by `CN`, not by the
    // molecule threshold.
    let bam = write_bam(&dir.path().join("bd.bam"), &bd_sam());
    let counting = CountingOptions {
        min_molecules: 0,
        ..CountingOptions::default()
    };
    let kept = run_and_read_layers(
        &bam,
        &annotation,
        "sample",
        None,
        true,
        Some("CN"),
        "CB",
        "MA",
        &counting,
    );
    // With the default threshold of 80 both cells would be dropped; zero keeps them.
    assert_eq!(kept.len(), 2, "{kept:?}");

    let inherited = CountingOptions {
        min_molecules: 80,
        ..CountingOptions::default()
    };
    let filtered = run_and_read_layers(
        &bam,
        &annotation,
        "sample",
        None,
        true,
        Some("CN"),
        "CB",
        "MA",
        &inherited,
    );
    assert_eq!(
        filtered.len(),
        0,
        "the inherited threshold still applies: {filtered:?}"
    );
}

/// The threshold is exclusive: a cell with exactly `--min-molecules` molecules
/// is still excluded, and one with more is kept.
#[test]
fn min_molecules_boundary_is_exclusive() {
    let dir = tempfile::tempdir().unwrap();
    let annotation = gtf(dir.path());
    // Each intact cell carries two spliced molecules (the exonic read and the
    // junction read both classify as spliced) and no unspliced.
    let bam = write_bam(&dir.path().join("bd.bam"), &bd_sam());
    for (threshold, expected) in [(1u32, 2usize), (2, 0), (3, 0)] {
        let counting = CountingOptions {
            min_molecules: threshold,
            ..CountingOptions::default()
        };
        let cells = run_and_read_layers(
            &bam,
            &annotation,
            "s",
            None,
            true,
            Some("CN"),
            "CB",
            "MA",
            &counting,
        );
        assert_eq!(
            cells.len(),
            expected,
            "threshold {threshold}: exactly {expected} cells survive"
        );
    }
}

/// A barcode whitelist takes precedence over the minimum-molecule threshold:
/// whitelisted cells reach the output unfiltered.
#[test]
fn whitelist_precedence_over_min_molecules() {
    let dir = tempfile::tempdir().unwrap();
    let annotation = gtf(dir.path());
    let bam = write_bam(&dir.path().join("bd.bam"), &bd_sam());
    let whitelist = dir.path().join("barcodes.tsv");
    std::fs::write(&whitelist, "1\n2\n").unwrap();
    let counting = CountingOptions {
        min_molecules: 10_000,
        ..CountingOptions::default()
    };
    let cells = run_and_read_layers(
        &bam,
        &annotation,
        "s",
        Some(&whitelist),
        true,
        Some("CN"),
        "CB",
        "MA",
        &counting,
    );
    assert_eq!(cells.len(), 2, "whitelist wins over the molecule threshold");
}

/// With sample prefixing (the default) two samples that share a barcode keep
/// distinct identifiers, because the identifier names the sample of origin.
#[test]
fn sample_prefix_distinguishes_shared_barcodes_across_samples() {
    let dir = tempfile::tempdir().unwrap();
    let annotation = gtf(dir.path());
    let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n");
    for sample in ["S1", "S2"] {
        for cb in [1u32, 2] {
            for (i, (pos, cigar, umi)) in [
                (120u32, "30M", "exon"),
                (210, "30M", "intron"),
                (180, "20M100N20M", "junction"),
            ]
            .iter()
            .enumerate()
            {
                sam.push_str(&format!(
                    "{sample}{cb}{i}\t0\tchr1\t{pos}\t255\t{cigar}\t*\t0\t0\t*\t*\tCB:i:{cb}\tMA:Z:{umi}\tST:Z:{sample}\tCN:Z:T\tNH:i:1\n"
                ));
            }
        }
    }
    let bam = write_bam(&dir.path().join("multi.bam"), &sam);
    let whitelist = dir.path().join("barcodes.tsv");
    std::fs::write(&whitelist, "1\n2\n").unwrap();
    let out = tempfile::tempdir().unwrap();
    run_inner_with_options(
        &[bam],
        &annotation,
        Some(whitelist.to_str().unwrap()),
        Some(out.path().to_str().unwrap()),
        Some("multi"),
        None,
        false,
        "Default",
        false,
        "no",
        false,
        1,
        1,
        "0",
        "uint32",
        &[],
        Some("CB"),
        Some("MA"),
        Some("ST"),
        "h5ad",
        true,
        Some("CN"),
        &CountingOptions::default(),
        &mut None,
    )
    .unwrap();
    let h5ad = hdf5::File::open(out.path().join("multi.h5ad")).unwrap();
    let mut ids: Vec<String> = h5ad
        .dataset("obs/_index")
        .unwrap()
        .read_raw::<hdf5::types::VarLenUnicode>()
        .unwrap()
        .iter()
        .map(ToString::to_string)
        .collect();
    ids.sort();
    let mut unique = ids.clone();
    unique.dedup();
    assert_eq!(ids, unique, "identifiers must stay unique: {ids:?}");
    assert_eq!(
        ids,
        ["multi_S1:1", "multi_S1:2", "multi_S2:1", "multi_S2:2"]
    );
}

/// Two samples that share a barcode cannot both keep native identifiers, so
/// the export fails instead of silently merging distinct cells.
#[test]
fn native_identifiers_colliding_across_samples_are_rejected() {
    let dir = tempfile::tempdir().unwrap();
    let annotation = gtf(dir.path());
    let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n");
    for sample in ["S1", "S2"] {
        for (i, (pos, cigar, umi)) in [
            (120u32, "30M", "exon"),
            (210, "30M", "intron"),
            (180, "20M100N20M", "junction"),
        ]
        .iter()
        .enumerate()
        {
            sam.push_str(&format!(
                "{sample}r{i}\t0\tchr1\t{pos}\t255\t{cigar}\t*\t0\t0\t*\t*\tCB:i:1\tMA:Z:{umi}\tST:Z:{sample}\tCN:Z:T\tNH:i:1\n"
            ));
        }
    }
    let bam = write_bam(&dir.path().join("multi.bam"), &sam);
    let whitelist = dir.path().join("barcodes.tsv");
    std::fs::write(&whitelist, "1\n").unwrap();
    let counting = CountingOptions {
        no_sample_prefix: true,
        ..CountingOptions::default()
    };
    let out = tempfile::tempdir().unwrap();
    let result = run_inner_with_options(
        &[bam],
        &annotation,
        Some(whitelist.to_str().unwrap()),
        Some(out.path().to_str().unwrap()),
        Some("multi"),
        None,
        false,
        "Default",
        false,
        "no",
        false,
        1,
        1,
        "0",
        "uint32",
        &[],
        Some("CB"),
        Some("MA"),
        Some("ST"),
        "h5ad",
        true,
        Some("CN"),
        &counting,
        &mut None,
    );
    let err = result.expect_err("export must fail").to_string();
    assert!(err.contains("duplicate cell identifier"), "{err}");
    // The counting checkpoint stays available for a corrected rerun.
    assert!(out.path().join("multi.counts").exists());
}

/// Disjoint barcodes across samples keep native identifiers and export.
#[test]
fn native_identifiers_are_unique_when_barcodes_are_disjoint() {
    let dir = tempfile::tempdir().unwrap();
    let annotation = gtf(dir.path());
    let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n");
    for (sample, bcs) in [("S1", [1u32]), ("S2", [2u32])] {
        for cb in bcs {
            for (i, (pos, cigar, umi)) in [
                (120u32, "30M", "exon"),
                (210, "30M", "intron"),
                (180, "20M100N20M", "junction"),
            ]
            .iter()
            .enumerate()
            {
                sam.push_str(&format!(
                    "{sample}{cb}{i}\t0\tchr1\t{pos}\t255\t{cigar}\t*\t0\t0\t*\t*\tCB:i:{cb}\tMA:Z:{umi}\tST:Z:{sample}\tCN:Z:T\tNH:i:1\n"
                ));
            }
        }
    }
    let bam = write_bam(&dir.path().join("multi.bam"), &sam);
    let whitelist = dir.path().join("barcodes.tsv");
    std::fs::write(&whitelist, "1\n2\n").unwrap();
    let counting = CountingOptions {
        no_sample_prefix: true,
        ..CountingOptions::default()
    };
    let out = tempfile::tempdir().unwrap();
    run_inner_with_options(
        &[bam],
        &annotation,
        Some(whitelist.to_str().unwrap()),
        Some(out.path().to_str().unwrap()),
        Some("multi"),
        None,
        false,
        "Default",
        false,
        "no",
        false,
        1,
        1,
        "0",
        "uint32",
        &[],
        Some("CB"),
        Some("MA"),
        Some("ST"),
        "h5ad",
        true,
        Some("CN"),
        &counting,
        &mut None,
    )
    .unwrap();
    let h5ad = hdf5::File::open(out.path().join("multi.h5ad")).unwrap();
    let ids: Vec<String> = h5ad
        .dataset("obs/_index")
        .unwrap()
        .read_raw::<hdf5::types::VarLenUnicode>()
        .unwrap()
        .iter()
        .map(ToString::to_string)
        .collect();
    assert_eq!(ids, ["1", "2"]);
}

/// With sample prefixing (the default) the identifier names the sample.
#[test]
fn sample_prefix_names_the_sample_of_origin() {
    let dir = tempfile::tempdir().unwrap();
    let annotation = gtf(dir.path());
    let bam = write_bam(&dir.path().join("bd.bam"), &bd_sam());
    let whitelist = dir.path().join("barcodes.tsv");
    std::fs::write(&whitelist, "1\n2\n").unwrap();
    let cells = run_and_read_layers(
        &bam,
        &annotation,
        "sample",
        Some(&whitelist),
        true,
        Some("CN"),
        "CB",
        "MA",
        &CountingOptions::default(),
    );
    let mut ids: Vec<&String> = cells.keys().collect();
    ids.sort();
    assert_eq!(ids, ["sample:1", "sample:2"], "{ids:?}");
}

/// The new filtering settings are part of checkpoint identity, so a resumed
/// run must use the same values.
#[test]
fn checkpoint_compatibility_covers_filtering_settings() {
    use crate::count_checkpoint::{Checkpoint, Metadata};
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("counts");
    let mut base = Metadata::test_metadata();
    base.settings = "settings-a".into();
    base.sample_prefix = true;
    let store = Checkpoint::create(&root, base.clone()).unwrap();
    drop(store);

    // A differing sample_prefix refuses resume rather than mixing identifier styles.
    let mut other = base.clone();
    other.sample_prefix = false;
    let refused = Checkpoint::resume(&root, &other);
    let err = refused.err().expect("resume must be refused").to_string();
    assert!(err.contains("refusing resume"), "{err}");

    // The same metadata resumes, so an interrupted run can continue.
    Checkpoint::resume(&root, &base).unwrap();

    // A legacy checkpoint that predates the field deserializes to prefixed
    // identifiers, which is the historical behaviour.
    let manifest = std::fs::read_to_string(root.join("metadata.json")).unwrap();
    let mut json: serde_json::Value = serde_json::from_str(&manifest).unwrap();
    json.as_object_mut().unwrap().remove("sample_prefix");
    let legacy: Metadata = serde_json::from_value(json).unwrap();
    assert!(legacy.sample_prefix);
    Checkpoint::resume(&root, &legacy).unwrap();
}

/// A rerun with the same filtering settings produces the same output, and a
/// checkpoint whose settings differ cannot be resumed.
#[test]
fn repeated_runs_are_identical_and_settings_gate_resume() {
    use crate::count_checkpoint::{Checkpoint, InputIdentity, Metadata};
    let dir = tempfile::tempdir().unwrap();
    let annotation = gtf(dir.path());
    let bam = write_bam(&dir.path().join("bd.bam"), &bd_sam());
    let counting = CountingOptions {
        min_molecules: 0,
        no_sample_prefix: true,
        ..CountingOptions::default()
    };

    let read_output = |bam: &str| -> (Vec<String>, Vec<u32>) {
        let out = tempfile::tempdir().unwrap();
        run_inner_with_options(
            &[bam.to_string()],
            &annotation,
            None,
            Some(out.path().to_str().unwrap()),
            Some("sample"),
            None,
            false,
            "Default",
            false,
            "no",
            false,
            1,
            1,
            "0",
            "uint32",
            &[],
            Some("CB"),
            Some("MA"),
            None,
            "h5ad",
            true,
            Some("CN"),
            &counting,
            &mut None,
        )
        .unwrap();
        let file = hdf5::File::open(out.path().join("sample.h5ad")).unwrap();
        let ids: Vec<String> = file
            .dataset("obs/_index")
            .unwrap()
            .read_raw::<hdf5::types::VarLenUnicode>()
            .unwrap()
            .iter()
            .map(ToString::to_string)
            .collect();
        let spliced: Vec<u32> = file
            .dataset("layers/spliced/data")
            .unwrap()
            .read_raw::<u32>()
            .unwrap();
        (ids, spliced)
    };
    let (ids, spliced) = read_output(&bam);
    let (repeated_ids, repeated_spliced) = read_output(&bam);
    assert_eq!(ids, repeated_ids, "identifiers must be reproducible");
    assert_eq!(spliced, repeated_spliced, "counts must be reproducible");

    // A checkpoint that recorded the prefixed style refuses a native rerun:
    // the settings are part of checkpoint identity.
    let root = dir.path().join("counts");
    let prefixed = Metadata {
        sample: "sample".into(),
        gem: String::new(),
        dtype: "uint32".into(),
        layers: vec!["ambiguous".into(), "spliced".into(), "unspliced".into()],
        genes: Vec::new(),
        inputs: vec![InputIdentity::read(Path::new(&bam)).unwrap()],
        settings: "synthetic".into(),
        sample_prefix: true,
    };
    let store = Checkpoint::create(&root, prefixed.clone()).unwrap();
    drop(store);
    let native_only = Metadata {
        sample_prefix: false,
        ..prefixed.clone()
    };
    let refused = Checkpoint::resume(&root, &native_only);
    assert!(
        refused.is_err(),
        "mismatched identifier settings must refuse resume"
    );
}

/// H5AD and Loom exports of one run carry the same cell identifiers and the
/// same per-cell counts, including under native identifiers.
#[test]
fn h5ad_and_loom_exports_agree() {
    let dir = tempfile::tempdir().unwrap();
    let annotation = gtf(dir.path());
    let bam = write_bam(&dir.path().join("bd.bam"), &bd_sam());
    let whitelist = dir.path().join("barcodes.tsv");
    std::fs::write(&whitelist, "1\n2\n").unwrap();
    let counting = CountingOptions {
        min_molecules: 0,
        no_sample_prefix: true,
        ..CountingOptions::default()
    };
    let out = tempfile::tempdir().unwrap();
    run_inner_with_options(
        &[bam],
        &annotation,
        Some(whitelist.to_str().unwrap()),
        Some(out.path().to_str().unwrap()),
        Some("sample"),
        None,
        false,
        "Default",
        false,
        "no",
        false,
        1,
        1,
        "0",
        "uint32",
        &[],
        Some("CB"),
        Some("MA"),
        None,
        "both",
        true,
        Some("CN"),
        &counting,
        &mut None,
    )
    .unwrap();
    let h5ad = hdf5::File::open(out.path().join("sample.h5ad")).unwrap();
    let h5ad_ids: Vec<String> = h5ad
        .dataset("obs/_index")
        .unwrap()
        .read_raw::<hdf5::types::VarLenUnicode>()
        .unwrap()
        .iter()
        .map(ToString::to_string)
        .collect();
    let h5ad_spliced: Vec<u32> = h5ad
        .dataset("layers/spliced/data")
        .unwrap()
        .read_raw::<u32>()
        .unwrap();
    let loom = hdf5::File::open(out.path().join("sample.loom")).unwrap();
    let loom_ids: Vec<String> = loom
        .dataset("col_attrs/CellID")
        .unwrap()
        .read_raw::<hdf5::types::VarLenUnicode>()
        .unwrap()
        .iter()
        .map(ToString::to_string)
        .collect();
    assert_eq!(h5ad_ids, loom_ids, "both formats use one identifier style");
    // Loom is genes-by-cells; the spliced totals must match H5AD's CSR data.
    let shape = loom.dataset("layers/spliced").unwrap().shape();
    let loom_values = loom
        .dataset("layers/spliced")
        .unwrap()
        .read_raw::<u32>()
        .unwrap();
    let n_cells = loom_ids.len();
    let loom_total: u32 = (0..n_cells)
        .map(|cell| {
            (0..shape[0])
                .map(|gene| loom_values[gene * n_cells + cell])
                .fold(0u32, u32::saturating_add)
        })
        .fold(0u32, u32::saturating_add);
    assert_eq!(
        loom_total,
        h5ad_spliced.iter().copied().fold(0u32, u32::saturating_add),
        "spliced totals agree across both formats"
    );
}
