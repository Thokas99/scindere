//! Reports the technology and barcode conventions a BAM file uses, so users can
//! confirm which subcommand and tag overrides apply before counting.

#[cfg(feature = "bam")]
use anyhow::Context;
use clap::Args;
#[cfg(feature = "bam")]
use std::collections::BTreeMap;

/// Arguments for the `inspect` subcommand.
#[derive(Args)]
pub struct InspectArgs {
    /// Enable verbose (debug) logging
    #[arg(short, long)]
    pub verbose: bool,

    /// Position-sorted BAM file to inspect
    pub bamfile: String,
    /// Maximum number of reads to sample when detecting conventions
    #[arg(long, default_value_t = 10_000)]
    pub reads: usize,
}

/// A detected tag convention: the tag name and how many sampled reads carried it.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct TagCount {
    tag: [u8; 2],
    reads: usize,
}

impl TagCount {
    fn name(&self) -> String {
        self.tag.iter().map(|b| *b as char).collect()
    }
}

/// Which platform conventions the sampled reads follow.
#[derive(Debug, Default, PartialEq, Eq)]
struct Conventions {
    /// True when every `CB` tag value is an integer cell-label index
    integer_cb: bool,
    /// Reads carrying a `CN` putative-cell tag
    putative_cell: usize,
    /// Reads whose `CN` value is `T`
    putative_true: usize,
    /// Reads carrying a `ST` sample tag
    sample_tagged: usize,
    /// Reads carrying both a cell and a UMI barcode
    barcoded: usize,
}

/// Technology identification for one BAM file.
#[derive(Debug, PartialEq, Eq)]
pub struct Inspection {
    /// Conventions derived from the sampled reads
    conventions: Conventions,
    /// Cell-barcode tag candidates by descending read count
    cell_tags: Vec<TagCount>,
    /// UMI tag candidates by descending read count
    umi_tags: Vec<TagCount>,
}

impl Conventions {
    /// The technology Scindere's specialized commands assume for this file.
    fn technology(&self) -> &'static str {
        if self.prospective_cells() > 0 {
            "bd_rhapsody"
        } else if self.barcoded > 0 {
            "10x_genomics"
        } else {
            "unknown"
        }
    }

    fn prospective_cells(&self) -> usize {
        self.putative_true
    }
}

/// Reads the sample's first records to decide which counting conventions apply.
#[cfg(feature = "bam")]
pub fn inspect(args: InspectArgs) -> anyhow::Result<()> {
    let report = inspect_bam(&args.bamfile, args.reads)?;
    println!("file: {}", args.bamfile);
    println!("technology: {}", report.conventions.technology());
    for tag in &report.cell_tags {
        println!("cell-barcode tag: {} ({} reads)", tag.name(), tag.reads);
    }
    for tag in &report.umi_tags {
        println!("umi tag: {} ({} reads)", tag.name(), tag.reads);
    }
    println!("integer cell labels: {}", report.conventions.integer_cb);
    println!(
        "putative cells: {}/{} reads with CN=T",
        report.conventions.putative_true, report.conventions.putative_cell
    );
    println!(
        "sample-tagged reads: {} (use --sample-tag for single-sample BAMs)",
        report.conventions.sample_tagged
    );
    println!("barcoded reads: {}", report.conventions.barcoded);
    Ok(())
}

#[cfg(not(feature = "bam"))]
pub fn inspect(_args: InspectArgs) -> anyhow::Result<()> {
    anyhow::bail!("BAM support requires --features bam at compile time")
}

/// Samples `reads` records and derives the technology conventions of a BAM.
#[cfg(feature = "bam")]
pub fn inspect_bam(path: &str, reads: usize) -> anyhow::Result<Inspection> {
    let mut reader = noodles_bam::io::Reader::new(
        std::fs::File::open(path).with_context(|| format!("Opening {path}"))?,
    );
    let header = reader.read_header().context("Reading BAM header")?;
    let mut record = noodles_sam::alignment::RecordBuf::default();
    let mut conventions = Conventions::default();
    let mut cell_counts: BTreeMap<[u8; 2], usize> = BTreeMap::new();
    let mut umi_counts: BTreeMap<[u8; 2], usize> = BTreeMap::new();
    let mut mapped = 0usize;
    let mut integer_cell_labels = 0usize;
    while mapped < reads && reader.read_record_buf(&header, &mut record)? != 0 {
        mapped += 1;
        if record.flags().is_unmapped() {
            continue;
        }
        let cell = CELL_TAGS
            .iter()
            .find(|tag| tag_has_value(&record, tag))
            .copied();
        if let Some(tag) = cell {
            *cell_counts.entry(tag).or_default() += 1;
            if tag == *b"CB" && cell_label_is_integer(&record) {
                integer_cell_labels += 1;
            }
        }
        let umi = UMI_TAGS
            .iter()
            .find(|tag| tag_has_value(&record, tag))
            .copied();
        if let Some(tag) = umi {
            *umi_counts.entry(tag).or_default() += 1;
        }
        if let Some(value) = tag_value(&record, b"CN") {
            conventions.putative_cell += 1;
            conventions.putative_true += usize::from(value == "T");
        }
        if tag_value(&record, b"ST").is_some() {
            conventions.sample_tagged += 1;
        }
        if cell.is_some() && umi.is_some() {
            conventions.barcoded += 1;
        }
    }
    conventions.integer_cb = integer_cell_labels > 0;
    let cell_tags = sort_by_reads(cell_counts);
    let umi_tags = sort_by_reads(umi_counts);
    Ok(Inspection {
        conventions,
        cell_tags,
        umi_tags,
    })
}

/// Returns an error when Scindere is built without BAM support.
#[cfg(not(feature = "bam"))]
pub fn inspect_bam(_path: &str, _reads: usize) -> anyhow::Result<Inspection> {
    anyhow::bail!("BAM support required. Recompile with: cargo build --features bam")
}

/// BD Rhapsody stores the cell label as an integer index (`CB:i:`), while
/// 10x and other platforms store a nucleotide string (`CB:Z:`).
#[cfg(feature = "bam")]
fn cell_label_is_integer(record: &noodles_sam::alignment::RecordBuf) -> bool {
    use noodles_sam::alignment::record_buf::data::field::Value;
    matches!(
        record.data().get(b"CB"),
        Some(
            Value::Int8(_)
                | Value::UInt8(_)
                | Value::Int16(_)
                | Value::UInt16(_)
                | Value::Int32(_)
                | Value::UInt32(_)
        )
    )
}

/// Tags that carry a cell barcode in the platforms Scindere supports.
#[cfg(feature = "bam")]
const CELL_TAGS: [[u8; 2]; 3] = [*b"CB", *b"XC", *b"CR"];
/// Tags that carry a molecular identifier: `UB` (10x), `XM` (Drop-seq) and
/// `MA` (BD Rhapsody's RSEC-adjusted molecular identifier).
#[cfg(feature = "bam")]
const UMI_TAGS: [[u8; 2]; 3] = [*b"UB", *b"XM", *b"MA"];

/// True when the record carries `tag`.
#[cfg(feature = "bam")]
fn tag_has_value(record: &noodles_sam::alignment::RecordBuf, tag: &[u8; 2]) -> bool {
    record.data().get(tag).is_some()
}

/// The `tag` value as text, if present and readable.
#[cfg(feature = "bam")]
fn tag_value(record: &noodles_sam::alignment::RecordBuf, tag: &[u8; 2]) -> Option<String> {
    use noodles_sam::alignment::record_buf::data::field::Value;
    Some(match record.data().get(tag)? {
        Value::String(s) => s.to_string(),
        Value::Character(c) => (*c as char).to_string(),
        Value::Hex(s) => String::from_utf8_lossy(s).to_string(),
        Value::Int8(v) => v.to_string(),
        Value::UInt8(v) => v.to_string(),
        Value::Int16(v) => v.to_string(),
        Value::UInt16(v) => v.to_string(),
        Value::Int32(v) => v.to_string(),
        Value::UInt32(v) => v.to_string(),
        _ => return None,
    })
}

/// Orders tag candidates by descending read count, then by tag name.
#[cfg(feature = "bam")]
fn sort_by_reads(counts: BTreeMap<[u8; 2], usize>) -> Vec<TagCount> {
    let mut tags: Vec<TagCount> = counts
        .into_iter()
        .map(|(tag, reads)| TagCount { tag, reads })
        .collect();
    tags.sort_by(|a, b| b.reads.cmp(&a.reads).then_with(|| a.tag.cmp(&b.tag)));
    tags
}

#[cfg(all(test, feature = "bam"))]
mod tests {
    use super::*;

    fn bd_fixture() -> (tempfile::TempDir, String) {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("bd.bam");
        std::fs::write(&path, bam_bytes(&bd_sam())).unwrap();
        let path = path.to_string_lossy().into_owned();
        (dir, path)
    }

    fn tenx_fixture() -> (tempfile::TempDir, String) {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("tenx.bam");
        std::fs::write(&path, bam_bytes(&tenx_sam())).unwrap();
        let path = path.to_string_lossy().into_owned();
        (dir, path)
    }

    fn bd_sam() -> String {
        let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n");
        for cell in [1u32, 2, 2] {
            sam.push_str(&format!(
                "r{cell}\t0\tchr1\t120\t255\t30M\t*\t0\t0\t*\t*\tCB:i:{cell}\tMA:Z:umi{cell}\tCN:Z:T\tNH:i:1\n"
            ));
        }
        sam.push_str(
            "noise\t0\tchr1\t120\t255\t30M\t*\t0\t0\t*\t*\tCB:i:3\tMA:Z:noise\tCN:Z:x\tNH:i:1\n",
        );
        sam
    }

    fn tenx_sam() -> String {
        let mut sam = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n");
        for (bc, umi) in [("AAA", "u1"), ("AAA", "u2"), ("CCC", "u3")] {
            sam.push_str(&format!(
                "r{bc}{umi}\t0\tchr1\t120\t255\t30M\t*\t0\t0\t*\t*\tCB:Z:{bc}\tUB:Z:{umi}\tNH:i:1\n"
            ));
        }
        sam
    }

    fn bam_bytes(sam: &str) -> Vec<u8> {
        use noodles_sam::alignment::io::Write;
        let mut reader = noodles_sam::io::Reader::new(std::io::Cursor::new(sam));
        let header = reader.read_header().unwrap();
        let mut writer = noodles_bam::io::Writer::new(Vec::new());
        writer.write_header(&header).unwrap();
        for record in reader.record_bufs(&header) {
            writer
                .write_alignment_record(&header, &record.unwrap())
                .unwrap();
        }
        writer.try_finish().unwrap();
        writer.into_inner().into_inner()
    }

    #[test]
    fn bd_bam_reports_integer_labels_and_putative_cells() {
        let (_dir, path) = bd_fixture();
        let report = inspect_bam(&path, 10_000).unwrap();
        assert_eq!(report.conventions.technology(), "bd_rhapsody");
        assert_eq!(report.conventions.putative_cell, 4);
        assert_eq!(report.conventions.putative_true, 3);
        assert_eq!(
            report.cell_tags.first(),
            Some(&TagCount {
                tag: *b"CB",
                reads: 4
            })
        );
        assert_eq!(
            report.umi_tags.first(),
            Some(&TagCount {
                tag: *b"MA",
                reads: 4
            })
        );
    }

    #[test]
    fn tenx_bam_reports_string_labels_without_putative_cells() {
        let (_dir, path) = tenx_fixture();
        let report = inspect_bam(&path, 10_000).unwrap();
        assert_eq!(report.conventions.technology(), "10x_genomics");
        assert_eq!(report.conventions.putative_cell, 0);
        assert_eq!(report.conventions.barcoded, 3);
        assert_eq!(
            report.cell_tags.first().map(TagCount::name).as_deref(),
            Some("CB")
        );
        assert_eq!(
            report.umi_tags.first().map(TagCount::name).as_deref(),
            Some("UB")
        );
    }
}
