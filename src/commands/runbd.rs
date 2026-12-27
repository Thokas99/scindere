//! BD Rhapsody whole-transcriptome analysis (WTA) entry point.
//!
//! Conventions verified against the BD Rhapsody Sequence Analysis Pipeline
//! documentation:
//! - the assay BAM is `[sample]_Bioproduct.bam` next to the sample folder
//!   (`<sample>.bam` or `Combined_<sample>.bam` with SampleTags present);
//! - cell labels are an integer index (`CB`, 1-384**3, `0` when none detected);
//! - RSEC-adjusted molecular identifiers are `MA` (`MR` holds the raw sequence);
//! - `CN` marks a putative cell (`T`) versus an invalid or noise cell (`x`);
//! - putative-cell barcodes are listed in `barcodes.tsv` inside
//!   `[sample]_RSEC_MolsPerCell_MEX.zip` (integer indexes, one per row);
//! - `ST` carries the Sample Tag of a called putative cell.

use anyhow::{bail, Context};
use clap::Args;
use std::io::Read;
use std::path::{Path, PathBuf};

use crate::commands::run::{run_inner_with_options, with_telemetry, CountingOptions};

/// Arguments for the `runbd` subcommand.
///
/// The sample input is either a path to a `_Bioproduct.bam` file or a folder
/// produced by the BD pipeline, from which the BAM, the barcode whitelist and
/// the sample name are discovered.
#[derive(Args)]
pub struct RunBdArgs {
    #[command(flatten)]
    pub counting: CountingOptions,
    /// Enable verbose (debug) logging
    #[arg(short, long)]
    pub verbose: bool,

    /// `_Bioproduct.bam` file, or a folder containing one
    pub sample: String,
    /// Genome annotation GTF file, plain or gzip (positional or `--gtf`)
    #[arg(required_unless_present = "gtf")]
    pub gtffile: Option<String>,
    /// Genome annotation GTF file (same as the positional argument)
    #[arg(long, conflicts_with = "gtffile")]
    pub gtf: Option<String>,
    /// Filtered barcodes file (TSV, one integer cell-label index per row).
    /// When omitted, discovered as `[sample]_RSEC_MolsPerCell_MEX.zip` in the
    /// BAM folder; without it, every observed cell label is counted
    #[arg(short = 'b', long)]
    pub bcfile: Option<String>,
    /// Output file ending in `.h5ad`; sets the folder and sample name, overriding
    /// `--sampleid`
    #[arg(short = 'o', long)]
    pub output: Option<String>,
    /// Sample name used as the output stem (default: the BAM or folder name)
    #[arg(short = 'e', long)]
    pub sampleid: Option<String>,
    /// BAM tag carrying the sample identity (e.g. `ST`), for a multi-sample BAM.
    /// Single-sample BAMs carry no such tag, so demultiplexing is disabled by
    /// default
    #[arg(long)]
    pub sample_tag: Option<String>,
    /// GTF file, plain or gzip, containing genomic intervals to mask (e.g. repeats)
    #[arg(short = 'm', long)]
    pub mask: Option<String>,
    /// Molecule-filtering logic class name (default: Default)
    #[arg(
        short = 'l',
        long,
        default_value = "Default",
        value_parser = crate::logic::LOGIC_NAMES
    )]
    pub logic: String,
    /// BAM tag for cell barcodes (default: `CB`)
    #[arg(long)]
    pub cb_tag: Option<String>,
    /// BAM tag for molecular identifiers (default: `MA`, the RSEC-adjusted UMI)
    #[arg(long)]
    pub ub_tag: Option<String>,
    /// EXPERIMENTAL, not yet validated against BD output: count molecules of
    /// different genes that share a cell and UMI separately. Without it they
    /// are dropped
    #[arg(long)]
    pub experimental_gene_umi: bool,
    /// BAM tag marking a putative cell by its `T`/`x` value (default: `CN`).
    /// Pass an empty string to disable putative-cell filtering
    #[arg(long)]
    pub putative_cell_tag: Option<String>,
    /// Parallel barcode-counting workers (alias of `--count-threads`)
    #[arg(long)]
    pub threads: Option<usize>,
    /// Counting memory ceiling; accepts `32G`, `512M` or a plain MiB number
    /// (alias of `--count-memory-mb`)
    #[arg(long)]
    pub memory: Option<String>,
    /// Number of workers for the built-in Rust barcode sort
    #[arg(long, default_value_t = 16)]
    pub samtools_threads: usize,
    /// MiB per sort chunk for the built-in Rust barcode sort
    #[arg(long, default_value_t = 2048)]
    pub samtools_memory: usize,
}

/// Quantifies RNA molecules from a BD Rhapsody WTA sample.
///
/// Reads use the platform conventions of [`module` documentation](self): the
/// cell barcode is an integer label index, molecular identifiers are the
/// RSEC-adjusted `MA` tag, and cell filtering uses the `CN` putative-cell tag.
/// The sample tag (`ST`) demultiplexes multi-sample BAMs, so a cell identity
/// is `(sample, cell-label index)`.
pub fn runbd(args: RunBdArgs) -> anyhow::Result<()> {
    let gtffile = args
        .gtf
        .clone()
        .or_else(|| args.gtffile.clone())
        .context("a genome annotation GTF file is required")?;
    // BD only annotates `ST` when the experiment uses sample multiplexing, so
    // single-sample Bioproduct BAMs carry no such tag: demultiplexing is opt-in
    // rather than the default, which would otherwise drop every read.
    let sample_tag = if args.sample_tag.as_deref() == Some("") {
        None
    } else {
        args.sample_tag.clone()
    };
    let putative_cell_tag = if args.putative_cell_tag.as_deref() == Some("") {
        None
    } else {
        Some(
            args.putative_cell_tag
                .clone()
                .unwrap_or_else(|| "CN".to_string()),
        )
    };
    anyhow::ensure!(
        !args.experimental_gene_umi || args.logic != "SmartSeq2",
        "--experimental-gene-umi does not support -l SmartSeq2, which has no UMIs and counts both strands of a read"
    );
    let mut counting = args.counting.clone();
    counting.experimental_gene_umi = args.experimental_gene_umi;
    // BD WTA reads are sense; other data only draws a warning.
    counting.five_prime = Some(false);
    counting.count_threads = args.threads.or(counting.count_threads);
    counting.count_memory_mb = args
        .memory
        .as_deref()
        .map(crate::commands::run10x::parse_memory)
        .transpose()?
        .unwrap_or(counting.count_memory_mb);
    let cb_tag = args.cb_tag.clone().unwrap_or_else(|| "CB".to_string());
    let ub_tag = args.ub_tag.clone().unwrap_or_else(|| "MA".to_string());

    // `--output sample.h5ad` names the file and its folder.
    let (output_folder, output_stem) = match args.output.as_deref() {
        Some(o) if o != "-" => {
            let path = Path::new(o);
            let folder = path
                .parent()
                .filter(|p| !p.as_os_str().is_empty())
                .unwrap_or_else(|| Path::new("."))
                .to_string_lossy()
                .to_string();
            let stem = path
                .file_stem()
                .map(|s| s.to_string_lossy().to_string())
                .unwrap_or_default();
            anyhow::ensure!(
                path.extension().is_none_or(|e| e == "h5ad"),
                "--output must end in .h5ad: {o}"
            );
            (Some(folder), stem)
        }
        _ => (None, String::new()),
    };

    let (bamfile, sampleid, bcfile) = resolve_bd_inputs(
        Path::new(&args.sample),
        args.sampleid.as_deref(),
        args.bcfile.as_deref(),
    )
    .with_context(|| format!("Resolving BD Rhapsody inputs from {}", args.sample))?;
    anyhow::ensure!(
        !bamfile.is_empty(),
        "no BD Rhapsody BAM found at {}",
        args.sample
    );
    // `--output` names the file, so it wins over `--sampleid`.
    let sampleid = if !output_stem.is_empty() {
        output_stem
    } else if !sampleid.is_empty() {
        sampleid
    } else {
        // BD names the assay BAM `[sample]_Bioproduct.bam`; the folder case
        // already carried the sample name, so the BAM stem without the suffix
        // is the fallback.
        let stem = Path::new(&bamfile[0])
            .file_stem()
            .unwrap_or_default()
            .to_string_lossy()
            .to_string();
        stem.trim_start_matches("Combined_")
            .trim_end_matches("_Bioproduct")
            .to_string()
    };

    // Abort when the output file already exists.
    let folder = output_folder.clone().unwrap_or_else(|| {
        Path::new(&bamfile[0])
            .parent()
            .unwrap_or_else(|| Path::new("."))
            .join("velocyto")
            .to_string_lossy()
            .to_string()
    });
    let out = Path::new(&folder).join(format!("{sampleid}.h5ad"));
    if out.exists() {
        bail!("Output already exists: {}. Aborted!", out.display());
    }

    // Extracted from the MEX archive by this run, so deleted once it succeeds.
    let extracted = bcfile.clone().filter(|_| args.bcfile.is_none());
    with_telemetry(&counting, |telemetry| {
        run_inner_with_options(
            &bamfile,
            &gtffile,
            bcfile.as_deref(),
            output_folder.as_deref(),
            Some(&sampleid),
            args.mask.as_deref(),
            false,
            &args.logic,
            false,
            "no",
            false,
            args.samtools_threads,
            args.samtools_memory,
            &[],
            Some(&cb_tag),
            Some(&ub_tag),
            sample_tag.as_deref(),
            // The cell-label index is an integer, not a nucleotide sequence.
            true,
            putative_cell_tag.as_deref(),
            &counting,
            telemetry,
        )
    })?;
    if let Some(path) = extracted {
        std::fs::remove_file(&path).with_context(|| format!("removing {path}"))?;
    }
    Ok(())
}

/// Resolves the BAM files, sample name and barcode whitelist for one BD input.
///
/// A folder yields a discovered `[sample]_Bioproduct.bam`; a file path is used
/// as given. Returns paths as strings because the counting pipeline takes them.
pub(crate) fn resolve_bd_inputs(
    input: &Path,
    sampleid: Option<&str>,
    bcfile: Option<&str>,
) -> anyhow::Result<(Vec<String>, String, Option<String>)> {
    let (bamfile, folder) = if input.is_dir() {
        let found = discover_bd_bam(input)?;
        let folder = found
            .parent()
            .unwrap_or(input)
            .to_string_lossy()
            .to_string();
        (vec![found.to_string_lossy().to_string()], folder)
    } else {
        let folder = input
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or_else(|| Path::new("."))
            .to_string_lossy()
            .to_string();
        (vec![input.to_string_lossy().to_string()], folder)
    };
    let sampleid = sampleid.unwrap_or_default().to_string();
    let bcfile = match bcfile {
        Some(b) => Some(b.to_string()),
        None => discover_rsec_barcodes(Path::new(&folder))?,
    };
    Ok((bamfile, sampleid, bcfile))
}

/// Finds the Bioproduct BAM in a BD pipeline output folder.
///
/// BD adds a `Combined_` prefix to the BAM name when SampleTags are present,
/// which signifies read from every sample, so both spellings are accepted.
fn discover_bd_bam(folder: &Path) -> anyhow::Result<PathBuf> {
    let candidates: Vec<PathBuf> = std::fs::read_dir(folder)
        .with_context(|| format!("Reading BD sample folder {}", folder.display()))?
        .flatten()
        .map(|entry| entry.path())
        .filter(|path| {
            let name = path
                .file_name()
                .unwrap_or_default()
                .to_string_lossy()
                .to_string();
            // Skip the cell-sorted copies this pipeline writes next to the
            // input; only the pipeline's own output is a candidate.
            !name.starts_with("cellsorted_")
                && name
                    .trim_start_matches("Combined_")
                    .ends_with("_Bioproduct.bam")
        })
        .collect();
    match candidates.len() {
        1 => Ok(candidates.into_iter().next().unwrap()),
        0 => bail!(
            "No [Combined_]<sample>_Bioproduct.bam in {}",
            folder.display()
        ),
        _ => bail!(
            "Multiple Bioproduct BAMs in {}; pass one explicitly",
            folder.display()
        ),
    }
}

/// Locates the putative-cell whitelist inside a `_RSEC_MolsPerCell_MEX.zip`.
///
/// The archive's `barcodes.tsv` lists integer cell-label indexes, which are
/// exactly the values the `CB` tag carries, so it is written out as a plain TSV
/// for the counting pipeline. Returns `None` when no MEX archive is present; an
/// archive that cannot be used is an error, never "count every cell".
fn discover_rsec_barcodes(folder: &Path) -> anyhow::Result<Option<String>> {
    let Some(zip_path) = std::fs::read_dir(folder)
        .into_iter()
        .flatten()
        .flatten()
        .map(|entry| entry.path())
        .find(|path| {
            path.file_name()
                .unwrap_or_default()
                .to_string_lossy()
                .ends_with("_RSEC_MolsPerCell_MEX.zip")
        })
    else {
        return Ok(None);
    };
    let barcodes = extract_barcodes_member(&zip_path).with_context(|| {
        format!(
            "No readable barcodes.tsv in {}; pass --bcfile",
            zip_path.display()
        )
    })?;
    let plain = zip_path.with_extension("barcodes.tsv");
    // Rewriting would change the modification time that resume compares.
    if std::fs::read_to_string(&plain).ok().as_deref() != Some(barcodes.as_str()) {
        std::fs::write(&plain, &barcodes)
            .with_context(|| format!("Cannot write {}; pass --bcfile", plain.display()))?;
    }
    log::info!(
        "Read {} putative-cell barcodes from {}",
        barcodes.lines().count(),
        zip_path.display()
    );
    Ok(Some(plain.to_string_lossy().to_string()))
}

/// Reads `barcodes.tsv` out of a BD MEX zip archive. The member may be stored or
/// deflated, and its contents may themselves be gzip-compressed.
fn extract_barcodes_member(zip_path: &Path) -> Option<String> {
    // shortcut: reads only the small `barcodes.tsv` member; no zip dependency
    // is added for a single member.
    let raw = std::fs::read(zip_path).ok()?;
    let barcodes = find_member(&raw, "barcodes.tsv")?;
    // BD names the member `barcodes.tsv` but gzip-compresses its contents.
    if barcodes.starts_with(&[0x1f, 0x8b]) {
        let mut out = String::new();
        flate2::read::MultiGzDecoder::new(std::io::Cursor::new(barcodes))
            .read_to_string(&mut out)
            .ok()?;
        return (!out.is_empty()).then_some(out);
    }
    let out = String::from_utf8_lossy(&barcodes).to_string();
    (!out.is_empty()).then_some(out)
}

/// Recovers a zip member's bytes from a zip image by scanning local file
/// headers. Stored (0) and deflated (8) members are supported.
fn find_member(bytes: &[u8], name: &str) -> Option<Vec<u8>> {
    let signature = [0x50, 0x4b, 0x03, 0x04];
    let mut offset = 0usize;
    while let Some(start) = find_subslice(&bytes[offset..], &signature) {
        let header = offset + start;
        let method = u16::from_le_bytes(bytes.get(header + 8..header + 10)?.try_into().ok()?);
        let compressed =
            u32::from_le_bytes(bytes.get(header + 18..header + 22)?.try_into().ok()?) as usize;
        let name_len =
            u16::from_le_bytes(bytes.get(header + 26..header + 28)?.try_into().ok()?) as usize;
        let extra_len =
            u16::from_le_bytes(bytes.get(header + 28..header + 30)?.try_into().ok()?) as usize;
        let member = bytes.get(header + 30..header + 30 + name_len)?;
        if member == name.as_bytes() {
            let data = header + 30 + name_len + extra_len;
            return match method {
                0 => bytes.get(data..data + compressed).map(<[u8]>::to_vec),
                // A deflate stream ends itself, so a zero header size is fine.
                8 => {
                    let mut out = Vec::new();
                    flate2::read::DeflateDecoder::new(bytes.get(data..)?)
                        .read_to_end(&mut out)
                        .ok()?;
                    Some(out)
                }
                _ => None,
            };
        }
        offset = header + 4;
    }
    None
}

/// Returns the first byte index at which `needle` occurs in `haystack`.
fn find_subslice(haystack: &[u8], needle: &[u8]) -> Option<usize> {
    haystack
        .windows(needle.len())
        .position(|window| window == needle)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn zip_with_member(name: &str, content: &[u8], stored: bool) -> Vec<u8> {
        let payload: Vec<u8> = if stored {
            content.to_vec()
        } else {
            let mut encoder =
                flate2::write::DeflateEncoder::new(Vec::new(), flate2::Compression::default());
            encoder.write_all(content).unwrap();
            encoder.finish().unwrap()
        };
        let crc = crc32(&payload);
        let mut out = Vec::new();
        out.extend_from_slice(&[0x50, 0x4b, 0x03, 0x04]);
        out.extend_from_slice(&20u16.to_le_bytes()); // version needed
        out.extend_from_slice(&0u16.to_le_bytes()); // flags
        out.extend_from_slice(&if stored { 0u16 } else { 8u16 }.to_le_bytes()); // method
        out.extend_from_slice(&0u16.to_le_bytes()); // mod time
        out.extend_from_slice(&0u16.to_le_bytes()); // mod date
        out.extend_from_slice(&crc.to_le_bytes());
        out.extend_from_slice(&(payload.len() as u32).to_le_bytes());
        out.extend_from_slice(&(content.len() as u32).to_le_bytes());
        out.extend_from_slice(&(name.len() as u16).to_le_bytes());
        out.extend_from_slice(&0u16.to_le_bytes()); // extra len
        out.extend_from_slice(name.as_bytes());
        out.extend_from_slice(&payload);
        // central directory + end record, so the image is a parseable zip.
        let cd_offset = out.len();
        out.extend_from_slice(&[0x50, 0x4b, 0x01, 0x02]);
        out.extend_from_slice(&20u16.to_le_bytes());
        out.extend_from_slice(&20u16.to_le_bytes());
        out.extend_from_slice(&0u16.to_le_bytes());
        out.extend_from_slice(&if stored { 0u16 } else { 8u16 }.to_le_bytes());
        out.extend_from_slice(&0u16.to_le_bytes());
        out.extend_from_slice(&0u16.to_le_bytes());
        out.extend_from_slice(&crc.to_le_bytes());
        out.extend_from_slice(&(payload.len() as u32).to_le_bytes());
        out.extend_from_slice(&(content.len() as u32).to_le_bytes());
        out.extend_from_slice(&(name.len() as u16).to_le_bytes());
        out.extend_from_slice(&0u16.to_le_bytes());
        out.extend_from_slice(&0u16.to_le_bytes());
        out.extend_from_slice(&0u16.to_le_bytes());
        out.extend_from_slice(&0u16.to_le_bytes());
        out.extend_from_slice(&0u32.to_le_bytes());
        out.extend_from_slice(&0u32.to_le_bytes());
        out.extend_from_slice(name.as_bytes());
        let cd_size = out.len() - cd_offset;
        out.extend_from_slice(&[0x50, 0x4b, 0x05, 0x06]);
        out.extend_from_slice(&0u16.to_le_bytes());
        out.extend_from_slice(&0u16.to_le_bytes());
        out.extend_from_slice(&1u16.to_le_bytes());
        out.extend_from_slice(&1u16.to_le_bytes());
        out.extend_from_slice(&(cd_size as u32).to_le_bytes());
        out.extend_from_slice(&(cd_offset as u32).to_le_bytes());
        out.extend_from_slice(&0u16.to_le_bytes());
        out
    }

    fn crc32(bytes: &[u8]) -> u32 {
        let mut crc = 0xFFFF_FFFFu32;
        for &byte in bytes {
            crc ^= byte as u32;
            for _ in 0..8 {
                crc = if crc & 1 != 0 {
                    (crc >> 1) ^ 0xEDB8_8320
                } else {
                    crc >> 1
                };
            }
        }
        !crc
    }

    #[test]
    fn stored_barcodes_member_is_recovered_from_zip() {
        let zip = zip_with_member("barcodes.tsv", b"1\n2\n3\n", true);
        assert_eq!(find_member(&zip, "barcodes.tsv").unwrap(), b"1\n2\n3\n");
    }

    #[test]
    fn deflated_barcodes_member_is_inflated_and_other_methods_are_rejected() {
        let mut zip = zip_with_member("barcodes.tsv", b"1\n2\n3\n", false);
        assert_eq!(find_member(&zip, "barcodes.tsv").unwrap(), b"1\n2\n3\n");
        zip[8] = 12; // bzip2
        assert!(find_member(&zip, "barcodes.tsv").is_none());
    }

    #[test]
    fn discover_bd_bam_prefers_bioproduct_and_accepts_combined_prefix() {
        for name in ["sample_Bioproduct.bam", "Combined_sample_Bioproduct.bam"] {
            let dir = tempfile::tempdir().unwrap();
            std::fs::File::create(dir.path().join(name)).unwrap();
            std::fs::File::create(dir.path().join("sample_ATAC.bam")).unwrap();
            let found = discover_bd_bam(dir.path()).unwrap();
            assert_eq!(found.file_name().unwrap(), name);
        }
    }

    #[test]
    fn discover_bd_bam_ignores_its_own_sorted_copies() {
        let dir = tempfile::tempdir().unwrap();
        std::fs::File::create(dir.path().join("sample_Bioproduct.bam")).unwrap();
        std::fs::File::create(dir.path().join("cellsorted_sample_Bioproduct.bam")).unwrap();
        let found = discover_bd_bam(dir.path()).unwrap();
        assert_eq!(found.file_name().unwrap(), "sample_Bioproduct.bam");
    }

    #[test]
    fn discover_bd_bam_requires_exactly_one_candidate() {
        let dir = tempfile::tempdir().unwrap();
        assert!(discover_bd_bam(dir.path()).is_err());
        std::fs::File::create(dir.path().join("b_Bioproduct.bam")).unwrap();
        std::fs::File::create(dir.path().join("a_Bioproduct.bam")).unwrap();
        assert!(discover_bd_bam(dir.path()).is_err());
    }

    #[test]
    fn discover_rsec_barcodes_writes_plain_whitelist() {
        let dir = tempfile::tempdir().unwrap();
        let zip = dir.path().join("sample_RSEC_MolsPerCell_MEX.zip");
        std::fs::write(&zip, zip_with_member("barcodes.tsv", b"1\n2\n3\n", true)).unwrap();
        let path = discover_rsec_barcodes(dir.path())
            .unwrap()
            .expect("barcodes discovered");
        assert_eq!(std::fs::read_to_string(&path).unwrap(), "1\n2\n3\n");
        assert!(path.ends_with("barcodes.tsv"));
    }

    #[test]
    fn discover_rsec_barcodes_returns_none_without_mex_archive() {
        let dir = tempfile::tempdir().unwrap();
        assert!(discover_rsec_barcodes(dir.path()).unwrap().is_none());
    }
}
