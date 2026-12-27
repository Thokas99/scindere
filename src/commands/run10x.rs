//! Translated from velocyto/commands/run10x.py

use anyhow::bail;
use clap::Args;
use std::path::Path;

use crate::commands::run::{
    forced_strand, run_inner_with_options, with_telemetry, CountingOptions,
};

/// Arguments for the `run10x` subcommand.
///
/// `samplefolder` is the cellranger sample folder (must contain `outs/`).
/// `gtffile` is the genome annotation file used to build transcript models.
/// All other options mirror the Python CLI options of the same name.
#[derive(Args)]
pub struct Run10xArgs {
    #[command(flatten)]
    pub counting: CountingOptions,
    /// Enable verbose (debug) logging
    #[arg(short, long)]
    pub verbose: bool,

    /// Path to the cellranger sample folder
    pub samplefolder: String,
    /// Genome annotation GTF file, plain or gzip
    pub gtffile: String,
    /// GTF file, plain or gzip, containing intervals to mask (e.g. repeats)
    #[arg(short = 'm', long)]
    pub mask: Option<String>,
    /// The logic to use for molecule filtering (default: Default)
    #[arg(
        short = 'l',
        long,
        default_value = "Default",
        value_parser = crate::logic::LOGIC_NAMES
    )]
    pub logic: String,
    /// Consider non-unique mappings (not recommended)
    #[arg(short = 'M', long, default_value_t = false)]
    pub multimap: bool,
    /// Number of threads for the built-in Rust barcode sort
    #[arg(long, default_value_t = 16)]
    pub samtools_threads: usize,
    /// MB of memory per thread for samtools sort
    #[arg(long, default_value_t = 2048)]
    pub samtools_memory: usize,
    /// BAM tag for cell barcode (overrides auto-detection; e.g. `CB` or `XC`)
    #[arg(long)]
    pub cb_tag: Option<String>,
    /// BAM tag for UMI barcode (overrides auto-detection; e.g. `UB` or `XM`)
    #[arg(long)]
    pub ub_tag: Option<String>,
    /// Output file path ending in `.h5ad`
    /// (default: `<samplefolder>/velocyto/<sampleid>.h5ad`).
    #[arg(short = 'o', long)]
    pub output: Option<String>,
    /// Parallel barcode-counting workers (alias of `--count-threads`)
    #[arg(long)]
    pub threads: Option<usize>,
    /// Counting memory ceiling; accepts `32G`, `512M` or a plain MiB number
    /// (alias of `--count-memory-mb`)
    #[arg(long)]
    pub memory: Option<String>,
    /// Count as 10x 5' (SC5P-R2 or SC5P-PE): reads are antisense to their transcript,
    /// except the first mate of a pair. Detected from the reads and GTF by default
    #[arg(long)]
    pub five_prime: bool,
    /// Count reads as sense to their transcript (3', SC5P-R1), whatever they look like
    #[arg(long, conflicts_with = "five_prime")]
    pub forward_strand: bool,
}

/// Parses a `--memory` value: a plain number is MiB, a `K`/`M`/`G`/`T` suffix
/// scales to binary units. Rejects unknown suffixes rather than guessing.
pub fn parse_memory(value: &str) -> anyhow::Result<usize> {
    let trimmed = value.trim();
    let (digits, unit) = trimmed.split_at(
        trimmed
            .find(|c: char| !c.is_ascii_digit())
            .unwrap_or(trimmed.len()),
    );
    let base: usize = digits
        .parse()
        .map_err(|_| anyhow::anyhow!("invalid memory value: {value}"))?;
    let multiplier = match unit.to_ascii_uppercase().as_str() {
        "" | "M" | "MB" | "MIB" => 1024 * 1024,
        "K" | "KB" | "KIB" => 1024,
        "G" | "GB" | "GIB" => 1024 * 1024 * 1024,
        "T" | "TB" | "TIB" => 1024 * 1024 * 1024 * 1024,
        _ => anyhow::bail!("invalid memory unit in {value}; use K, M, G or T"),
    };
    Ok(base.saturating_mul(multiplier) / (1024 * 1024))
}

/// Quantifies RNA molecules from a 10x Chromium sample.
///
/// Locates the position-sorted BAM (`outs/possorted_genome_bam.bam`) and the
/// filtered barcodes file automatically from the CellRanger output folder, then
/// delegates to the shared counting pipeline.
///
/// Checks the CellRanger `_log` file for a successful completion marker and
/// aborts if the expected output file already exists.
///
/// Note: Python also loads tSNE projection (`_X`, `_Y`) and graph-based cluster
/// labels (`Clusters`) into `additional_ca`. Those float column attributes are
/// currently omitted from this port.
pub fn run10x(args: Run10xArgs) -> anyhow::Result<()> {
    anyhow::ensure!(
        args.counting.min_molecules.is_none(),
        "--min-molecules has no effect in run10x: the Cell Ranger barcode list always applies"
    );
    let sf = Path::new(&args.samplefolder);

    // `--output sample.h5ad` names the file and its folder, the documented form
    // for both 10x and BD Rhapsody commands.
    let (outputfolder, sampleid) = match args.output.as_deref() {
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
                .unwrap_or_else(|| {
                    sf.file_name()
                        .unwrap_or_default()
                        .to_string_lossy()
                        .into_owned()
                });
            anyhow::ensure!(
                path.extension().is_none_or(|e| e == "h5ad"),
                "--output must end in .h5ad: {o}"
            );
            (Some(folder), Some(stem))
        }
        _ => (None, None),
    };

    let mut counting = args.counting.clone();
    counting.five_prime = forced_strand(args.five_prime, args.forward_strand);
    counting.count_threads = args.threads.or(counting.count_threads);
    counting.count_memory_mb = args
        .memory
        .as_deref()
        .map(parse_memory)
        .transpose()?
        .unwrap_or(counting.count_memory_mb);

    // Check cellranger completion log
    let log_path = sf.join("_log");
    if !log_path.exists() {
        log::error!("Older cellranger version: cannot verify outputs. Proceeding anyway.");
    } else if !std::fs::read_to_string(&log_path)
        .unwrap_or_default()
        .contains("Pipestance completed successfully!")
    {
        log::error!("Cellranger outputs may not be ready.");
    }

    let bamfile = sf
        .join("outs")
        .join("possorted_genome_bam.bam")
        .to_string_lossy()
        .to_string();
    let bcfile = find_barcodes_file(sf)?;
    let outputfolder =
        outputfolder.unwrap_or_else(|| sf.join("velocyto").to_string_lossy().to_string());
    let sampleid = sampleid.unwrap_or_else(|| {
        sf.file_name()
            .map(|n| {
                n.to_string_lossy()
                    .trim_end_matches('/')
                    .trim_end_matches('\\')
                    .to_string()
            })
            .unwrap_or_else(|| "sample".to_string())
    });

    let out = Path::new(&outputfolder).join(format!("{sampleid}.h5ad"));
    if out.exists() {
        bail!("Output already exists: {}. Aborted!", out.display());
    }

    // Note: Python also loads tsne/clusters files into additional_ca (_X, _Y, Clusters).
    // Those columns are omitted here.

    run10x_with_options(
        &[bamfile],
        &args.gtffile,
        Some(&bcfile),
        Some(&outputfolder),
        Some(&sampleid),
        args.mask.as_deref(),
        &args.logic,
        args.multimap,
        args.samtools_threads,
        args.samtools_memory,
        args.cb_tag.as_deref(),
        args.ub_tag.as_deref(),
        &counting,
    )
}

/// Shared 10x entry point: delegates to the counting pipeline with the
/// 10x Chromium conventions (no sample demultiplexing, string cell barcodes,
/// no putative-cell tag).
fn run10x_with_options(
    bamfile: &[String],
    gtffile: &str,
    bcfile: Option<&str>,
    outputfolder: Option<&str>,
    sampleid: Option<&str>,
    mask: Option<&str>,
    logic: &str,
    multimap: bool,
    samtools_threads: usize,
    samtools_memory: usize,
    cb_tag: Option<&str>,
    ub_tag: Option<&str>,
    counting: &CountingOptions,
) -> anyhow::Result<()> {
    with_telemetry(counting, |telemetry| {
        run_inner_with_options(
            bamfile,
            gtffile,
            bcfile,
            outputfolder,
            sampleid,
            mask,
            false,
            logic,
            false,
            "no",
            multimap,
            samtools_threads,
            samtools_memory,
            &[],
            cb_tag,
            ub_tag,
            None,
            false,
            None,
            counting,
            telemetry,
        )
    })
}

/// Locate the filtered barcodes file inside a CellRanger output folder.
///
/// Tries two layouts in order:
/// - **CellRanger v2**: `outs/filtered_gene_bc_matrices/<genome>/barcodes.tsv`
/// - **CellRanger v3**: `outs/filtered_feature_bc_matrix/barcodes.tsv.gz`
///
/// Returns an error if neither path can be found.
fn find_barcodes_file(sf: &Path) -> anyhow::Result<String> {
    // CellRanger v2: outs/filtered_gene_bc_matrices/<genome>/barcodes.tsv
    let v2_root = sf.join("outs").join("filtered_gene_bc_matrices");
    if v2_root.is_dir() {
        if let Ok(entries) = std::fs::read_dir(&v2_root) {
            for entry in entries.flatten() {
                let candidate = entry.path().join("barcodes.tsv");
                if candidate.exists() {
                    return Ok(candidate.to_string_lossy().to_string());
                }
            }
        }
    }
    // CellRanger v3: outs/filtered_feature_bc_matrix/barcodes.tsv.gz
    let v3 = sf
        .join("outs")
        .join("filtered_feature_bc_matrix")
        .join("barcodes.tsv.gz");
    if v3.exists() {
        return Ok(v3.to_string_lossy().to_string());
    }
    bail!("Cannot locate barcodes.tsv file in {}", sf.display())
}
