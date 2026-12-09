//! Translated from velocyto/commands/run10x.py

use anyhow::bail;
use clap::Args;
use std::path::Path;

use super::run::run_inner;

/// Arguments for the `run10x` subcommand.
///
/// `samplefolder` is the cellranger sample folder (must contain `outs/`).
/// `gtffile` is the genome annotation file used to build transcript models.
/// All other options mirror the Python CLI options of the same name.
#[derive(Args)]
pub struct Run10xArgs {
    /// Enable verbose (debug) logging
    #[arg(short, long)]
    pub verbose: bool,

    /// Path to the cellranger sample folder
    pub samplefolder: String,
    /// Genome annotation GTF file
    pub gtffile: String,
    /// Table containing metadata of the various samples (CSV; rows = samples, cols = entries)
    #[arg(short = 's', long)]
    pub metadatatable: Option<String>,
    /// GTF file containing intervals to mask (e.g. repeats)
    #[arg(short = 'm', long)]
    pub mask: Option<String>,
    /// The logic to use for molecule filtering (default: Default)
    #[arg(short = 'l', long, default_value = "Default")]
    pub logic: String,
    /// Consider non-unique mappings (not recommended)
    #[arg(short = 'M', long, default_value_t = false)]
    pub multimap: bool,
    /// Number of threads for samtools sort
    #[arg(long, default_value_t = 16)]
    pub samtools_threads: usize,
    /// MB of memory per thread for samtools sort
    #[arg(long, default_value_t = 2048)]
    pub samtools_memory: usize,
    /// dtype for loom layer arrays: "uint32" (default, lossless) or "uint16" (smaller, saturates at 65535)
    #[arg(short = 't', long, default_value = "uint32")]
    pub dtype: String,
    /// Output file format: "h5ad" (default, AnnData), "loom", or "both"
    #[arg(long, default_value = "h5ad")]
    pub output_format: String,
    /// Debug dump: save a molecular mapping report every N cells (0 = disabled)
    #[arg(short = 'd', long, default_value = "0")]
    pub dump: String,
    /// BAM tag for cell barcode (overrides auto-detection; e.g. `CB` or `XC`)
    #[arg(long)]
    pub cb_tag: Option<String>,
    /// BAM tag for UMI barcode (overrides auto-detection; e.g. `UB` or `XM`)
    #[arg(long)]
    pub ub_tag: Option<String>,
    /// Output file path (default: `<samplefolder>/<sampleid>.<format>`).
    /// Accepts `sample.h5ad`; the extension selects the output format.
    #[arg(short = 'o', long)]
    pub output: Option<String>,
    /// Parallel barcode-counting workers (alias of `--count-threads`)
    #[arg(long)]
    pub threads: Option<usize>,
    /// Counting memory ceiling; accepts `32G`, `512M` or a plain MiB number
    /// (alias of `--count-memory-mb`)
    #[arg(long)]
    pub memory: Option<String>,
    /// Minimum spliced+unspliced molecules for a cell to reach the output;
    /// 0 keeps every cell. Ignored when a barcode whitelist applies
    #[arg(long)]
    pub min_molecules: Option<u32>,
    /// Keep the barcode alone as the cell identifier
    #[arg(long)]
    pub no_sample_prefix: bool,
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
/// delegates to [`run_inner`].
///
/// Checks the CellRanger `_log` file for a successful completion marker and
/// aborts if the expected output loom file already exists.
///
/// Note: Python also loads tSNE projection (`_X`, `_Y`) and graph-based cluster
/// labels (`Clusters`) into `additional_ca`. Those float column attributes are
/// currently omitted from this port (hdf5-pure-rs only exposes a string API for
/// attrs).
pub fn run10x(args: Run10xArgs) -> anyhow::Result<()> {
    let sf = Path::new(&args.samplefolder);

    // An explicit `--output sample.h5ad` selects the format and output folder,
    // which is the documented form for both 10x and BD Rhapsody commands.
    let mut output_format = args.output_format.clone();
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
            if let Some(ext) = path.extension().and_then(|e| e.to_str()) {
                output_format = ext.to_string();
            }
            (Some(folder), Some(stem))
        }
        _ => (None, None),
    };

    let mut counting = crate::commands::run::CountingOptions::default();
    counting.count_threads = args.threads.unwrap_or(counting.count_threads);
    counting.count_memory_mb = args
        .memory
        .as_deref()
        .map(parse_memory)
        .transpose()?
        .unwrap_or(counting.count_memory_mb);
    counting.min_molecules = args.min_molecules.unwrap_or(counting.min_molecules);
    counting.no_sample_prefix = args.no_sample_prefix;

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

    // Abort if any output we are about to write already exists.
    for ext in ["loom", "h5ad"] {
        let want = match (ext, output_format.as_str()) {
            ("loom", "loom" | "both") => true,
            ("h5ad", "h5ad" | "both") => true,
            _ => false,
        };
        if !want {
            continue;
        }
        let out = Path::new(&outputfolder).join(format!("{sampleid}.{ext}"));
        if out.exists() {
            bail!("Output already exists: {}. Aborted!", out.display());
        }
    }

    // Note: Python also loads tsne/clusters files into additional_ca (_X, _Y, Clusters).
    // hdf5-pure-rust does not support float array attrs; those are omitted here.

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
        &args.dump,
        &args.dtype,
        args.cb_tag.as_deref(),
        args.ub_tag.as_deref(),
        &output_format,
        &counting,
    )
}

/// Shared 10x entry point: delegates to [`super::run::run_inner`] with the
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
    dump: &str,
    dtype: &str,
    cb_tag: Option<&str>,
    ub_tag: Option<&str>,
    output_format: &str,
    counting: &crate::commands::run::CountingOptions,
) -> anyhow::Result<()> {
    crate::commands::run::run_inner_with_options(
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
        dump,
        dtype,
        &[],
        cb_tag,
        ub_tag,
        None,
        output_format,
        false,
        None,
        counting,
        &mut None,
    )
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
