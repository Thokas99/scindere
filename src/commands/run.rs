//! Translated from velocyto/commands/_run.py and velocyto/commands/run.py

use std::collections::HashSet;
use std::fs;
use std::io::{BufRead, BufReader};
use std::path::Path;
use std::process::{Command, Stdio};
use std::time::Instant;

use anyhow::{bail, Context};
use clap::Args;
use rand::Rng;

use crate::constants::BAM_COMPRESSION;
use crate::counter::ExInCounter;
use crate::logic::logic_from_name;
use crate::resource_budget::ResourceBudget;
use crate::telemetry::Telemetry;

#[derive(Args, Default)]
pub struct TechnologyOptions {
    /// Treat the cell-barcode tag as an integer cell-label index (BD Rhapsody)
    #[arg(long, default_value_t = false)]
    pub cb_is_integer: bool,
    /// BAM tag marking a putative cell by its `T`/`x` value (BD Rhapsody `CN`)
    #[arg(long)]
    pub putative_cell_tag: Option<String>,
}

#[derive(Args, Clone)]
pub struct CountingOptions {
    /// Persistent count checkpoint directory (default: OUTPUT/SAMPLE.counts)
    #[arg(long, conflicts_with = "resume_from")]
    pub checkpoint_dir: Option<std::path::PathBuf>,
    /// Resume counting from this checkpoint (inputs and settings must match)
    #[arg(long)]
    pub resume_from: Option<std::path::PathBuf>,
    /// Maximum raw barcodes per count batch; memory may flush earlier, groups stay intact
    #[arg(long, default_value_t = 100)]
    pub cell_batch_size: usize,
    /// MiB ceiling for estimated count components (not total job RSS)
    #[arg(long, default_value_t = 512)]
    pub count_memory_mb: usize,
    /// Number of parallel barcode-counting workers
    #[arg(long, default_value_t = 1)]
    pub count_threads: usize,
    /// Minimum spliced+unspliced molecules for a cell to reach the output.
    /// 0 keeps every cell. Ignored when a barcode whitelist is supplied
    #[arg(long, default_value_t = 80)]
    pub min_molecules: u32,
    /// Keep the barcode alone as the cell identifier instead of prefixing it
    /// with the sample name
    #[arg(long, default_value_t = false)]
    pub no_sample_prefix: bool,
    /// Append structured phase and progress events to this JSONL file
    #[arg(long, value_name = "PATH")]
    pub telemetry_jsonl: Option<std::path::PathBuf>,
}
impl Default for CountingOptions {
    fn default() -> Self {
        Self {
            checkpoint_dir: None,
            resume_from: None,
            cell_batch_size: 100,
            count_memory_mb: 512,
            count_threads: 1,
            min_molecules: 80,
            no_sample_prefix: false,
            telemetry_jsonl: None,
        }
    }
}

/// Arguments for the generic `run` subcommand.
///
/// Accepts one or more BAM files and a genome annotation GTF. All other
/// options give fine-grained control over barcodes, logic, samtools
/// parallelism, and output format.
#[derive(Args)]
pub struct RunArgs {
    #[command(flatten)]
    pub counting: CountingOptions,
    #[command(flatten)]
    pub technology: TechnologyOptions,
    /// Enable verbose (debug) logging
    #[arg(short, long)]
    pub verbose: bool,

    /// One or more BAM files (position-sorted)
    #[arg(required = true)]
    pub bamfile: Vec<String>,
    /// Genome annotation GTF file
    pub gtffile: String,
    /// Valid barcodes file (plain text or .gz), one barcode per line
    #[arg(short = 'b', long)]
    pub bcfile: Option<String>,
    /// Output folder (created if absent; defaults to `<bam-dir>/velocyto`)
    #[arg(short = 'o', long)]
    pub outputfolder: Option<String>,
    /// Sample name used as the output loom filename stem
    #[arg(short = 'e', long)]
    pub sampleid: Option<String>,
    /// CSV metadata table; rows = samples, cols = entries
    #[arg(short = 's', long)]
    pub metadatatable: Option<String>,
    /// GTF file containing genomic intervals to mask (e.g. repeats)
    #[arg(short = 'm', long)]
    pub mask: Option<String>,
    /// Treat each input BAM as a single cell (SmartSeq2-style)
    #[arg(short = 'c', long, default_value_t = false)]
    pub onefilepercell: bool,
    /// Molecule-filtering logic class name (default: Default)
    #[arg(short = 'l', long, default_value = "Default")]
    pub logic: String,
    /// Do not use UMI information (read-count mode)
    #[arg(short = 'U', long, default_value_t = false)]
    pub without_umi: bool,
    /// Extend UMI identity to include genomic position context
    /// (`no`, `chr`, `Gene`, `Cluster`, `all`)
    #[arg(short = 'u', long, default_value = "no")]
    pub umi_extension: String,
    /// Consider non-unique mappings (not recommended)
    #[arg(short = 'M', long, default_value_t = false)]
    pub multimap: bool,
    /// Number of threads for the built-in Rust barcode sort
    #[arg(long, default_value_t = 16)]
    pub samtools_threads: usize,
    /// MiB per sort chunk for the built-in Rust barcode sort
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
    #[arg(long = "cb-tag", alias = "cell-tag", alias = "cb")]
    pub cb_tag: Option<String>,
    /// BAM tag for UMI barcode (overrides auto-detection; e.g. `UB` or `XM`)
    #[arg(long = "ub-tag", alias = "umi-tag", alias = "ub")]
    pub ub_tag: Option<String>,
    /// BAM tag carrying the sample identity for demultiplexing a multi-sample
    /// BAM in place (e.g. BD Rhapsody `ST`). When set, the cell identity becomes
    /// `(sample, barcode)`, CellIDs are formatted `{sampleid}_{sample}:{bc}`,
    /// and a `SampleID` column attribute is added. Omit for single-sample BAMs.
    #[arg(long)]
    pub sample_tag: Option<String>,
    /// Output file path (e.g. `sample.h5ad`); its extension selects the format
    #[arg(long)]
    pub output: Option<String>,
    /// Parallel barcode-counting workers (alias of `--count-threads`)
    #[arg(long)]
    pub threads: Option<usize>,
    /// Counting memory ceiling; accepts `32G`, `512M` or a plain MiB number
    /// (alias of `--count-memory-mb`)
    #[arg(long)]
    pub memory: Option<String>,
}

/// Quantifies RNA molecules from generic BAM input.
///
/// Thin wrapper that forwards all [`RunArgs`] fields to [`run_inner`].
pub fn run(args: RunArgs) -> anyhow::Result<()> {
    let mut telemetry = args
        .counting
        .telemetry_jsonl
        .as_deref()
        .map(Telemetry::open)
        .transpose()?;
    // `--output sample.h5ad` selects both the format and the output folder.
    let mut output_format = args.output_format.clone();
    let (outputfolder, sampleid) = match args.output.as_deref() {
        Some(o) if o != "-" => {
            let path = std::path::Path::new(o);
            let folder = path
                .parent()
                .filter(|p| !p.as_os_str().is_empty())
                .unwrap_or_else(|| std::path::Path::new("."))
                .to_string_lossy()
                .to_string();
            let stem = path
                .file_stem()
                .map(|s| s.to_string_lossy().to_string())
                .unwrap_or_default();
            if let Some(ext) = path.extension().and_then(|e| e.to_str()) {
                output_format = ext.to_string();
            }
            (Some(folder), Some(stem))
        }
        _ => (args.outputfolder.clone(), args.sampleid.clone()),
    };
    let mut counting = args.counting.clone();
    counting.count_threads = args.threads.unwrap_or(counting.count_threads);
    counting.count_memory_mb = args
        .memory
        .as_deref()
        .map(crate::commands::run10x::parse_memory)
        .transpose()?
        .unwrap_or(counting.count_memory_mb);
    let result = run_inner_with_options(
        &args.bamfile,
        &args.gtffile,
        args.bcfile.as_deref(),
        outputfolder.as_deref(),
        sampleid.as_deref(),
        args.mask.as_deref(),
        args.onefilepercell,
        &args.logic,
        args.without_umi,
        &args.umi_extension,
        args.multimap,
        args.samtools_threads,
        args.samtools_memory,
        &args.dump,
        &args.dtype,
        &[],
        args.cb_tag.as_deref(),
        args.ub_tag.as_deref(),
        args.sample_tag.as_deref(),
        &output_format,
        args.technology.cb_is_integer,
        args.technology.putative_cell_tag.as_deref(),
        &counting,
        &mut telemetry,
    );
    if let Err(error) = &result {
        if let Some(telemetry) = telemetry.as_mut() {
            let _ = telemetry.error(error);
        }
    }
    result
}

/// Generate a random alphanumeric identifier of the given length.
///
/// Characters are drawn from `A-Z0-9`. Used to produce unique suffixes for
/// auto-generated sample IDs so that repeated runs do not overwrite each
/// other's output files.
///
/// Translated from `_run.id_generator` in Python, which used
/// `random.choice(string.ascii_uppercase + string.digits)`.
pub fn id_generator(size: usize) -> String {
    let mut rng = rand::thread_rng();
    (0..size)
        .map(|_| {
            let idx = rng.gen_range(0..36usize);
            if idx < 26 {
                (b'A' + idx as u8) as char
            } else {
                (b'0' + (idx - 26) as u8) as char
            }
        })
        .collect()
}

/// Core molecule-counting pipeline shared by the run subcommands.
///
/// Translated from `_run._run` in Python. All higher-level entry points
/// (`run10x`, `run_dropest`, `run_smartseq2`, `run`) call this function.
///
/// # Pipeline steps
/// 1. **Resolve inputs** — validate BAM/barcode combinations; auto-generate
///    `sampleid` and `outputfolder` when not provided.
/// 2. **Parse barcodes** — read the whitelist from `bcfile` (plain or `.gz`);
///    strip GEM-group suffixes; derive `gem_grp` (`-N` when all barcodes share
///    one group, `x` when mixed, empty string when no whitelist).
/// 3. **ExInCounter setup** — instantiate the counter with the chosen `logic`
///    and barcode set.
/// 4. **Peek BAM** — inspect the first 1000 records to discover cell-barcode
///    and UMI tag names.
/// 5. **Launch samtools sort** (async) — sort each BAM by the cell-barcode tag
///    (`cellsorted_<bam>`) while annotation loading proceeds in parallel.
/// 6. **Load GTF annotations** — parse transcript models and, optionally, a
///    repeat-mask GTF.
/// 7. **Mark up introns** — first-pass scan of all BAMs to validate intron
///    intervals against actual read splicing patterns.
/// 8. **Wait for samtools** — block until all sort processes finish.
/// 9. **Count molecules** — second-pass scan of the cell-sorted BAMs to
///    accumulate per-cell, per-gene spliced/unspliced/ambiguous counts.
/// 10. **Write loom** — call [`ExInCounter::dump_loom`] to produce the output
///     `.loom` file.
///
/// # Differences from Python
/// - `additional_ca` float column attributes (tSNE, clusters) are accepted but
///   silently ignored — hdf5-pure-rs does not expose a float-array attribute
///   API.
/// - Memory and CPU availability are read directly from `/proc/meminfo` and
///   `/proc/cpuinfo` rather than via `subprocess` / `multiprocessing`.
/// - The `test` / pickle-debug shortcut present in the Python code is omitted.
#[cfg(feature = "bam")]
pub fn run_inner(
    bamfile: &[String],
    gtffile: &str,
    bcfile: Option<&str>,
    outputfolder: Option<&str>,
    sampleid: Option<&str>,
    repmask: Option<&str>,
    onefilepercell: bool,
    logic: &str,
    without_umi: bool,
    umi_extension: &str,
    multimap: bool,
    samtools_threads: usize,
    samtools_memory: usize,
    dump: &str,
    loom_numeric_dtype: &str,
    additional_ca: &[(&str, Vec<f32>)],
    cb_tag: Option<&str>,
    ub_tag: Option<&str>,
    sample_tag: Option<&str>,
    output_format: &str,
    cb_is_integer: bool,
    putative_cell_tag: Option<&str>,
) -> anyhow::Result<()> {
    let mut telemetry = None;
    run_inner_with_options(
        bamfile,
        gtffile,
        bcfile,
        outputfolder,
        sampleid,
        repmask,
        onefilepercell,
        logic,
        without_umi,
        umi_extension,
        multimap,
        samtools_threads,
        samtools_memory,
        dump,
        loom_numeric_dtype,
        additional_ca,
        cb_tag,
        ub_tag,
        sample_tag,
        output_format,
        cb_is_integer,
        putative_cell_tag,
        &CountingOptions::default(),
        &mut telemetry,
    )
}

#[cfg(feature = "bam")]
#[allow(clippy::too_many_arguments)]
pub(crate) fn run_inner_with_options(
    bamfile: &[String],
    gtffile: &str,
    bcfile: Option<&str>,
    outputfolder: Option<&str>,
    sampleid: Option<&str>,
    repmask: Option<&str>,
    onefilepercell: bool,
    logic: &str,
    without_umi: bool,
    umi_extension: &str,
    multimap: bool,
    samtools_threads: usize,
    samtools_memory: usize,
    dump: &str,
    loom_numeric_dtype: &str,
    additional_ca: &[(&str, Vec<f32>)],
    cb_tag: Option<&str>,
    ub_tag: Option<&str>,
    sample_tag: Option<&str>,
    output_format: &str,
    cb_is_integer: bool,
    putative_cell_tag: Option<&str>,
    counting: &CountingOptions,
    telemetry: &mut Option<Telemetry>,
) -> anyhow::Result<()> {
    let mut phase_started = Instant::now();
    // ── Resolve inputs ────────────────────────────────────────────────────────
    validate_loom_dtype(loom_numeric_dtype)?;
    validate_output_format(output_format)?;

    anyhow::ensure!(!bamfile.is_empty(), "at least one BAM is required");
    anyhow::ensure!(
        counting.cell_batch_size > 0 && counting.count_memory_mb > 0 && counting.count_threads > 0,
        "counting limits must be positive"
    );
    let requested_count_bytes = counting
        .count_memory_mb
        .checked_mul(1024 * 1024)
        .context("count budget overflow")?;
    let resource_budget = ResourceBudget::discover();
    let previous = counting
        .resume_from
        .as_ref()
        .map(|p| crate::count_checkpoint::Checkpoint::open(p))
        .transpose()?;
    let sampleid = sampleid.or_else(|| {
        previous
            .as_ref()
            .map(|c| c.manifest.metadata.sample.as_str())
    });
    let multi = bamfile.len() > 1;

    if onefilepercell && multi && bcfile.is_some() {
        bail!("Inputs incompatibility. --bcfile/-b used together with --onefilepercell/-c.");
    }

    let sampleid: String = match sampleid {
        Some(s) => s.to_string(),
        None => {
            let stem0 = Path::new(&bamfile[0])
                .file_stem()
                .unwrap_or_default()
                .to_string_lossy()
                .to_string();
            if multi && !onefilepercell {
                let full_name: String = bamfile
                    .iter()
                    .map(|f| {
                        Path::new(f)
                            .file_stem()
                            .unwrap_or_default()
                            .to_string_lossy()
                            .to_string()
                    })
                    .collect::<Vec<_>>()
                    .join("_");
                if full_name.len() > 50 {
                    format!("multi_input_{}_{}", stem0, id_generator(5))
                } else {
                    format!("multi_input_{}_and_others_{}", full_name, id_generator(5))
                }
            } else if multi && onefilepercell {
                format!("onefilepercell_{}_and_others_{}", stem0, id_generator(5))
            } else {
                format!("{}_{}", stem0, id_generator(5))
            }
        }
    };

    let outputfolder: String = match outputfolder {
        Some(o) => o.to_string(),
        None => {
            let parent = Path::new(&bamfile[0]).parent().unwrap_or(Path::new("."));
            parent.join("velocyto").to_string_lossy().to_string()
        }
    };
    if !Path::new(&outputfolder).exists() {
        fs::create_dir_all(&outputfolder)
            .with_context(|| format!("Creating output folder {outputfolder}"))?;
    }

    // ── Barcodes ──────────────────────────────────────────────────────────────
    let (valid_bcset, gem_grp) = if let Some(bc_path) = bcfile {
        let content = if bc_path.ends_with(".gz") {
            let f = fs::File::open(bc_path).with_context(|| format!("Opening {bc_path}"))?;
            let mut gz = flate2::read::GzDecoder::new(f);
            let mut s = String::new();
            std::io::Read::read_to_string(&mut gz, &mut s)?;
            s
        } else {
            fs::read_to_string(bc_path).with_context(|| format!("Reading {bc_path}"))?
        };
        let bcs: Vec<String> = content.split_whitespace().map(|s| s.to_string()).collect();
        // A GEM group suffix exists only when the whitelist actually spells
        // `BARCODE-N`; a bare barcode (including BD Rhapsody's integer
        // cell-label index) carries no suffix, so none is appended to CellIDs.
        let gem_grp_val = {
            let suffixes: HashSet<&str> = bcs
                .iter()
                .filter(|bc| bc.contains('-'))
                .map(|bc| bc.split('-').last().unwrap_or(bc.as_str()))
                .collect();
            match suffixes.len() {
                0 => String::new(),
                1 => format!("-{}", suffixes.iter().next().unwrap()),
                _ => "x".to_string(),
            }
        };
        let bcset: HashSet<String> = bcs
            .iter()
            .map(|bc| bc.splitn(2, '-').next().unwrap_or(bc).to_string())
            .collect();
        log::info!("Read {} cell barcodes from {bc_path}", bcset.len());
        (Some(bcset), gem_grp_val)
    } else {
        (None, String::new())
    };

    // ── ExInCounter setup ─────────────────────────────────────────────────────
    let umi_ext = if without_umi {
        "without_umi"
    } else {
        umi_extension
    };
    let logic_box = logic_from_name(logic);

    let mut exincounter = ExInCounter::new(
        sampleid.clone(),
        logic_box,
        valid_bcset,
        umi_ext,
        onefilepercell,
        dump,
        outputfolder.clone(),
        loom_numeric_dtype.to_string(),
    )?;

    // ── Shared memory / thread limits ─────────────────────────────────────────
    let threads_to_use = samtools_threads.max(1).min(num_cpus());

    // ── Peek BAM for tag names ────────────────────────────────────────────────
    // When both tags are supplied explicitly, skip the 1000-read peek entirely.
    // When only one (or neither) is supplied, peek auto-detects both, then the
    // explicit values override whichever the caller specified.
    let tagname = if onefilepercell && without_umi {
        "NOTAG".to_string()
    } else if onefilepercell {
        if ub_tag.is_none() {
            exincounter.peek_umi_only(&bamfile[0], 1000)?;
        }
        "NOTAG".to_string()
    } else {
        if cb_tag.is_none() || ub_tag.is_none() {
            exincounter.peek(&bamfile[0], 1000)?;
        }
        cb_tag.unwrap_or(&exincounter.cellbarcode_str).to_string()
    };
    if let Some(cb) = cb_tag {
        exincounter.cellbarcode_str = cb.to_string();
    }
    if let Some(ub) = ub_tag {
        exincounter.umibarcode_str = ub.to_string();
    }
    if let Some(st) = sample_tag {
        log::info!("Sample demultiplexing enabled on BAM tag '{st}'");
        exincounter.sample_tag = Some(st.to_string());
    }
    if cb_is_integer {
        log::info!(
            "Cell barcode tag '{}' treated as an integer cell-label index",
            exincounter.cellbarcode_str
        );
        exincounter.cb_is_integer = true;
    }
    if let Some(cn) = putative_cell_tag {
        log::info!("Putative-cell filtering enabled on BAM tag '{cn}'");
        exincounter.putative_cell_tag = Some(cn.to_string());
    }
    exincounter.min_molecules = counting.min_molecules;
    exincounter.sample_prefix = !counting.no_sample_prefix;
    if counting.min_molecules == 0 {
        log::info!("Minimum-molecule cell filtering disabled");
    }
    if counting.no_sample_prefix {
        log::info!("Cell identifiers keep the native barcode");
    }
    telemetry_phase(telemetry, "input_setup", &mut phase_started)?;

    // ── Cell-sorted BAM paths ─────────────────────────────────────────────────
    let bamfile_cellsorted: Vec<String> = if multi && onefilepercell {
        bamfile.to_vec()
    } else if onefilepercell {
        vec![bamfile[0].clone()]
    } else {
        bamfile
            .iter()
            .map(|bmf| {
                let parent = Path::new(bmf).parent().unwrap_or(Path::new("."));
                let basename = Path::new(bmf).file_name().unwrap_or_default();
                parent
                    .join(format!("cellsorted_{}", basename.to_string_lossy()))
                    .to_string_lossy()
                    .to_string()
            })
            .collect()
    };

    // Sort sequentially before annotation allocation; persistent Rust spills survive errors.
    if tagname != "NOTAG" {
        let sort_baseline = crate::telemetry::process_memory_kib()
            .0
            .unwrap_or_default()
            .saturating_mul(1024);
        let sort_snapshot = resource_budget.snapshot(sort_baseline);
        let requested_sort_mb = samtools_memory.max(1);
        let mb_to_use = resource_budget
            .sort_limit_mb(requested_sort_mb)
            .min(sort_snapshot.limit_mb(requested_sort_mb));
        anyhow::ensure!(
            mb_to_use > 0,
            "shared memory budget leaves no capacity for BAM sorting"
        );
        telemetry_best_effort(telemetry, |telemetry| {
            telemetry.resource_budget(
                "bam_sort",
                &sort_snapshot,
                (mb_to_use as u64).saturating_mul(1024 * 1024),
            )
        });
        for (source, (input, output)) in bamfile.iter().zip(&bamfile_cellsorted).enumerate() {
            crate::bam_sort::prepare_sorted_bam_with_progress(
                Path::new(input),
                Path::new(output),
                &tagname,
                mb_to_use,
                threads_to_use,
                |progress| {
                    let (rss_kib, peak_rss_kib) = crate::telemetry::process_memory_kib();
                    log::info!(
                        "BAM sort {input} -> {output} tag={tagname} [{}]: input {:.1} GiB, read {} records ({:.1} GiB decoded), active chunk {:.1} MiB, {} spills, {:.1} GiB temporary output, merge pass {:?} group {:?}/{}, wrote {} records ({:.1} GiB), RSS {:?} KiB, peak RSS {:?} KiB, {:.0}s",
                        progress.stage,
                        progress.input_size_bytes as f64 / (1024.0 * 1024.0 * 1024.0),
                        progress.input_records_read,
                        progress.decoded_bam_record_bytes as f64 / (1024.0 * 1024.0 * 1024.0),
                        progress.active_chunk_estimated_bytes as f64 / (1024.0 * 1024.0),
                        progress.spill_chunks_complete,
                        progress.temporary_bytes_written as f64 / (1024.0 * 1024.0 * 1024.0),
                        progress.merge_pass,
                        progress.merge_group,
                        progress.merge_groups.unwrap_or(0),
                        progress.output_records_written,
                        progress.output_bytes as f64 / (1024.0 * 1024.0 * 1024.0),
                        rss_kib,
                        peak_rss_kib,
                        progress.stage_elapsed_seconds,
                    );
                    telemetry_best_effort(telemetry, |telemetry| {
                        telemetry.sort_progress(source, input, output, &tagname, &progress)
                    });
                },
            )?;
        }
    }
    telemetry_phase(telemetry, "bam_sort", &mut phase_started)?;

    // ── Load annotations after sorting ────────────────────────────────
    log::info!("Loading annotation from {gtffile}");
    exincounter.read_transcriptmodels(gtffile)?;

    if let Some(mask_path) = repmask {
        log::info!("Loading repeat mask from {mask_path}");
        exincounter.read_repeats(mask_path, 0)?;
    }
    telemetry_phase(telemetry, "annotation_load", &mut phase_started)?;

    // ── Mark up introns ───────────────────────────────────────────────────────
    log::info!("Scanning BAM(s) to validate intron intervals");
    for bmf in bamfile.iter() {
        exincounter.mark_up_introns(bmf, multimap)?;
    }
    if exincounter.feature_indexes.is_empty() {
        exincounter.build_feature_indexes();
    }
    drop(std::mem::take(&mut exincounter.annotations_by_chrm_strand));
    telemetry_phase(telemetry, "intron_validation", &mut phase_started)?;

    // ── Durable counts and bounded output ────────────────────────────────────
    use crate::count_checkpoint::{Checkpoint, InputIdentity, Metadata};
    let identities = bamfile_cellsorted
        .iter()
        .map(|p| InputIdentity::read(Path::new(p)))
        .collect::<anyhow::Result<Vec<_>>>()?;
    let mut provenance_paths: Vec<&str> = bamfile.iter().map(String::as_str).collect();
    provenance_paths.push(gtffile);
    provenance_paths.extend(bcfile);
    provenance_paths.extend(repmask);
    let provenance = provenance_paths
        .iter()
        .map(|p| InputIdentity::read(Path::new(p)))
        .collect::<anyhow::Result<Vec<_>>>()?;
    let settings = serde_json::to_string(&(
        env!("CARGO_PKG_VERSION"),
        logic,
        multimap,
        umi_ext,
        onefilepercell,
        &exincounter.cellbarcode_str,
        &exincounter.umibarcode_str,
        sample_tag,
        cb_is_integer,
        putative_cell_tag.unwrap_or(""),
        counting.min_molecules,
        !counting.no_sample_prefix,
        provenance,
    ))?;
    let gem = if exincounter.filter_mode {
        gem_grp
    } else {
        String::new()
    };
    let metadata = Metadata::from_counter(&exincounter, gem, identities, settings)?;
    let root = counting
        .resume_from
        .clone()
        .or_else(|| counting.checkpoint_dir.clone())
        .unwrap_or_else(|| Path::new(&outputfolder).join(format!("{sampleid}.counts")));
    let mut checkpoint = if counting.resume_from.is_some() {
        Checkpoint::resume_with_budget(&root, &metadata, || {
            resource_budget
                .current_safe_capacity_bytes()
                .min(requested_count_bytes)
        })?
    } else {
        Checkpoint::create(&root, metadata)?
    };
    log::info!("Persistent counting checkpoint: {}", root.display());
    let mut checkpoint_commits = checkpoint.manifest.batches.len() as u64;
    let count_baseline = crate::telemetry::process_memory_kib()
        .0
        .unwrap_or_default()
        .saturating_mul(1024);
    let count_snapshot = resource_budget.snapshot(count_baseline);
    let count_bytes = requested_count_bytes
        .min(usize::try_from(count_snapshot.safe_batch_capacity_bytes).unwrap_or(usize::MAX));
    anyhow::ensure!(
        count_bytes > 0,
        "shared memory budget leaves no capacity for counting"
    );
    telemetry_best_effort(telemetry, |telemetry| {
        telemetry.resource_budget(
            "counting",
            &count_snapshot,
            u64::try_from(count_bytes).unwrap_or(u64::MAX),
        )
    });
    for (source, bam) in bamfile_cellsorted.iter().enumerate() {
        if checkpoint.manifest.sources[source].complete {
            continue;
        }
        let offset = checkpoint.manifest.sources[source].offset;
        if telemetry.is_some() {
            let mut commits = checkpoint_commits;
            {
                let mut progress = |stats| {
                    telemetry_best_effort(telemetry, |telemetry| {
                        telemetry.count_progress(source, commits, stats)
                    });
                    if stats.batch_committed {
                        commits += 1;
                    }
                    Ok(())
                };
                let tail_diagnostics = exincounter
                    .count_stream_with_threads_and_diagnostics_with_budget(
                        bam,
                        multimap,
                        counting.cell_batch_size,
                        offset,
                        requested_count_bytes,
                        counting.count_threads,
                        || resource_budget.current_safe_capacity_bytes(),
                        Some(&mut progress),
                        |parts, next, diagnostics| {
                            checkpoint.commit_batch_parts_with_diagnostics(
                                source,
                                next,
                                &parts,
                                &diagnostics,
                            )?;
                            log::info!(
                                "Committed count batch {} ({} cells)",
                                checkpoint.manifest.batches.len(),
                                parts.iter().map(|(_, keys)| keys.len()).sum::<usize>()
                            );
                            Ok(())
                        },
                    )?;
                checkpoint.finish_source_with_diagnostics(source, &tail_diagnostics)?;
            }
            checkpoint_commits = commits;
        } else {
            let tail_diagnostics = exincounter
                .count_stream_with_threads_and_diagnostics_with_budget(
                    bam,
                    multimap,
                    counting.cell_batch_size,
                    offset,
                    requested_count_bytes,
                    counting.count_threads,
                    || resource_budget.current_safe_capacity_bytes(),
                    None,
                    |parts, next, diagnostics| {
                        checkpoint.commit_batch_parts_with_diagnostics(
                            source,
                            next,
                            &parts,
                            &diagnostics,
                        )?;
                        log::info!(
                            "Committed count batch {} ({} cells)",
                            checkpoint.manifest.batches.len(),
                            parts.iter().map(|(_, keys)| keys.len()).sum::<usize>()
                        );
                        Ok(())
                    },
                )?;
            checkpoint.finish_source_with_diagnostics(source, &tail_diagnostics)?;
        }
        telemetry_best_effort(telemetry, |telemetry| {
            telemetry.source_complete(source, checkpoint.manifest.batches.len())
        });
    }
    telemetry_phase(telemetry, "counting", &mut phase_started)?;
    // Annotation and barcode buffers are not needed by checkpoint-backed export.
    drop(exincounter);
    let output_baseline = crate::telemetry::process_memory_kib()
        .0
        .unwrap_or_default()
        .saturating_mul(1024);
    let output_snapshot = resource_budget.snapshot(output_baseline);
    telemetry_best_effort(telemetry, |telemetry| {
        telemetry.resource_budget(
            "output",
            &output_snapshot,
            output_snapshot.safe_batch_capacity_bytes,
        )
    });
    crate::commands::write_output::export_with_budget(
        &checkpoint,
        Path::new(&outputfolder),
        &sampleid,
        output_format,
        || resource_budget.current_safe_capacity_bytes(),
    )?;
    telemetry_phase(telemetry, "output", &mut phase_started)?;

    let _ = additional_ca; // float col attrs not yet supported by hdf5-pure-rust string-only API

    log::info!("Terminated successfully!");
    telemetry_best_effort(telemetry, Telemetry::complete);
    Ok(())
}

/// Stub that errors when the crate is built without the `bam` feature.
///
/// Recompile with `cargo build --features bam` to enable BAM support.
#[cfg(not(feature = "bam"))]
pub fn run_inner(
    _bamfile: &[String],
    _gtffile: &str,
    _bcfile: Option<&str>,
    _outputfolder: Option<&str>,
    _sampleid: Option<&str>,
    _repmask: Option<&str>,
    _onefilepercell: bool,
    _logic: &str,
    _without_umi: bool,
    _umi_extension: &str,
    _multimap: bool,
    _samtools_threads: usize,
    _samtools_memory: usize,
    _dump: &str,
    _loom_numeric_dtype: &str,
    _additional_ca: &[(&str, Vec<f32>)],
    cb_tag: Option<&str>,
    ub_tag: Option<&str>,
    sample_tag: Option<&str>,
    output_format: &str,
    _cb_is_integer: bool,
    _putative_cell_tag: Option<&str>,
) -> anyhow::Result<()> {
    anyhow::bail!("BAM support required. Recompile with: cargo build --features bam")
}

#[cfg(not(feature = "bam"))]
pub(crate) fn run_inner_with_options(
    bamfile: &[String],
    gtffile: &str,
    bcfile: Option<&str>,
    outputfolder: Option<&str>,
    sampleid: Option<&str>,
    repmask: Option<&str>,
    onefilepercell: bool,
    logic: &str,
    without_umi: bool,
    umi_extension: &str,
    multimap: bool,
    samtools_threads: usize,
    samtools_memory: usize,
    dump: &str,
    loom_numeric_dtype: &str,
    additional_ca: &[(&str, Vec<f32>)],
    cb_tag: Option<&str>,
    ub_tag: Option<&str>,
    sample_tag: Option<&str>,
    output_format: &str,
    _cb_is_integer: bool,
    _putative_cell_tag: Option<&str>,
    counting: &CountingOptions,
    _telemetry: &mut Option<Telemetry>,
) -> anyhow::Result<()> {
    anyhow::bail!("BAM support required. Recompile with: cargo build --features bam")
}

#[cfg(feature = "bam")]
fn telemetry_phase(
    telemetry: &mut Option<Telemetry>,
    phase: &str,
    phase_started: &mut Instant,
) -> anyhow::Result<()> {
    telemetry_best_effort(telemetry, |telemetry| {
        telemetry.phase(phase, phase_started.elapsed())
    });
    *phase_started = Instant::now();
    Ok(())
}

#[cfg(feature = "bam")]
fn telemetry_best_effort(
    telemetry: &mut Option<Telemetry>,
    write_event: impl FnOnce(&mut Telemetry) -> anyhow::Result<()>,
) {
    let error = telemetry
        .as_mut()
        .and_then(|telemetry| write_event(telemetry).err());
    if let Some(error) = error {
        log::warn!("Telemetry disabled after write error: {error:#}");
        *telemetry = None;
    }
}

/// Count logical CPU cores by counting `processor` entries in `/proc/cpuinfo`.
///
/// Falls back to 1 when `/proc/cpuinfo` is unavailable (non-Linux systems).
#[cfg(feature = "bam")]
fn num_cpus() -> usize {
    let affinity = std::thread::available_parallelism()
        .map(usize::from)
        .unwrap_or(1);
    ["SLURM_CPUS_PER_TASK", "SLURM_CPUS_ON_NODE"]
        .iter()
        .filter_map(|name| std::env::var(name).ok()?.parse::<usize>().ok())
        .fold(affinity, usize::min)
        .max(1)
}

/// Validate the `--dtype` value for loom layer datasets.
///
/// Only `"uint32"` (default, lossless) and `"uint16"` (narrower, saturates at
/// 65535) are supported. Any other value — including typos like `"unit32"` —
/// is rejected rather than silently coerced.
#[cfg(feature = "bam")]
fn validate_loom_dtype(dtype: &str) -> anyhow::Result<()> {
    if matches!(dtype, "uint16" | "uint32") {
        Ok(())
    } else {
        bail!("Invalid --dtype '{dtype}'. Supported values: \"uint32\" (default) or \"uint16\".")
    }
}

/// Validate the `--output-format` value.
///
/// Only `"h5ad"` (default, AnnData), `"loom"`, and `"both"` are supported. Any
/// other value is rejected rather than silently coerced.
#[cfg(feature = "bam")]
fn validate_output_format(format: &str) -> anyhow::Result<()> {
    if matches!(format, "h5ad" | "loom" | "both") {
        Ok(())
    } else {
        bail!(
            "Invalid --output-format '{format}'. Supported values: \"h5ad\" (default), \
             \"loom\", or \"both\"."
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use std::time::Duration;
    use tempfile::NamedTempFile;

    // ── id_generator ──────────────────────────────────────────────────────────

    #[test]
    fn id_generator_length() {
        for size in [5, 6, 10] {
            assert_eq!(id_generator(size).len(), size);
        }
    }

    #[test]
    fn id_generator_charset() {
        let id = id_generator(1000);
        assert!(id
            .chars()
            .all(|c| c.is_ascii_uppercase() || c.is_ascii_digit()));
    }

    #[test]
    fn id_generator_zero_length() {
        assert_eq!(id_generator(0), "");
    }

    // ── num_cpus ──────────────────────────────────────────────────────────────

    #[test]
    #[cfg(feature = "bam")]
    fn num_cpus_returns_at_least_one() {
        assert!(num_cpus() >= 1);
    }

    #[test]
    #[cfg(all(feature = "bam", target_os = "linux"))]
    fn telemetry_write_failure_disables_telemetry_without_aborting_work() {
        let mut telemetry = Some(Telemetry::open(Path::new("/dev/full")).unwrap());
        telemetry_best_effort(&mut telemetry, |t| t.phase("test", Duration::ZERO));
        assert!(telemetry.is_none());
    }

    // ── barcode parsing (gem_grp logic extracted for testing) ─────────────────

    fn parse_gem_grp(bcs: &[&str]) -> String {
        let suffixes: std::collections::HashSet<&str> = bcs
            .iter()
            .copied()
            .filter(|bc| bc.contains('-'))
            .map(|bc| bc.split('-').last().unwrap_or(bc))
            .collect();
        match suffixes.len() {
            0 => String::new(),
            1 => format!("-{}", suffixes.iter().next().unwrap()),
            _ => "x".to_string(),
        }
    }

    fn parse_bcset(bcs: &[&str]) -> std::collections::HashSet<String> {
        bcs.iter()
            .map(|bc| bc.splitn(2, '-').next().unwrap_or(bc).to_string())
            .collect()
    }

    #[test]
    fn gem_grp_single_suffix_extracts_dash_suffix() {
        let bcs = ["ACGT-1", "TTTT-1", "GGGG-1"];
        assert_eq!(parse_gem_grp(&bcs), "-1");
    }

    #[test]
    fn gem_grp_multiple_suffixes_returns_x() {
        let bcs = ["ACGT-1", "TTTT-2"];
        assert_eq!(parse_gem_grp(&bcs), "x");
    }

    #[test]
    fn gem_grp_no_suffix_returns_empty_group() {
        let bcs = ["ACGTACGT", "TTTTGGGG"];
        assert_eq!(parse_gem_grp(&bcs), "");
    }

    #[test]
    fn gem_grp_bare_barcodes_carry_no_group_suffix() {
        // BD Rhapsody lists integer cell-label indexes; the whole entry is the
        // barcode, and no `-N` GEM group exists to append to CellIDs.
        let bcs = ["1", "2", "3"];
        assert_eq!(parse_gem_grp(&bcs), "");
        let set = parse_bcset(&bcs);
        assert_eq!(
            set,
            HashSet::from(["1".to_string(), "2".to_string(), "3".to_string()])
        );
    }

    #[test]
    fn bcset_strips_gem_group_suffix() {
        let bcs = ["ACGT-1", "TTTT-1"];
        let set = parse_bcset(&bcs);
        assert!(set.contains("ACGT"));
        assert!(set.contains("TTTT"));
        assert!(!set.iter().any(|s| s.contains('-')));
    }

    #[test]
    fn bcset_no_suffix_keeps_full_barcode() {
        let bcs = ["ACGTACGT"];
        let set = parse_bcset(&bcs);
        assert!(set.contains("ACGTACGT"));
    }

    // ── sampleid auto-generation ──────────────────────────────────────────────

    fn derive_sampleid(bamfile: &[&str], multi: bool, onefilepercell: bool) -> String {
        let stem0 = Path::new(bamfile[0])
            .file_stem()
            .unwrap_or_default()
            .to_string_lossy()
            .to_string();
        if multi && !onefilepercell {
            let full_name: String = bamfile
                .iter()
                .map(|f| {
                    Path::new(f)
                        .file_stem()
                        .unwrap_or_default()
                        .to_string_lossy()
                        .to_string()
                })
                .collect::<Vec<_>>()
                .join("_");
            if full_name.len() > 50 {
                format!("multi_input_{stem0}_XXXXX")
            } else {
                format!("multi_input_{full_name}_and_others_XXXXX")
            }
        } else if multi && onefilepercell {
            format!("onefilepercell_{stem0}_XXXXX")
        } else {
            format!("{stem0}_XXXXX")
        }
    }

    #[test]
    fn sampleid_single_bam_uses_stem() {
        let id = derive_sampleid(&["path/to/sample.bam"], false, false);
        assert!(id.starts_with("sample_"), "got: {id}");
    }

    #[test]
    fn sampleid_multi_bam_uses_multi_prefix() {
        let id = derive_sampleid(&["a.bam", "b.bam"], true, false);
        assert!(id.starts_with("multi_input_"), "got: {id}");
    }

    #[test]
    fn sampleid_onefilepercell_uses_onefilepercell_prefix() {
        let id = derive_sampleid(&["cell1.bam", "cell2.bam"], true, true);
        assert!(id.starts_with("onefilepercell_"), "got: {id}");
    }

    // ── load_mapping_tsv (dropest_bc_correct) ─────────────────────────────────

    #[test]
    fn load_mapping_tsv_parses_two_column_tsv() {
        let mut f = NamedTempFile::new().unwrap();
        writeln!(f, "ORIGBC1\tCORRBC1").unwrap();
        writeln!(f, "ORIGBC2\tCORRBC2").unwrap();
        let map =
            crate::commands::dropest_bc_correct::load_mapping_tsv_pub(f.path().to_str().unwrap())
                .unwrap();
        assert_eq!(map.get("ORIGBC1").map(|s| s.as_str()), Some("CORRBC1"));
        assert_eq!(map.get("ORIGBC2").map(|s| s.as_str()), Some("CORRBC2"));
    }

    #[test]
    fn load_mapping_tsv_skips_blank_lines() {
        let mut f = NamedTempFile::new().unwrap();
        writeln!(f, "A\tB").unwrap();
        writeln!(f, "").unwrap();
        writeln!(f, "C\tD").unwrap();
        let map =
            crate::commands::dropest_bc_correct::load_mapping_tsv_pub(f.path().to_str().unwrap())
                .unwrap();
        assert_eq!(map.len(), 2);
    }

    #[test]
    fn load_mapping_tsv_missing_file_returns_error() {
        let result =
            crate::commands::dropest_bc_correct::load_mapping_tsv_pub("/nonexistent/path.tsv");
        assert!(result.is_err());
    }

    // ── --cb-tag / --ub-tag CLI parsing ───────────────────────────────────────

    /// Thin wrapper so RunArgs (which derives Args, not Parser) can be parsed
    /// from a command-line slice in tests.
    #[derive(clap::Parser)]
    struct RunWrapper {
        #[command(flatten)]
        inner: RunArgs,
    }

    fn parse_run_args(argv: &[&str]) -> RunArgs {
        use clap::Parser;
        RunWrapper::try_parse_from(argv).unwrap().inner
    }

    #[test]
    fn cb_ub_tag_flags_parse_explicit_values() {
        let args = parse_run_args(&[
            "cmd",
            "sample.bam",
            "ref.gtf",
            "--cb-tag",
            "CR",
            "--ub-tag",
            "UR",
        ]);
        assert_eq!(args.cb_tag.as_deref(), Some("CR"));
        assert_eq!(args.ub_tag.as_deref(), Some("UR"));
    }

    #[test]
    fn cb_ub_tag_flags_default_to_none() {
        let args = parse_run_args(&["cmd", "sample.bam", "ref.gtf"]);
        assert!(args.cb_tag.is_none());
        assert!(args.ub_tag.is_none());
    }

    #[test]
    fn cb_tag_only_leaves_ub_tag_none() {
        let args = parse_run_args(&["cmd", "sample.bam", "ref.gtf", "--cb-tag", "GE"]);
        assert_eq!(args.cb_tag.as_deref(), Some("GE"));
        assert!(args.ub_tag.is_none());
    }

    // ── peek-skip condition ───────────────────────────────────────────────────

    fn should_skip_peek(cb_tag: Option<&str>, ub_tag: Option<&str>) -> bool {
        cb_tag.is_some() && ub_tag.is_some()
    }

    #[test]
    fn peek_skipped_when_both_tags_provided() {
        assert!(should_skip_peek(Some("CR"), Some("UR")));
    }

    #[test]
    fn peek_runs_when_only_cb_tag_provided() {
        assert!(!should_skip_peek(Some("CR"), None));
    }

    #[test]
    fn peek_runs_when_only_ub_tag_provided() {
        assert!(!should_skip_peek(None, Some("UR")));
    }

    #[test]
    fn peek_runs_when_no_tags_provided() {
        assert!(!should_skip_peek(None, None));
    }

    // ── loom dtype validation ─────────────────────────────────────────────────

    #[test]
    #[cfg(feature = "bam")]
    fn validate_loom_dtype_accepts_uint32() {
        assert!(validate_loom_dtype("uint32").is_ok());
    }

    #[test]
    #[cfg(feature = "bam")]
    fn validate_loom_dtype_accepts_uint16() {
        assert!(validate_loom_dtype("uint16").is_ok());
    }

    #[test]
    #[cfg(feature = "bam")]
    fn validate_loom_dtype_rejects_unknown() {
        // Typos and unsupported widths must be rejected, not silently coerced.
        for bad in ["uint8", "unit32", "float32", "u32", ""] {
            assert!(
                validate_loom_dtype(bad).is_err(),
                "expected '{bad}' to be rejected"
            );
        }
    }

    // ── sample-tag demultiplexing: composite cell-key → CellID / SampleID ──────
    //
    // Mirrors the inline logic in `run_inner` that splits each "{sample}|{bc}"
    // counting key into a CellID and a SampleID. Kept in sync by hand, in the
    // same test-only style as `parse_gem_grp` / `derive_sampleid` above.

    fn derive_cellids(
        all_bcs: &[&str],
        sampleid: &str,
        gem_grp: &str,
    ) -> (Vec<String>, Vec<String>, bool) {
        let mut cell_ids = Vec::new();
        let mut sample_ids = Vec::new();
        let mut any_sample = false;
        for key in all_bcs {
            let (sample, bc) = key.split_once('|').unwrap_or(("", key));
            if sample.is_empty() {
                cell_ids.push(format!("{sampleid}:{bc}{gem_grp}"));
            } else {
                any_sample = true;
                cell_ids.push(format!("{sampleid}_{sample}:{bc}{gem_grp}"));
            }
            sample_ids.push(sample.to_string());
        }
        (cell_ids, sample_ids, any_sample)
    }

    #[test]
    fn cellid_single_sample_keeps_legacy_format() {
        // sample empty → unchanged CellID, no SampleID attr written.
        let (cell_ids, sample_ids, any_sample) =
            derive_cellids(&["|ACGT", "|TTTT"], "mysample", "-1");
        assert_eq!(cell_ids, vec!["mysample:ACGT-1", "mysample:TTTT-1"]);
        assert_eq!(sample_ids, vec!["", ""]);
        assert!(!any_sample);
    }

    #[test]
    fn cellid_multi_sample_folds_sample_into_id() {
        let (cell_ids, sample_ids, any_sample) =
            derive_cellids(&["S1|ACGT", "S2|ACGT"], "mysample", "");
        // Same barcode in two samples must yield distinct CellIDs (no collision).
        assert_eq!(cell_ids, vec!["mysample_S1:ACGT", "mysample_S2:ACGT"]);
        assert_ne!(cell_ids[0], cell_ids[1]);
        assert_eq!(sample_ids, vec!["S1", "S2"]);
        assert!(any_sample);
    }

    #[test]
    fn cellid_multi_sample_preserves_gem_group_suffix() {
        let (cell_ids, _, _) = derive_cellids(&["S1|ACGT"], "mysample", "-1");
        assert_eq!(cell_ids, vec!["mysample_S1:ACGT-1"]);
    }
}
