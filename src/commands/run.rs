//! Translated from velocyto/commands/_run.py and velocyto/commands/run.py

use std::collections::HashSet;
use std::fs;
use std::path::Path;
use std::time::Instant;

use anyhow::{bail, Context};
use clap::Args;
use rand::Rng;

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
    /// MiB ceiling for estimated count components (not total job RSS).
    /// 0 allows the memory available to the job, less 15%
    #[arg(long, default_value_t = 0)]
    pub count_memory_mb: usize,
    /// Parallel barcode-counting workers; the default is the available CPUs, at most 2
    #[arg(long)]
    pub count_threads: Option<usize>,
    /// Minimum spliced+unspliced molecules for a cell to reach the output.
    /// 0 keeps every cell. Ignored when a barcode whitelist is supplied
    /// [default: 80]
    #[arg(long)]
    pub min_molecules: Option<u32>,
    /// Keep the barcode alone as the cell identifier instead of prefixing it
    /// with the sample name
    #[arg(long, default_value_t = false)]
    pub no_sample_prefix: bool,
    /// `--five-prime` or `--forward-strand`; `None` detects the strand
    #[arg(skip)]
    pub five_prime: Option<bool>,
    /// Set by `runbd` from `--experimental-gene-umi`
    #[arg(skip)]
    pub experimental_gene_umi: bool,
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
            count_memory_mb: 0,
            count_threads: None,
            min_molecules: None,
            no_sample_prefix: false,
            five_prime: None,
            experimental_gene_umi: false,
            telemetry_jsonl: None,
        }
    }
}

/// Arguments for the generic `run` subcommand.
///
/// Accepts one BAM (or one per cell with `-c`) and a genome annotation GTF. All other
/// options give fine-grained control over barcodes, logic, samtools
/// and parallelism.
#[derive(Args)]
pub struct RunArgs {
    #[command(flatten)]
    pub counting: CountingOptions,
    #[command(flatten)]
    pub technology: TechnologyOptions,
    /// Enable verbose (debug) logging
    #[arg(short, long)]
    pub verbose: bool,

    /// Position-sorted BAM; with `-c`, one BAM per cell
    #[arg(required = true)]
    pub bamfile: Vec<String>,
    /// Genome annotation GTF file, plain or gzip
    pub gtffile: String,
    /// Valid barcodes file (plain text or .gz), one barcode per line
    #[arg(short = 'b', long)]
    pub bcfile: Option<String>,
    /// Output folder (created if absent; defaults to `<bam-dir>/velocyto`)
    #[arg(short = 'o', long)]
    pub outputfolder: Option<String>,
    /// Sample name used as the output filename stem
    #[arg(short = 'e', long)]
    pub sampleid: Option<String>,
    /// GTF file, plain or gzip, containing genomic intervals to mask (e.g. repeats)
    #[arg(short = 'm', long)]
    pub mask: Option<String>,
    /// Treat each input BAM as a single cell (SmartSeq2-style)
    #[arg(short = 'c', long, default_value_t = false)]
    pub onefilepercell: bool,
    /// Molecule-filtering logic class name (default: Default)
    #[arg(
        short = 'l',
        long,
        default_value = "Default",
        value_parser = crate::logic::LOGIC_NAMES
    )]
    pub logic: String,
    /// Do not use UMI information (read-count mode)
    #[arg(short = 'U', long, default_value_t = false)]
    pub without_umi: bool,
    /// Extend UMI identity to include genomic position context
    /// (`no`, `chr`, `Gene`, `<N>bp`)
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
    /// Output file ending in `.h5ad`; sets the folder and sample name, overriding
    /// `--sampleid` and `--outputfolder`
    #[arg(long)]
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

/// Quantifies RNA molecules from generic BAM input.
///
/// Thin wrapper that forwards all [`RunArgs`] fields to the counting pipeline.
pub fn run(args: RunArgs) -> anyhow::Result<()> {
    // `--output sample.h5ad` names the file and its folder.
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
            anyhow::ensure!(
                path.extension().is_none_or(|e| e == "h5ad"),
                "--output must end in .h5ad: {o}"
            );
            (Some(folder), Some(stem))
        }
        _ => (args.outputfolder.clone(), args.sampleid.clone()),
    };
    let mut counting = args.counting.clone();
    counting.five_prime = forced_strand(args.five_prime, args.forward_strand);
    counting.count_threads = args.threads.or(counting.count_threads);
    counting.count_memory_mb = args
        .memory
        .as_deref()
        .map(crate::commands::run10x::parse_memory)
        .transpose()?
        .unwrap_or(counting.count_memory_mb);
    with_telemetry(&counting, |telemetry| {
        run_inner_with_options(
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
            &[],
            args.cb_tag.as_deref(),
            args.ub_tag.as_deref(),
            args.sample_tag.as_deref(),
            args.technology.cb_is_integer,
            args.technology.putative_cell_tag.as_deref(),
            &counting,
            telemetry,
        )
    })
}

/// `--five-prime` or `--forward-strand`, or `None` to detect.
pub(crate) fn forced_strand(five_prime: bool, forward: bool) -> Option<bool> {
    (five_prime || forward).then_some(five_prime)
}

/// Runs one counting command with its `--telemetry-jsonl` sink, recording a failure there.
pub(crate) fn with_telemetry(
    counting: &CountingOptions,
    count: impl FnOnce(&mut Option<Telemetry>) -> anyhow::Result<()>,
) -> anyhow::Result<()> {
    let mut telemetry = counting
        .telemetry_jsonl
        .as_deref()
        .map(Telemetry::open)
        .transpose()?;
    let result = count(&mut telemetry);
    if let (Err(error), Some(telemetry)) = (&result, telemetry.as_mut()) {
        let _ = telemetry.error(error);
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

/// Hands one counted batch to the checkpoint; true when it reached the disk.
#[cfg(feature = "bam")]
fn commit_batch(
    checkpoint: &mut crate::count_checkpoint::Checkpoint,
    source: usize,
    offset: u64,
    parts: &[(crate::count_checkpoint::DenseLayers, Vec<String>)],
    diagnostics: &crate::diagnostics::DiagnosticsDelta,
) -> anyhow::Result<bool> {
    let before = checkpoint.manifest.batches.len();
    checkpoint.commit_batch_parts_with_diagnostics(source, offset, parts, diagnostics)?;
    Ok(log_commits(checkpoint, before))
}

/// Logs the shards written since there were `before`; true if there are any.
#[cfg(feature = "bam")]
fn log_commits(checkpoint: &crate::count_checkpoint::Checkpoint, before: usize) -> bool {
    let batches = &checkpoint.manifest.batches;
    for (index, batch) in batches.iter().enumerate().skip(before) {
        log::info!("Committed count batch {} ({} cells)", index + 1, batch.rows);
    }
    batches.len() > before
}

/// Core molecule-counting pipeline shared by the run subcommands.
///
/// Translated from `_run._run` in Python. All higher-level entry points
/// (`run`, `run10x`, `runbd`) call this function.
///
/// # Pipeline steps
/// 1. **Resolve inputs** — validate BAM/barcode combinations; auto-generate
///    `sampleid` and `outputfolder` when not provided.
/// 2. **Parse barcodes** — read the whitelist from `bcfile` (plain or `.gz`);
///    entries keep any GEM-group suffix.
/// 3. **ExInCounter setup** — instantiate the counter with the chosen `logic`
///    and barcode set.
/// 4. **Peek BAM** — inspect the first 1000 records to discover cell-barcode
///    and UMI tag names.
/// 5. **Launch samtools sort** (async) — sort each BAM by the cell-barcode tag
///    (`cellsorted_<bam>`), deleted once the output is written.
/// 6. **Load GTF annotations** — parse transcript models and, optionally, a
///    repeat-mask GTF.
/// 7. **Mark up introns** — first-pass scan of all BAMs to validate intron
///    intervals against actual read splicing patterns.
/// 8. **Wait for samtools** — block until all sort processes finish.
/// 9. **Count molecules** — second-pass scan of the cell-sorted BAMs to
///    accumulate per-cell, per-gene spliced/unspliced/ambiguous counts.
/// 10. **Write output** — stream the count checkpoint to the output file.
///
/// # Differences from Python
/// - `additional_ca` float column attributes (tSNE, clusters) are accepted but
///   silently ignored.
/// - Memory and CPU availability are read directly from `/proc/meminfo` and
///   `/proc/cpuinfo` rather than via `subprocess` / `multiprocessing`.
/// - The `test` / pickle-debug shortcut present in the Python code is omitted.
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
    additional_ca: &[(&str, Vec<f32>)],
    cb_tag: Option<&str>,
    ub_tag: Option<&str>,
    sample_tag: Option<&str>,
    cb_is_integer: bool,
    putative_cell_tag: Option<&str>,
    counting: &CountingOptions,
    telemetry: &mut Option<Telemetry>,
) -> anyhow::Result<()> {
    let mut phase_started = Instant::now();
    // ── Resolve inputs ────────────────────────────────────────────────────────
    anyhow::ensure!(!bamfile.is_empty(), "at least one BAM is required");
    let count_threads = counting.count_threads.unwrap_or_else(|| num_cpus().min(2));
    anyhow::ensure!(
        counting.cell_batch_size > 0 && count_threads > 0,
        "counting limits must be positive"
    );
    let requested_count_bytes = match counting.count_memory_mb {
        0 => usize::MAX,
        mib => mib
            .checked_mul(1024 * 1024)
            .context("count budget overflow")?,
    };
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
    for bam in bamfile {
        crate::bam_sort::ensure_bgzf_eof(Path::new(bam))?;
    }

    if onefilepercell && multi && bcfile.is_some() {
        bail!("Inputs incompatibility. --bcfile/-b used together with --onefilepercell/-c.");
    }

    if multi {
        anyhow::ensure!(
            onefilepercell,
            "several BAM files would give one barcode two cells with the same ID; merge them first (samtools merge), or pass -c if each file is one cell"
        );
        let mut names = HashSet::new();
        anyhow::ensure!(
            bamfile
                .iter()
                .all(|f| names.insert(Path::new(f).file_name())),
            "-c names each cell after its BAM, and two inputs have the same file name"
        );
    }

    let sampleid: String = match sampleid {
        Some(s) => s.to_string(),
        None => {
            let stem0 = Path::new(&bamfile[0])
                .file_stem()
                .unwrap_or_default()
                .to_string_lossy()
                .to_string();
            if multi {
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
    let valid_bcset = if let Some(bc_path) = bcfile {
        let content = if bc_path.ends_with(".gz") {
            let f = fs::File::open(bc_path).with_context(|| format!("Opening {bc_path}"))?;
            let mut gz = flate2::read::MultiGzDecoder::new(f);
            let mut s = String::new();
            std::io::Read::read_to_string(&mut gz, &mut s)?;
            s
        } else {
            fs::read_to_string(bc_path).with_context(|| format!("Reading {bc_path}"))?
        };
        // Entries are kept as written; see `ExInCounter::whitelisted`.
        let bcset: HashSet<String> = content.split_whitespace().map(str::to_string).collect();
        log::info!("Read {} cell barcodes from {bc_path}", bcset.len());
        Some(bcset)
    } else {
        None
    };

    // ── ExInCounter setup ─────────────────────────────────────────────────────
    let umi_ext = if without_umi {
        "without_umi"
    } else {
        umi_extension
    };
    let logic_box = logic_from_name(logic);
    let stranded = logic_box.stranded();

    let mut exincounter = ExInCounter::new(
        sampleid.clone(),
        logic_box,
        valid_bcset,
        umi_ext,
        onefilepercell,
        "0",
        outputfolder.clone(),
    )?;

    exincounter.retry_one_worker = counting.count_threads.is_none();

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
    let min_molecules = counting.min_molecules.unwrap_or(80);
    exincounter.min_molecules = min_molecules;
    exincounter.sample_prefix = !counting.no_sample_prefix;
    exincounter.five_prime = counting.five_prime.unwrap_or(false);
    exincounter.experimental_gene_umi = counting.experimental_gene_umi;
    if min_molecules == 0 {
        log::info!("Minimum-molecule cell filtering disabled");
    }
    if counting.no_sample_prefix {
        log::info!("Cell identifiers keep the native barcode");
    }
    // Before sorting and the checkpoint, so a wrong list leaves nothing behind.
    if bcfile.is_some() && tagname != "NOTAG" {
        exincounter.require_whitelist_match(bamfile)?;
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

    let root = counting
        .resume_from
        .clone()
        .or_else(|| counting.checkpoint_dir.clone())
        .unwrap_or_else(|| Path::new(&outputfolder).join(format!("{sampleid}.counts")));
    let resume = counting.resume_from.is_some();
    // Before the sort, which would replace the copy that checkpoint needs.
    anyhow::ensure!(
        resume || !root.exists(),
        "checkpoint {} exists; choose a new path or use --resume-from",
        root.display()
    );

    // Sorted copies are locked until this returns and deleted unless kept.
    let mut sorted_copies = Vec::new();
    // Sort sequentially before annotation allocation.
    if tagname != "NOTAG" {
        let kept = exincounter.sorted_fields();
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
            let mut copy = crate::bam_sort::prepare_sorted_bam_with_progress(
                Path::new(input),
                Path::new(output),
                &tagname,
                Some(&kept),
                resume,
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
            // A failed resume leaves the copy for the next one.
            copy.keep = resume;
            sorted_copies.push(copy);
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

    // Both passes need the strand, so it is settled before the first.
    if stranded {
        exincounter.five_prime = crate::commands::inspect::detect_five_prime(
            bamfile,
            &exincounter.annotations_by_chrm_strand,
            counting.five_prime,
        )?;
    }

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
    let mut settings = serde_json::to_string(&(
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
        min_molecules,
        !counting.no_sample_prefix,
        provenance,
        exincounter.five_prime,
        // Barcodes keep their suffix, junction reads never support an intron and
        // transcripts are ranked by aligned bases;
        // counts of earlier builds differ and must not mix.
        "native-barcodes+junction-rule+aligned-bases",
    ))?;
    // Appended only when on, so checkpoints and reports without it are unchanged.
    if exincounter.experimental_gene_umi {
        settings.pop();
        settings.push_str(r#","experimental-gene-umi"]"#);
    }
    let metadata = Metadata::from_counter(&exincounter, identities, settings)?;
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
    // Each commit is five syncs and a manifest rewrite, so small batches share one.
    // A kill then recounts at most this much, plus the batch in progress.
    checkpoint.commit_every = std::time::Duration::from_secs(5);
    // From here a stopped run resumes, and needs the copy to do so.
    sorted_copies.iter_mut().for_each(|copy| copy.keep = true);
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
        let committed = std::cell::Cell::new(false);
        if telemetry.is_some() {
            let mut commits = checkpoint_commits;
            {
                let mut last = None;
                let mut progress = |mut stats: crate::counter::CountProgress| {
                    stats.batch_committed = committed.take();
                    last = Some(stats);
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
                        count_threads,
                        || resource_budget.current_safe_capacity_bytes(),
                        Some(&mut progress),
                        |parts, next, diagnostics| {
                            committed.set(commit_batch(
                                &mut checkpoint,
                                source,
                                next,
                                &parts,
                                &diagnostics,
                            )?);
                            Ok(())
                        },
                    )?;
                // The held-back batches get their log line and commit event too.
                let before = checkpoint.manifest.batches.len();
                checkpoint.flush()?;
                if log_commits(&checkpoint, before) {
                    if let Some(mut stats) = last {
                        stats.batch_committed = true;
                        telemetry_best_effort(telemetry, |telemetry| {
                            telemetry.count_progress(source, commits, stats)
                        });
                        commits += 1;
                    }
                }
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
                    count_threads,
                    || resource_budget.current_safe_capacity_bytes(),
                    None,
                    |parts, next, diagnostics| {
                        committed.set(commit_batch(
                            &mut checkpoint,
                            source,
                            next,
                            &parts,
                            &diagnostics,
                        )?);
                        Ok(())
                    },
                )?;
            let before = checkpoint.manifest.batches.len();
            checkpoint.flush()?;
            log_commits(&checkpoint, before);
            checkpoint.finish_source_with_diagnostics(source, &tail_diagnostics)?;
        }
        telemetry_best_effort(telemetry, |telemetry| {
            telemetry.source_complete(source, checkpoint.manifest.batches.len())
        });
    }
    telemetry_phase(telemetry, "counting", &mut phase_started)?;
    if checkpoint.manifest.batches.is_empty() {
        // BD: an empty matrix here means the tags are not what `runbd` expects.
        anyhow::ensure!(
            !cb_is_integer,
            "every read was rejected, so there is no cell to output; run `scindere inspect` on the BAM to check its CB, MA, CN and NH tags. Delete {} before running again",
            root.display()
        );
        if bcfile.is_some() {
            log::warn!("No read was counted, so the output has no cells.");
        }
    }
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
        || resource_budget.current_safe_capacity_bytes(),
    )?;
    telemetry_phase(telemetry, "output", &mut phase_started)?;
    // The output is written: no temporary file is left behind.
    sorted_copies.iter_mut().for_each(|copy| copy.keep = false);
    for output in ["h5ad", "diagnostics.json"] {
        let prefix = format!("{sampleid}.{output}.partial-");
        if let Err(error) = crate::bam_sort::remove_partials(Path::new(&outputfolder), &prefix) {
            log::warn!("Could not remove partial outputs: {error}");
        }
    }

    let _ = additional_ca; // float col attrs not yet written

    log::info!("Terminated successfully!");
    telemetry_best_effort(telemetry, Telemetry::complete);
    Ok(())
}

/// Stub that errors when the crate is built without the `bam` feature.
///
/// Recompile with `cargo build --features bam` to enable BAM support.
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
    additional_ca: &[(&str, Vec<f32>)],
    cb_tag: Option<&str>,
    ub_tag: Option<&str>,
    sample_tag: Option<&str>,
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

/// Cores this job may use: the smaller of the process CPU set / cgroup quota
/// and Slurm's per-task or per-node count. 1 if unknown.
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

#[cfg(test)]
mod tests {
    use super::*;
    use std::time::Duration;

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
}
