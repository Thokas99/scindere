use crate::count_checkpoint::Checkpoint;
use anyhow::{ensure, Context, Result};
use clap::Args;
use std::io::Write;
use std::path::{Path, PathBuf};

#[derive(Args)]
pub struct WriteOutputArgs {
    pub checkpoint_dir: PathBuf,
    #[arg(short, long)]
    pub outputfolder: Option<PathBuf>,
    #[arg(short = 'e', long)]
    pub sampleid: Option<String>,
    #[arg(long, default_value = "h5ad", value_parser = ["h5ad", "loom", "both"])]
    pub output_format: String,
    #[arg(short, long)]
    pub verbose: bool,
}
pub fn write_output(args: WriteOutputArgs) -> Result<()> {
    let checkpoint = Checkpoint::open(&args.checkpoint_dir)?;
    let resource_budget = crate::resource_budget::ResourceBudget::discover();
    let folder = args
        .outputfolder
        .as_deref()
        .unwrap_or_else(|| args.checkpoint_dir.parent().unwrap_or(Path::new(".")));
    let sample = args
        .sampleid
        .as_deref()
        .unwrap_or(&checkpoint.manifest.metadata.sample);
    export_with_budget(&checkpoint, folder, sample, &args.output_format, || {
        resource_budget.current_safe_capacity_bytes()
    })
}
pub fn export(checkpoint: &Checkpoint, folder: &Path, sample: &str, format: &str) -> Result<()> {
    export_with_budget(checkpoint, folder, sample, format, || usize::MAX)
}

pub(crate) fn export_with_budget(
    checkpoint: &Checkpoint,
    folder: &Path,
    sample: &str,
    format: &str,
    mut budget_bytes: impl FnMut() -> usize,
) -> Result<()> {
    ensure!(
        matches!(format, "h5ad" | "loom" | "both"),
        "unsupported output format"
    );
    ensure!(
        checkpoint.manifest.complete(),
        "counting checkpoint is incomplete; resume counting first"
    );
    ensure!(
        !sample.is_empty()
            && Path::new(sample).components().count() == 1
            && sample != "."
            && sample != "..",
        "sample ID must be a filename stem"
    );
    std::fs::create_dir_all(folder)?;
    let diagnostics = crate::diagnostics::build_report(checkpoint)?;
    let report_path = folder.join(format!("{sample}.diagnostics.json"));
    write_diagnostics_report(&report_path, &diagnostics.value)?;
    if matches!(format, "h5ad" | "both") {
        let path = folder.join(format!("{sample}.h5ad"));
        log::info!("Streaming H5AD output to {}", path.display());
        crate::count_output::write_h5ad_with_report_with_budget(
            checkpoint,
            &path,
            &diagnostics,
            &mut budget_bytes,
        )?;
    }
    if matches!(format, "loom" | "both") {
        let path = folder.join(format!("{sample}.loom"));
        log::info!("Streaming loom output to {}", path.display());
        crate::count_output::write_loom_with_report_with_budget(
            checkpoint,
            &path,
            &diagnostics,
            &mut budget_bytes,
        )?;
    }
    log::info!(
        "Count checkpoints retained at {}",
        checkpoint.root.display()
    );
    Ok(())
}

fn write_diagnostics_report(path: &Path, report: &serde_json::Value) -> Result<()> {
    let name = path
        .file_name()
        .context("diagnostics report needs a filename")?;
    let partial = path.with_file_name(format!(
        "{}.partial-{:016x}",
        name.to_string_lossy(),
        rand::random::<u64>()
    ));
    let mut file = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&partial)?;
    serde_json::to_writer_pretty(&mut file, report)?;
    file.write_all(b"\n")?;
    file.sync_all()?;
    std::fs::rename(&partial, path)?;
    std::fs::File::open(path.parent().unwrap_or(Path::new(".")))?.sync_all()?;
    Ok(())
}
