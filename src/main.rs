use clap::{Parser, Subcommand};

#[derive(Parser)]
#[command(
    name = "scindere",
    about = "Resource-aware RNA splicing quantification for single-cell transcriptomics",
    version
)]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand)]
#[allow(clippy::large_enum_variant)] // Keep Clap's short-lived argument values inline.
enum Commands {
    Run(scindere::commands::run::RunArgs),
    Inspect(scindere::commands::inspect::InspectArgs),
    Run10x(scindere::commands::run10x::Run10xArgs),
    #[command(name = "runbd", alias = "run-bd")]
    RunBd(scindere::commands::runbd::RunBdArgs),
    WriteOutput(scindere::commands::write_output::WriteOutputArgs),
}

fn main() -> anyhow::Result<()> {
    let cli = Cli::parse();
    let verbose = match &cli.command {
        Commands::Run(a) => a.verbose,
        Commands::Inspect(a) => a.verbose,
        Commands::Run10x(a) => a.verbose,
        Commands::RunBd(a) => a.verbose,
        Commands::WriteOutput(a) => a.verbose,
    };
    let level = if verbose {
        log::LevelFilter::Debug
    } else {
        log::LevelFilter::Info
    };
    env_logger::builder().filter_level(level).init();
    match cli.command {
        Commands::Run(args) => scindere::commands::run::run(args),
        Commands::Inspect(args) => scindere::commands::inspect::inspect(args),
        Commands::Run10x(args) => scindere::commands::run10x::run10x(args),
        Commands::RunBd(args) => scindere::commands::runbd::runbd(args),
        Commands::WriteOutput(args) => scindere::commands::write_output::write_output(args),
    }
}
