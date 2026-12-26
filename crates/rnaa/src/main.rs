//! Command dispatch; workflow and storage logic live in dedicated modules.
use clap::Parser;
mod analysis;
mod bootstrap;
mod cli;
mod command_metrics;
mod context;
mod doctor;
mod export;
mod failures;
mod ingest;
mod lineage;
mod metadata;
mod progress;
mod project;
mod quality;
mod reference;
mod report;
mod resources;
mod run_state;
mod status;
mod storage;
#[cfg(test)]
mod test_support;
use crate::analysis::corr::cmd_corr;
use crate::analysis::de::{cmd_deseq2, cmd_normalize};
use crate::bootstrap::{init_logging, open_project, resolve_root};
use crate::cli::{Cli, Commands, JobsCommand};
use crate::ingest::{cmd_download, cmd_quant, cmd_run};
use crate::project::{cmd_add, cmd_init, cmd_refs, cmd_resolve};
use crate::quality::cmd_qc;
use crate::status::cmd_status;
use anyhow::{Result, bail};
use std::io::{self, BufWriter, Write};

fn print_json(value: &impl serde::Serialize) -> Result<()> {
    let mut output = BufWriter::new(io::stdout().lock());
    serde_json::to_writer_pretty(&mut output, value)?;
    writeln!(output)?;
    output.flush()?;
    Ok(())
}

fn main() {
    #[cfg(unix)]
    if let Some(result) = rnaa_storage::subprocess::dispatch_guardian() {
        if let Err(error) = result {
            eprintln!("guardian startup failed: {error:#}");
        }
        std::process::exit(1);
    }
    if let Err(err) = run() {
        eprintln!("error: {err:#}");
        std::process::exit(failures::exit_code(&err));
    }
}

fn run() -> Result<()> {
    let cli = Cli::parse();
    rnaa_storage::enable_connection_reuse();
    let metrics = command_metrics::CommandMetrics::begin(
        cli.command.name(),
        cli.metrics,
        cli.metrics_json.clone(),
    );
    let result = dispatch(cli);
    rnaa_storage::close_idle_connections();
    rnaa_storage::manifest::digest_store::detach();
    if let Some(metrics) = metrics
        && let Err(error) = metrics.finish(&result)
    {
        eprintln!("warning: {error:#}");
    }
    result
}

fn dispatch(cli: Cli) -> Result<()> {
    let root = resolve_root(cli.root)?;
    let log_file = cli.log_file.as_deref();
    let _early_log_guard = if matches!(&cli.command, Commands::Report(_) | Commands::Storage(_)) {
        log_file
            .map(|file| {
                init_logging(
                    &rnaa_storage::ProjectPaths::new(&root),
                    cli.command.name(),
                    Some(file),
                )
            })
            .transpose()?
    } else {
        None
    };
    let command = match cli.command {
        Commands::Init(args) => return cmd_init(&root, args, log_file),
        Commands::Storage(args) => return storage::cmd_storage(&root, args),
        Commands::Doctor { json } => return doctor::run(&root, json),
        Commands::Report(args) => return report::run(&root, args),
        command => command,
    };

    let (paths, db, config) = open_project(&root)?;
    let paths = match command {
        // Ingest pins per worker so it can restore or trash inputs between workers.
        Commands::Download(_) | Commands::Quant(_) | Commands::Run(_) => paths,
        _ => paths.with_generation_heads(&db)?,
    };
    let _log_guard = match command {
        Commands::Lineage(args) => return lineage::inspect(&db, args),
        Commands::Jobs(args) => return cmd_jobs(&db, args),
        _ => init_logging(&paths, command.name(), log_file)?,
    };
    rnaa_storage::manifest::digest_store::attach(&paths.root);

    match command {
        Commands::Add(args) => cmd_add(&paths, &db, args),
        Commands::Resolve(args) => cmd_resolve(&paths, &db, &config, args),
        Commands::Metadata(args) => cmd_metadata(&paths, &db, args),
        Commands::Status { json } => cmd_status(&paths, &db, &config, json),
        Commands::Download(args) => cmd_download(&paths, db, config, args),
        Commands::Refs(args) => cmd_refs(&paths, &db, config, args),
        Commands::Quant(args) => cmd_quant(&paths, &db, config, args),
        Commands::Normalize(args) => cmd_normalize(&paths, &db, config, args),
        Commands::Deseq2(args) => cmd_deseq2(&paths, &db, config, args),
        Commands::Corr(args) => cmd_corr(&paths, &db, config, args),
        Commands::Qc(args) => cmd_qc(&paths, &db, &config, args),
        Commands::Run(args) => cmd_run(&paths, &db, config, args),
        Commands::Export(args) => export::run(&paths, &db, &config, args),
        Commands::Survey(args) => export::survey(&paths, &db, &config, args),
        Commands::Init(_)
        | Commands::Storage(_)
        | Commands::Doctor { .. }
        | Commands::Report(_)
        | Commands::Lineage(_)
        | Commands::Jobs(_) => {
            unreachable!("this command was handled during setup")
        }
    }
}

fn cmd_metadata(
    paths: &rnaa_storage::ProjectPaths,
    db: &rnaa_storage::Database,
    args: cli::MetadataArgs,
) -> Result<()> {
    match args.command {
        cli::MetadataCommand::Refresh { conflicts } => {
            metadata::cmd_refresh(paths, db, conflicts)?;
            println!("metadata\trefreshed");
            Ok(())
        }
        cli::MetadataCommand::Show => {
            let publication = db.metadata_publication()?;
            if let Some(publication) = &publication {
                publication.verify()?;
            }
            print_json(&publication)
        }
    }
}

fn cmd_jobs(db: &rnaa_storage::Database, args: cli::JobsArgs) -> Result<()> {
    match args.command {
        JobsCommand::List { json } => {
            let jobs = db.list_job_attempts(100)?;
            if json {
                print_json(&jobs)?;
            } else {
                println!("attempt_id\tstage\trun\tstate\tfencing_token\towner\tcancel_requested");
                for job in jobs {
                    println!(
                        "{}\t{}\t{}\t{}\t{}\t{}\t{}",
                        job.attempt_id,
                        job.stage,
                        job.run_accession.as_deref().unwrap_or("project"),
                        job.state,
                        job.fencing_token,
                        job.owner,
                        job.cancel_requested
                    );
                }
            }
            Ok(())
        }
        JobsCommand::Cancel { attempt } => {
            if !db.cancel_job(&attempt)? {
                bail!("job {attempt} is not running in this project");
            }
            println!("cancel_requested\t{attempt}");
            Ok(())
        }
    }
}
