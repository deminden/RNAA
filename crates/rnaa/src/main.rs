//! Command dispatch; workflow and storage logic live in dedicated modules.
#[macro_use(println, eprintln)]
extern crate rnaa_runtime;

use clap::Parser;
mod analysis;
mod assay;
mod bootstrap;
mod cli;
mod command_metrics;
mod context;
mod count_limits;
mod design;
mod doctor;
mod export;
mod failures;
mod ingest;
mod lineage;
mod metadata;
mod plan;
mod progress;
mod project;
mod quality;
mod queue;
mod reference;
mod report;
mod resources;
mod run_state;
mod runs;
mod status;
mod storage;
#[cfg(test)]
mod test_support;
use crate::analysis::corr::cmd_corr;
use crate::analysis::de::{cmd_deseq2, cmd_normalize};
use crate::bootstrap::{init_logging, open_project, resolve_root};
use crate::cli::{Cli, Commands, JobsCommand};
use crate::ingest::{cmd_download, cmd_quant, cmd_run};
use crate::project::{cmd_add, cmd_init, cmd_refs, cmd_remove, cmd_resolve};
use crate::quality::cmd_qc;
use crate::status::cmd_status;
use anyhow::{Result, bail};
use rnaa_storage::catalog_home::{Home, Use};
use std::io::{BufWriter, Write};
use std::path::Path;

fn print_json(value: &impl serde::Serialize) -> Result<()> {
    let mut output = BufWriter::new(rnaa_runtime::output::stdout());
    serde_json::to_writer_pretty(&mut output, value)?;
    writeln!(output)?;
    output.flush()?;
    Ok(())
}

fn main() {
    if let Err(err) = run() {
        #[cfg(unix)]
        if failures::wants_fresh_command(&err)
            && !std::env::args_os().any(|argument| argument == "--end-for-memory")
        {
            use std::os::unix::process::CommandExt;
            eprintln!("note: {err:#}");
            if let Ok(program) = std::env::current_exe() {
                // It returns only if the program cannot be started.
                let error = std::process::Command::new(program)
                    .args(std::env::args_os().skip(1))
                    .exec();
                eprintln!("warning: no fresh process: {error}; repeat the command");
            }
        }
        eprintln!("error: {err:#}");
        std::process::exit(failures::exit_code(&err));
    }
}

fn run() -> Result<()> {
    rnaa_storage::signals::note_drain();
    let cli = Cli::parse();
    // An analysis has few long-lived threads that allocate a lot, and is slower with it.
    if matches!(cli.command, Commands::Run(_) | Commands::Quant(_)) {
        rnaa_storage::process_memory::limit_stores();
    }
    rnaa_storage::enable_connection_reuse();
    let metrics = command_metrics::CommandMetrics::begin(
        cli.command.name(),
        cli.metrics,
        cli.metrics_json.clone(),
    );
    let root = cli.root.clone().unwrap_or_else(|| ".".into());
    let mut home = None;
    let result = dispatch(cli, &mut home).map_err(|error| {
        // SQLite reports a lost lock or stale page as an I/O or integrity error.
        let text = format!("{error:#}");
        let catalog = [
            "disk I/O error",
            "disk image is malformed",
            "locking protocol",
        ];
        let in_project = home.as_ref().is_none_or(|home| !home.is_local());
        match rnaa_storage::filesystem::network_warning(&root) {
            Some(warning) if in_project && catalog.iter().any(|known| text.contains(known)) => {
                error.context(warning)
            }
            _ => error,
        }
    });
    if let Err(error) = &result
        && rnaa_storage::catalog_snapshots::is_damage(error)
    {
        eprintln!(
            "note: the project catalog is damaged. `rnaa doctor --repair` puts the newest good copy in its place; downloads and counts are files of their own and stay. `rnaa download`, `quant` and `run` do this by themselves when they start"
        );
    }
    rnaa_storage::close_idle_connections();
    rnaa_storage::manifest::digest_store::detach();
    // The project gets the last state of its catalog, also after an error.
    let result = match (result, home.map_or(Ok(()), Home::leave)) {
        (Ok(()), Err(error)) => Err(error.context("the catalog did not reach the project")),
        (Err(error), Err(also)) => {
            eprintln!("warning: the catalog did not reach the project: {also:#}");
            Err(error)
        }
        (result, Ok(())) => result,
    };
    if let Some(metrics) = metrics
        && let Err(error) = metrics.finish(&result)
    {
        eprintln!("warning: {error:#}");
    }
    result
}

/// What a command does with the catalog of the project, if it needs the project.
fn use_of(command: &Commands) -> Option<Use> {
    let reads = match command {
        Commands::Init(_) | Commands::Doctor { repair: true, .. } => return None,
        Commands::Export(args) if !args.needs_project() => return None,
        Commands::Queue(args) if !queue::needs_project(args) => return None,
        Commands::Storage(args) if !args.command.needs_project() => return None,
        Commands::Storage(args) => args.command.only_reads(),
        Commands::Status { .. }
        | Commands::Runs(_)
        | Commands::Lineage(_)
        | Commands::Report(_)
        | Commands::Doctor { .. } => true,
        Commands::Jobs(args) => matches!(args.command, JobsCommand::List { .. }),
        Commands::Run(args) => args.dry_run,
        Commands::Quant(args) => args.dry_run,
        Commands::Deseq2(args) => args.dry_run,
        _ => false,
    };
    Some(if reads { Use::Read } else { Use::Write })
}

/// Find the catalog before anything opens it.
fn enter_project(root: &Path, command: &Commands, wait: Option<u64>) -> Result<Option<Home>> {
    let Some(use_) = use_of(command) else {
        return Ok(None);
    };
    // These work for hours without anyone who could repair the catalog.
    if use_ == Use::Write && is_unattended(command) {
        doctor::repair_if_damaged(root)?;
    }
    let path = rnaa_storage::ProjectPaths::new(root).config_path;
    // Without a readable configuration, the command itself says so.
    let config = match rnaa_storage::ProjectConfig::load(&path) {
        Err(_) if path.exists() => return Ok(None),
        config => config.unwrap_or_default(),
    };
    let home = match Home::enter(
        root,
        &config,
        command.name(),
        use_,
        wait.map(std::time::Duration::from_secs),
    ) {
        // This command is there to tell what is wrong.
        Err(_) if matches!(command, Commands::Doctor { .. }) => return Ok(None),
        home => home?,
    };
    if let Some(shown) = home.shown() {
        let by = shown.in_use_by.as_deref();
        eprintln!(
            "note: this shows the project as it was {} s ago. It is in use {}",
            shown.age_seconds,
            by.unwrap_or("on a computer that has given no sign for minutes")
        );
    }
    Ok(Some(home))
}

fn is_unattended(command: &Commands) -> bool {
    matches!(
        command,
        Commands::Download(_) | Commands::Quant(_) | Commands::Run(_)
    )
}

fn dispatch(cli: Cli, home: &mut Option<Home>) -> Result<()> {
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
    *home = enter_project(&root, &cli.command, cli.wait)?;
    let command = match cli.command {
        Commands::Init(args) => return cmd_init(&root, args, log_file),
        Commands::Storage(args) => return storage::cmd_storage(&root, args),
        Commands::Doctor { repair: true, .. } => return doctor::repair(&root),
        Commands::Doctor { json, .. } => return doctor::run(&root, json),
        Commands::Report(args) => return report::run(&root, args),
        Commands::Export(args) if !args.needs_project() => {
            return export::of_directories(&args);
        }
        Commands::Queue(args) if !queue::needs_project(&args) => return queue::run(args),
        command => command,
    };

    let (paths, db, config) = open_project(&root)?;
    let _copies =
        is_unattended(&command).then(|| rnaa_storage::catalog_snapshots::Keeper::start(&db));
    let paths = match command {
        // Ingest pins per worker so it can restore or trash inputs between workers.
        Commands::Download(_) | Commands::Quant(_) | Commands::Run(_) => {
            // These work for hours, and a warning of `init` is long forgotten.
            if let Some(warning) = rnaa_storage::catalog_home::warning(&paths.root, &config) {
                eprintln!("warning: {warning}");
            }
            paths
        }
        _ => paths.with_generation_heads(&db)?,
    };
    let _log_guard = match command {
        Commands::Lineage(args) => return lineage::inspect(&db, args),
        Commands::Jobs(args) => return cmd_jobs(&db, args),
        _ => init_logging(&paths, command.name(), log_file)?,
    };
    rnaa_storage::manifest::digest_store::attach(&db);
    // Only commands that change results are worth a look from another process.
    let _activity = (is_unattended(&command)
        || matches!(
            command,
            Commands::Deseq2(_) | Commands::Corr(_) | Commands::Normalize(_)
        ))
    .then(|| rnaa_storage::activity::Recorder::start(&paths, command.name()));

    match command {
        Commands::Add(args) => cmd_add(&paths, &db, args),
        Commands::Remove(args) => cmd_remove(&db, args),
        Commands::Queue(args) => queue::run_in_project(&paths, &db, &config, args),
        Commands::Resolve(args) => cmd_resolve(&paths, &db, &config, args),
        Commands::Metadata(args) => cmd_metadata(&paths, &db, args),
        Commands::Status { reads: true, .. } => status::reads::print(&db),
        Commands::Status { json, details, .. } => {
            let shown = home.as_ref().and_then(Home::shown);
            cmd_status(&paths, &db, &config, (json, details), shown)
        }
        Commands::Runs(args) => runs::cmd_runs(&paths, &db, &args),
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
