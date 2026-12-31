//! `rnaa queue`: many batch jobs share one list of runs on network storage.
mod collect;
mod disk;
mod drain;
mod drawing;
mod draws;
mod effort;
mod files;
mod live;
mod options;
mod order;
mod plan;
mod processors;
mod project;
mod pulse;
mod status;
mod worker;

use crate::cli::{QueueArgs, QueueCommand};
use anyhow::{Context, Result, bail};
use files::{DEFAULT_ATTEMPTS, Description, Queue, Unit, VERSION};
use options::Draws;
use rnaa_ingest::refs::export_reference;
use rnaa_storage::{
    Database, ProjectConfig, ProjectPaths, RemoteFileKind, RunRecord, config::DownloadPreference,
    model::InputType, util::now_rfc3339,
};
use std::{collections::HashSet, fs, path::Path};

const DIRECTORIES: [&str; 5] = ["claims", "records", "workers", "runs", "logs"];

/// Subcommands that work on the queue alone, without a project.
pub(crate) fn run(args: QueueArgs) -> Result<()> {
    match args.command {
        QueueCommand::Work {
            directories,
            options,
        } => {
            let directories = directories.iter().map(|directory| absolute(directory));
            worker::run(&directories.collect::<Result<Vec<_>>>()?, &options)
        }
        QueueCommand::Prioritize {
            directory,
            file,
            complete_groups,
        } => order::arrange(&directory, file.as_deref(), complete_groups),
        QueueCommand::Draw {
            directory,
            run,
            cpu_threads,
            follow,
        } => match run {
            Some(run) => draws::draw(&directory, &run, cpu_threads.unwrap_or(1)),
            None => drawing::work(&absolute(&directory)?, cpu_threads, follow),
        },
        QueueCommand::Status { directory, json } => status::run(&directory, json),
        QueueCommand::Retry { directory, runs } => status::retry(&directory, &runs),
        QueueCommand::Drain {
            directory,
            workers,
            now_if_under,
        } => drain::run(&directory, &workers, now_if_under),
        QueueCommand::Stop { directory } => {
            let (queue, _) = Queue::open(&directory)?;
            fs::write(queue.stop_file(), now_rfc3339() + "\n")?;
            println!("stopping\t{}", directory.display());
            eprintln!(
                "note: workers finish the runs that they have and take no more. `rnaa queue retry` lets new workers go on"
            );
            Ok(())
        }
        QueueCommand::Create { .. } | QueueCommand::Collect { .. } => {
            unreachable!("these subcommands need a project")
        }
    }
}

pub(crate) fn needs_project(args: &QueueArgs) -> bool {
    matches!(
        args.command,
        QueueCommand::Create { .. } | QueueCommand::Collect { .. }
    )
}

pub(crate) fn run_in_project(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    args: QueueArgs,
) -> Result<()> {
    match args.command {
        QueueCommand::Create {
            directory,
            max_attempts,
            priority,
            complete_groups,
            draws,
            draw_seed,
            draws_except,
            draws_from_now,
        } => {
            let directory = absolute(&directory)?;
            create(db, config, &directory, max_attempts)?;
            if let Some(samples) = draws {
                let seed = draw_seed.unwrap_or(config.quant.bootstrap_seed);
                let queue = Queue::open(&directory)?.0;
                let without = draws::Without {
                    listed: draws_except.as_deref(),
                    counted: draws_from_now,
                };
                let without = draws::want(&queue, Draws { samples, seed }, &without)?;
                println!("draws\t{samples} of each run with seed {seed}");
                if without > 0 {
                    println!("draws_left_out\t{without}");
                }
            }
            order::arrange(&directory, priority.as_deref(), complete_groups)
        }
        QueueCommand::Collect { directory } => {
            collect::run(paths, db, config, &absolute(&directory)?)
        }
        _ => unreachable!("other subcommands need no project"),
    }
}

fn absolute(path: &Path) -> Result<std::path::PathBuf> {
    std::path::absolute(path).with_context(|| format!("invalid directory {}", path.display()))
}

/// The size of the files that this configuration downloads.
fn download_bytes(run: &RunRecord, config: &ProjectConfig) -> u64 {
    let sum = |sra: bool| {
        run.remote_files
            .iter()
            .filter(|file| (file.kind == RemoteFileKind::Sra) == sra)
            .filter_map(|file| file.bytes)
            .sum::<u64>()
    };
    let (sra, fastq) = (sum(true), sum(false));
    let prefers_sra = config.download.prefer == DownloadPreference::Sra;
    match (prefers_sra, sra, fastq) {
        (true, 0, bytes) | (false, bytes, 0) => bytes,
        (true, bytes, _) | (false, _, bytes) => bytes,
    }
}

/// Settings that decide what the results are. Workers set the others themselves.
fn scientific(config: &ProjectConfig) -> Result<serde_json::Value> {
    let mut value = serde_json::to_value(config)?;
    let quant = &mut value["quant"];
    for name in [
        "worker_budget",
        "threads",
        "fragment_length_threads",
        "mix_fragment_length_threads",
        "workers",
        "preprocess_threads",
        "match_cache_mb",
        "cleanup",
        "cleanup_on",
        "trash_days",
        "fastq_retention",
    ] {
        quant[name] = serde_json::Value::Null;
    }
    Ok(serde_json::json!({
        "fragment_length_threads": config.quant.sampling_threads(),
        "refs": value["refs"], "quant": value["quant"], "extract": value["extract"],
    }))
}

/// Make a queue from the runs, reference and settings of a project, or add the
/// project's new runs to it.
fn create(
    db: &Database,
    config: &ProjectConfig,
    directory: &Path,
    max_attempts: Option<u32>,
) -> Result<()> {
    if db
        .list_inputs()?
        .iter()
        .any(|input| input.input_type == InputType::Local)
    {
        bail!("this project has FASTQ files of your own, and a queue takes accessions only");
    }
    let mut runs = db.list_active_runs_for_progress()?;
    if runs.is_empty() {
        bail!(crate::ingest::NO_RUNS);
    }
    rnaa_ingest::download::sort_runs(&mut runs, config);
    let selection = db
        .selected_reference()?
        .context("this project has no prepared reference; run `rnaa refs prepare` first")?;
    let units: Vec<_> = runs
        .iter()
        .map(|run| Unit {
            run: run.run_accession.clone(),
            bytes: download_bytes(run, config),
            place: Default::default(),
        })
        .collect();
    let index = &selection.index.checksum;
    if directory.join("queue.json").exists() {
        let (queue, description) = Queue::open(directory)?;
        let earlier = ProjectConfig::load(&queue.directory("rnaa.toml"))?;
        if description.reference_index_sha256 != *index
            || scientific(&earlier)? != scientific(config)?
        {
            bail!(
                "{} was made with another reference or other settings of trimming and quantification; make a new queue",
                directory.display()
            );
        }
        let mut all = queue.listed()?;
        let known: HashSet<_> = all.iter().map(|unit| unit.run.clone()).collect();
        let before = all.len();
        all.extend(units.into_iter().filter(|unit| !known.contains(&unit.run)));
        // Metadata may have changed, such as a wrong layout.
        queue.write_resolved(&runs)?;
        queue.write_units(&all)?;
        println!("queue\t{}", directory.display());
        println!("runs\t{}\nruns_added\t{}", all.len(), all.len() - before);
        return Ok(());
    }
    if directory.exists() && fs::read_dir(directory)?.next().is_some() {
        bail!(
            "{} exists and is not a queue; give a new directory",
            directory.display()
        );
    }
    for name in DIRECTORIES {
        fs::create_dir_all(directory.join(name))?;
    }
    let queue = Queue {
        root: directory.into(),
    };
    let reference = export_reference(db, config, &directory.join("reference"))?;
    // Workers with few CPUs then count paired-end runs like all others.
    let mut fixed = config.clone();
    fixed.quant.fragment_length_threads = config.quant.sampling_threads();
    fixed.create_file(&directory.join("rnaa.toml"))?;
    queue.write_resolved(&runs)?;
    queue.write_units(&units)?;
    let description = Description {
        schema_version: VERSION,
        rnaa_version: env!("CARGO_PKG_VERSION").into(),
        created_at: now_rfc3339(),
        project: config.project.name.clone(),
        reference_id: reference,
        reference_index_sha256: index.clone(),
        max_attempts: max_attempts.unwrap_or(DEFAULT_ATTEMPTS).max(1),
    };
    // Its presence makes the directory a queue.
    queue.write_json(&directory.join("queue.json"), &description)?;
    println!("queue\t{}\nruns\t{}", directory.display(), units.len());
    eprintln!(
        "note: start as many workers as you like, each in a batch job of its own: `rnaa queue work {}`",
        directory.display()
    );
    Ok(())
}
