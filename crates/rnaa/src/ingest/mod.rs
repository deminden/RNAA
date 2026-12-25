//! Ingest command orchestration; workers, scheduling and retention stay separate.
mod extraction;
mod idle;
pub(crate) mod inputs;
pub(crate) mod preprocess;
pub(crate) mod quant;
pub(crate) mod recovery;
pub(crate) mod retention;
mod reuse;
pub(crate) mod scheduler;
mod settings;
mod source;
use crate::analysis::corr::cmd_corr;
use crate::analysis::de::cmd_deseq2;
use crate::cli::{DownloadArgs, QuantArgs, RunArgs, command_defaults};
use crate::context::ProjectCtx;
use crate::ingest::inputs::{has_pending_download_runs, recover_interrupted_work};
use crate::ingest::quant::{ReconcileRuns, reconcile_quant};
use crate::ingest::scheduler::{QuantPreparation, drive_quant_phase};
use crate::metadata::refresh_samplesheet;
use crate::project::cmd_resolve;
use crate::quality;
use crate::resources::{SchedulerBudget, resolve_scheduler_budget};
use crate::run_state::is_ingest_failure;
use anyhow::{Result, bail};
use rnaa_ingest::download;
use rnaa_ingest::refs::ensure_reference;
use rnaa_storage::config::ProjectConfig;
use rnaa_storage::generations::{GenerationMetadataPlan, OutputGroup};
use rnaa_storage::paths::ProjectPaths;
use rnaa_storage::state::RunState;
use rnaa_storage::{Database, ReferenceBundle, RunRecord, error::Condition};

pub(crate) fn cmd_download(
    paths: &ProjectPaths,
    db: Database,
    config: ProjectConfig,
    args: DownloadArgs,
) -> Result<()> {
    let config = settings::download(config, &args)?;
    db.set_project_config(&config)?;
    recover_interrupted_work(&db)?;
    download::run_worker(db.clone(), paths.clone(), config, args.forever)?;
    if !args.forever {
        refresh_samplesheet(paths, &db)?;
    }
    if db.list_active_runs_for_progress()?.is_empty() {
        println!("download\tno_runs");
        eprintln!("note: {NO_RUNS}");
    } else {
        println!("download\tcomplete");
    }
    Ok(())
}

pub(crate) fn cmd_quant(
    paths: &ProjectPaths,
    db: &Database,
    config: ProjectConfig,
    args: QuantArgs,
) -> Result<()> {
    let (config, scheduler) = configure_quant_scheduler(db, settings::quant(config, args)?)?;
    let result = quant_command(paths, db, &config, &scheduler);
    finish_cleanup(db, &config, result)
}

const NO_RUNS: &str =
    "the project has no runs; add accessions with `rnaa add --id ...`, then run `rnaa resolve`";

fn configure_quant_scheduler(
    db: &Database,
    mut config: ProjectConfig,
) -> Result<(ProjectConfig, SchedulerBudget)> {
    let scheduler = resolve_scheduler_budget(&config);
    config.quant.threads = scheduler.quant_threads;
    db.set_project_config(&config)?;
    Ok((config, scheduler))
}

/// One line for each failed run: where it failed, why, and whether repeating
/// the command can help.
fn report_failures(db: &Database, failed: &[&RunRecord]) -> Result<()> {
    for run in failed {
        let accession = &run.run_accession;
        let job = db.latest_run_job(accession)?;
        let cause = run
            .last_error
            .clone()
            .or_else(|| job.as_ref()?.last_error.clone())
            .unwrap_or_else(|| "no cause was recorded; see logs/".into());
        let stage = match run.state {
            RunState::DownloadFailed => "download",
            RunState::ExtractFailed => "extract",
            RunState::PreprocessFailed => "preprocess",
            RunState::QuantFailed => "quant",
            _ => job.as_ref().map_or("ingest", |job| job.stage.as_str()),
        };
        let advice = match db.run_failure_condition(accession, &cause)? {
            Some(Condition::InvalidInput) => " [the same data will fail again]",
            Some(Condition::InvalidConfiguration) => " [change the settings before repeating]",
            Some(Condition::ResourceRefused) => " [needs more resources or higher limits]",
            Some(Condition::Cancelled | Condition::InputChanged) | None => "",
        };
        let cause = cause.split_whitespace().collect::<Vec<_>>().join(" ");
        eprintln!("failed: {accession} at {stage}: {cause}{advice}");
    }
    Ok(())
}

fn finish_cleanup(db: &Database, config: &ProjectConfig, result: Result<()>) -> Result<()> {
    let cleanup = rnaa_ingest::cleanup::TrashCleaner.after_command(db, config, result.is_ok());
    match (result, cleanup) {
        (Err(primary), Err(cleanup)) => {
            tracing::warn!(error=%cleanup, "cleanup after failed command was deferred or held");
            Err(primary.context(format!("input cleanup also reported: {cleanup:#}")))
        }
        (Err(primary), _) => Err(primary),
        (Ok(()), cleanup) => cleanup,
    }
}

fn quant_command(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    scheduler: &SchedulerBudget,
) -> Result<()> {
    recover_interrupted_work(db)?;
    // Preparing a reference can download a genome, so check for runs first.
    if db.list_active_runs_for_progress()?.is_empty() {
        bail!(NO_RUNS);
    }
    let (reference, preparation, _) = prepare_counts(paths, db, config, CountRecovery::Quant)?;
    let summary = drive_quant_phase(
        paths,
        db,
        config,
        &reference,
        scheduler,
        preparation,
        || Ok((false, false)),
    )?;

    let active_runs = db.list_active_runs_for_progress()?;
    let incomplete = active_runs
        .iter()
        .filter(|run| run.state != RunState::QuantDone)
        .map(|run| run.run_accession.as_str());
    let mut recovery_failed = summary.failed_dependencies;
    recovery_failed.extend(
        db.generation_heads_for_subjects(OutputGroup::Quant, incomplete)?
            .into_iter()
            .map(|head| head.subject),
    );
    let recovery_failed = recovery_failed.len();
    if !summary.did_work {
        println!("quant\tno_ready_runs");
        let blocked = quality::blocked_count(db, config, &active_runs)?;
        let extraction_failed = active_runs
            .iter()
            .filter(|run| {
                run.state == RunState::ExtractFailed
                    || summary.failed_sources.contains(&run.run_accession)
            })
            .count();
        let failed = active_runs
            .iter()
            .filter(|run| {
                is_ingest_failure(run.state) || summary.failed_sources.contains(&run.run_accession)
            })
            .collect::<Vec<_>>();
        report_failures(db, &failed)?;
        if blocked > 0 || recovery_failed > 0 || extraction_failed > 0 {
            bail!(
                "{blocked} requested run(s) are ineligible under current QC policy; {extraction_failed} extractions failed; {recovery_failed} dependency recoveries are blocked or failed; prior counts are preserved"
            );
        }
        return Ok(());
    }

    let tracked = summary.attempted_runs;
    let runs = active_runs;
    let completed = runs
        .iter()
        .filter(|run| tracked.contains(&run.run_accession) && run.state == RunState::QuantDone)
        .count() as u64;
    let failed = runs
        .iter()
        .filter(|run| {
            summary.failed_sources.contains(&run.run_accession)
                || tracked.contains(&run.run_accession)
                    && matches!(
                        run.state,
                        RunState::ExtractFailed
                            | RunState::PreprocessFailed
                            | RunState::QuantFailed
                    )
        })
        .collect::<Vec<_>>();
    report_failures(db, &failed)?;
    let failed = failed.len() as u64;
    println!("quant_workers\t{}", scheduler.quant_workers);
    println!("quant_completed\t{}", completed);
    println!("quant_failed\t{}", failed);
    let blocked = quality::blocked_count(db, config, &runs)?;
    println!("quant_ineligible\t{blocked}");
    if failed > 0 || blocked > 0 || recovery_failed > 0 {
        bail!(
            "quantification failed for {failed} requested run(s); {blocked} run(s) are ineligible under current QC policy; {recovery_failed} dependency recoveries are blocked or failed"
        );
    }
    Ok(())
}

pub(crate) fn cmd_run(
    paths: &ProjectPaths,
    db: &Database,
    config: ProjectConfig,
    args: RunArgs,
) -> Result<()> {
    let (config, scheduler) = configure_quant_scheduler(db, settings::run(config, &args)?)?;
    let result = run_command(paths, db, &config, &scheduler, args);
    finish_cleanup(db, &config, result)
}

fn run_command(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    scheduler: &SchedulerBudget,
    args: RunArgs,
) -> Result<()> {
    recover_interrupted_work(db)?;
    cmd_resolve(paths, db, config, command_defaults("resolve")?)?;
    // Resolution establishes or refreshes the cohort selected by this command.
    // Ingest reconciliation must not demand that cohort before run creates it.
    let (reference, preparation, missing) =
        prepare_counts(paths, db, config, CountRecovery::Pipeline)?;

    let mut download_handle = if args.no_download {
        if missing > 0 {
            bail!(
                "{missing} stale count dependencies require original reads, but --no-download disables input recovery; restore the reads or allow downloads"
            );
        }
        None
    } else {
        Some(download::spawn_worker(
            db.clone(),
            paths.clone(),
            config.clone(),
            scheduler.download_workers,
        )?)
    };
    let summary = drive_quant_phase(
        paths,
        db,
        config,
        &reference,
        scheduler,
        preparation,
        || {
            let mut did_work = false;
            if let Some(handle) = &download_handle
                && handle.is_finished()
            {
                download_handle
                    .take()
                    .expect("download handle present")
                    .finish()?;
                refresh_samplesheet(paths, db)?;
                did_work = true;
            }
            let pending_download = if args.no_download {
                false
            } else {
                download_handle.is_some() || has_pending_download_runs(db)?
            };
            Ok((did_work, pending_download))
        },
    )?;

    check_success(db, config, &summary, args.min_success_fraction)?;
    analyse(paths, db, config, args.no_corr)?;
    println!("run\tcompleted");
    Ok(())
}

enum CountRecovery {
    Quant,
    Pipeline,
}

/// Restore inputs before dispatch and plan again against the new availability.
fn prepare_counts(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    mode: CountRecovery,
) -> Result<(ReferenceBundle, QuantPreparation, usize)> {
    let reference = ensure_reference(paths, db, config)?;
    let interrupted = match mode {
        CountRecovery::Quant => Some(recovery::InterruptedDependencies::capture(db)?),
        CountRecovery::Pipeline => None,
    };
    quality::reconcile(db, config, &db.list_active_runs_for_progress()?)?;
    let reconcile = || {
        reconcile_quant(
            ProjectCtx::new(paths, db, config),
            &reference,
            ReconcileRuns::Startup(interrupted.as_ref()),
        )
        .map(Option::unwrap_or_default)
    };
    let mut recovery = reconcile()?;
    let restoring_trash = recovery
        .plans
        .iter()
        .any(|plan| plan.action.restores_trash());
    let failed_dependencies = match mode {
        CountRecovery::Quant => recovery::restage(&recovery.plans, db, paths, config)?,
        CountRecovery::Pipeline => {
            for plan in recovery
                .plans
                .iter()
                .filter(|plan| plan.action.restores_trash())
            {
                recovery::restore_trash(db, config, plan)?;
            }
            Default::default()
        }
    };
    if restoring_trash {
        quality::reconcile(db, config, &db.list_active_runs_for_progress()?)?;
        let refreshed = reconcile()?;
        recovery.observed.extend(refreshed.observed);
        recovery.plans = refreshed.plans;
    }
    let blocked_runs = recovery
        .plans
        .iter()
        .filter(|plan| plan.action == recovery::Action::Blocked)
        .map(|plan| plan.run.clone())
        .collect();
    let missing = recovery
        .plans
        .iter()
        .filter(|plan| plan.action.requires_download())
        .count();
    let excess = GenerationMetadataPlan::retained_process_memory(0);
    let resident_bytes = excess.saturating_add(u64::from(excess > 0) * 16 * 1024 * 1024);
    Ok((
        reference,
        QuantPreparation {
            blocked_runs,
            observed_sources: recovery.observed,
            interrupted: interrupted.unwrap_or_default(),
            failed_dependencies,
            resident_bytes,
        },
        missing,
    ))
}

/// Continue when enough runs succeeded; fail below `--min-success-fraction`.
fn check_success(
    db: &Database,
    config: &ProjectConfig,
    summary: &scheduler::QuantPhaseSummary,
    min_success_fraction: f64,
) -> Result<()> {
    let runs = db.list_active_runs_for_progress()?;
    let failed = runs
        .iter()
        .filter(|run| {
            summary.failed_sources.contains(&run.run_accession) || is_ingest_failure(run.state)
        })
        .collect::<Vec<_>>();
    report_failures(db, &failed)?;
    let failed = failed.len();
    let blocked = quality::blocked_count(db, config, &runs)?;
    if failed > 0 || blocked > 0 {
        let requested = runs.len().max(1);
        let usable = requested.saturating_sub(failed + blocked);
        let fraction = usable as f64 / requested as f64;
        if fraction < min_success_fraction || usable == 0 {
            bail!(
                "pipeline failed for {failed} requested run(s); {blocked} run(s) are ineligible under current QC policy ({usable} of {requested} usable, below --min-success-fraction {})",
                min_success_fraction
            );
        }
        eprintln!(
            "warning: continuing with {usable} of {requested} runs: {failed} failed and {blocked} are ineligible under current QC policy; see `rnaa status`"
        );
    }

    Ok(())
}

/// Normalise and, unless disabled, correlate the cohort with default settings.
fn analyse(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    no_corr: bool,
) -> Result<()> {
    cmd_deseq2(paths, db, config.clone(), command_defaults("deseq2")?)?;
    if !no_corr {
        cmd_corr(paths, db, config.clone(), command_defaults("corr")?)?;
    }
    Ok(())
}
