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
pub(crate) mod usage;
use crate::analysis::corr::cmd_corr;
use crate::analysis::de::{cmd_deseq2, cmd_normalize};
use crate::cli::{DownloadArgs, LastStep, QuantArgs, RunArgs, command_defaults};
use crate::context::ProjectCtx;
use crate::failures::{self, RunFailures};
use crate::ingest::inputs::{has_new_runs, has_pending_download_runs, recover_interrupted_work};
use crate::ingest::quant::{ReconcileRuns, reconcile_quant};
use crate::ingest::scheduler::{QuantPreparation, drive_quant_phase};
use crate::metadata::refresh_samplesheet;
use crate::project::resolve_runs;
use crate::quality;
use crate::resources::{SchedulerBudget, resolve_scheduler_budget};
use anyhow::{Context, Result, bail};
use rnaa_ingest::download;
use rnaa_ingest::refs::ensure_reference;
use rnaa_storage::config::ProjectConfig;
use rnaa_storage::generations::{GenerationMetadataPlan, OutputGroup};
use rnaa_storage::jobs::ingest_session;
use rnaa_storage::paths::ProjectPaths;
use rnaa_storage::state::RunState;
use rnaa_storage::{Database, ReferenceBundle};
use std::sync::Arc;

pub(crate) fn cmd_download(
    paths: &ProjectPaths,
    db: Database,
    config: ProjectConfig,
    args: DownloadArgs,
) -> Result<()> {
    let _session = ingest_session(&db)?;
    let config = settings::download(config, &args.options)?;
    download_runs(paths, &db, config, args.forever)
}

fn download_runs(
    paths: &ProjectPaths,
    db: &Database,
    config: ProjectConfig,
    forever: bool,
) -> Result<()> {
    db.set_project_config(&config)?;
    recover_interrupted_work(db)?;
    let budget = resolve_scheduler_budget(&config).cpu_budget;
    let waiting = |db: &Database| -> Result<usize> {
        let runs = db.list_active_runs_for_progress()?;
        Ok(runs
            .iter()
            .filter(|run| run.state == RunState::Resolved)
            .count())
    };
    let before = waiting(db)?;
    let db = &db.following_cohort();
    let observed = usage::Observation::start();
    let result = download::run_worker(db.clone(), paths.clone(), config, forever);
    let used = observed.finish(db, budget)?;
    usage::print_peak_memory();
    if let Err(error) = result {
        let runs = db.list_active_runs_for_progress()?;
        let failed = failures::report(db, &runs, &Default::default())?;
        if failed.is_empty() {
            return Err(error);
        }
        let message = format!("{} requested run(s) failed", failed.len());
        return Err(error.context(RunFailures::new(message, &failed, false)));
    }
    if !forever {
        refresh_samplesheet(paths, db)?;
        usage::note_after_download(&used, before.saturating_sub(waiting(db)?));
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
    let _session = ingest_session(db)?;
    let (config, scheduler) = configure_quant_scheduler(db, settings::quant(config, &args)?)?;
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
    crate::resources::note_lowered_budgets(&config, &scheduler);
    config.quant.threads = scheduler.quant_threads;
    db.set_project_config(&config)?;
    Ok((config, scheduler))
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
    let db = &db.following_cohort();
    let (reference, preparation, _) = prepare_counts(paths, db, config, CountRecovery::Quant)?;
    let observed = usage::Observation::start();
    let summary = drive_quant_phase(
        paths,
        db,
        config,
        &reference,
        scheduler,
        preparation,
        || Ok((false, false)),
    )?;
    let used = observed.finish(db, scheduler.cpu_budget)?;
    usage::print_peak_memory();
    usage::note_after_quant(
        db,
        &used,
        &db.list_active_runs_for_progress()?,
        &summary.attempted_runs,
    )?;
    report_counts(paths, db, config, scheduler, summary)
}

/// Print what was counted, and fail if a requested run was not.
fn report_counts(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    scheduler: &SchedulerBudget,
    summary: scheduler::QuantPhaseSummary,
) -> Result<()> {
    let active_runs = db.list_active_runs_for_progress()?;
    if summary.did_work && active_runs.iter().any(|run| run.layout_change().is_some()) {
        refresh_samplesheet(paths, db)?;
    }
    let incomplete = active_runs
        .iter()
        .filter(|run| run.state != RunState::QuantDone)
        .map(|run| run.run_accession.as_str());
    let retry = !summary.failed_dependencies.is_empty();
    let mut recovery_failed = summary.failed_dependencies;
    recovery_failed.extend(
        db.generation_heads_for_subjects(OutputGroup::Quant, incomplete)?
            .into_iter()
            .map(|head| head.subject),
    );
    let recovery_failed = recovery_failed.len();
    let failed = failures::report(db, &active_runs, &summary.failed_sources)?;
    let blocked = quality::report_excluded(db, config, &active_runs)?;
    let failures = |message| Err(RunFailures::new(message, &failed, retry).into());
    if !summary.did_work {
        println!("quant\tno_ready_runs");
        if !failed.is_empty() || blocked > 0 || recovery_failed > 0 {
            return failures(format!(
                "{} requested run(s) failed earlier; {blocked} run(s) are excluded or lack a valid trimming report; {recovery_failed} dependency recoveries are blocked or failed; prior counts are preserved",
                failed.len()
            ));
        }
        return Ok(());
    }

    let completed = active_runs
        .iter()
        .filter(|run| {
            summary.attempted_runs.contains(&run.run_accession) && run.state == RunState::QuantDone
        })
        .count();
    println!("quant_workers\t{}", scheduler.quant_workers);
    println!("quant_completed\t{completed}");
    println!("quant_failed\t{}", failed.len());
    println!("quant_ineligible\t{blocked}");
    if !failed.is_empty() || blocked > 0 || recovery_failed > 0 {
        return failures(format!(
            "quantification failed for {} requested run(s); {blocked} run(s) are excluded or lack a valid trimming report; {recovery_failed} dependency recoveries are blocked or failed",
            failed.len()
        ));
    }
    eprintln!(
        "note: {completed} run(s) are counted. `rnaa export --per-run DIR` writes the counts; `rnaa status` shows the project and the next step"
    );
    crate::analysis::inputs::note_count_settings(db, &ProjectConfig::load(&paths.config_path)?)?;
    Ok(())
}

pub(crate) fn cmd_run(
    paths: &ProjectPaths,
    db: &Database,
    config: ProjectConfig,
    args: RunArgs,
) -> Result<()> {
    let _session = ingest_session(db)?;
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
    let until = if args.no_corr {
        LastStep::Deseq2
    } else {
        args.until
    };
    recover_interrupted_work(db)?;
    let unresolved = resolve_runs(paths, db, config, command_defaults("resolve")?)?;
    let result = run_resolved(paths, db, config, scheduler, args, until);
    failures::with_unresolved(result, unresolved)
}

fn run_resolved(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    scheduler: &SchedulerBudget,
    args: RunArgs,
    until: LastStep,
) -> Result<()> {
    // From here on, inputs can be added for the next resolution at any moment.
    let project = db;
    let db = &db.following_cohort();
    if db.list_active_runs_for_progress()?.is_empty() {
        bail!(NO_RUNS);
    }
    if until == LastStep::Download {
        return download_runs(paths, db, config.clone(), false);
    }
    if until > LastStep::Quant {
        warn_about_models(paths, config, until);
    } else {
        warn_about_design(paths, config);
    }
    // Resolution establishes or refreshes the cohort selected by this command.
    // Ingest reconciliation must not demand that cohort before run creates it.
    let (reference, mut preparation, missing) =
        prepare_counts(paths, db, config, CountRecovery::Pipeline)?;
    let observed = usage::Observation::start();

    let start_downloads = |pipeline: &Arc<download::Pipeline>| {
        let pipeline = Arc::clone(pipeline);
        download::spawn_worker_for(db.clone(), paths.clone(), config.clone(), pipeline)
    };
    let mut pipeline = None;
    let mut download_handle = if args.no_download {
        if missing > 0 {
            bail!(
                "{missing} stale count dependencies require original reads, but --no-download disables input recovery; restore the reads or allow downloads"
            );
        }
        None
    } else {
        let shared = Arc::new(download::Pipeline::default());
        shared.set_busy(true);
        preparation.pipeline = Some(Arc::clone(&shared));
        let handle = start_downloads(&shared)?;
        pipeline = Some(shared);
        Some(handle)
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
                let handle = download_handle.take().expect("download handle present");
                finish_downloads(db, handle)?;
                refresh_samplesheet(paths, db)?;
                did_work = true;
            }
            // Runs can be added and resolved while others are counted.
            if let (None, Some(pipeline)) = (&download_handle, &pipeline)
                && has_new_runs(db)?
            {
                download_handle = Some(start_downloads(pipeline)?);
            }
            let pending_download = if args.no_download {
                false
            } else {
                download_handle.is_some() || has_pending_download_runs(db)?
            };
            Ok((did_work, pending_download))
        },
    )?;

    usage::print_idle(&observed.finish(db, scheduler.cpu_budget)?);
    if until == LastStep::Quant {
        return report_counts(paths, db, config, scheduler, summary);
    }
    check_success(db, config, &summary, args.min_success_fraction)?;
    // Unlike counts, an analysis needs a selection that does not change.
    let db = project;
    analyse(paths, db, config, until).context(
        "the runs are counted, but a later step failed. `rnaa export --per-run DIR` writes the counts, and `rnaa run --until quant` stops after counting",
    )?;
    println!("run\tcompleted");
    eprintln!("note: `rnaa export` writes the result tables, and then `rnaa report` a summary");
    crate::analysis::inputs::note_count_settings(db, &ProjectConfig::load(&paths.config_path)?)?;
    Ok(())
}

/// Runs whose download failed are reported at the end; the others go on.
fn finish_downloads(db: &Database, handle: download::DownloadWorker) -> Result<()> {
    let Err(error) = handle.finish() else {
        return Ok(());
    };
    let runs = db.list_active_runs_for_progress()?;
    if !runs.iter().any(|run| run.state == RunState::DownloadFailed) {
        return Err(error);
    }
    tracing::warn!("{error:#}");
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
            pipeline: None,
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
    let failures = failures::report(db, &runs, &summary.failed_sources)?;
    let failed = failures.len();
    let blocked = quality::report_excluded(db, config, &runs)?;
    if failed > 0 || blocked > 0 {
        let requested = runs.len().max(1);
        let usable = requested.saturating_sub(failed + blocked);
        let fraction = usable as f64 / requested as f64;
        if fraction < min_success_fraction || usable == 0 {
            return Err(RunFailures::new(
                format!(
                    "pipeline failed for {failed} requested run(s); {blocked} run(s) are excluded or lack a valid trimming report ({usable} of {requested} usable, below --min-success-fraction {min_success_fraction})"
                ),
                &failures,
                false,
            )
            .into());
        }
        eprintln!(
            "warning: continuing with {usable} of {requested} runs: {failed} failed and {blocked} are excluded or lack a valid trimming report; see `rnaa status`"
        );
    }

    Ok(())
}

/// Say before the long part of the work that a model cannot be fitted after it.
fn warn_about_models(paths: &ProjectPaths, config: &ProjectConfig, until: LastStep) {
    let correlation = (until == LastStep::Corr
        && config.corr.adjust == rnaa_storage::config::Adjustment::Residualize)
        .then_some(&config.corr.model);
    let sheet = paths.samplesheet_path();
    let problem = std::iter::once(&config.deseq2.design)
        .chain(correlation)
        .find_map(|formula| check_design(&sheet, formula, config).err());
    if let Some(problem) = problem {
        eprintln!(
            "warning: this command will count the runs and then fail: {problem:#}. Correct the table with `rnaa add --metadata`, change the model in rnaa.toml, or stop after counting with `--until quant`"
        );
    }
}

/// Say before a long download that the design of `rnaa.toml` cannot be fitted to
/// the samples. A table that is not complete yet is no reason for a warning.
pub(crate) fn warn_about_design(paths: &ProjectPaths, config: &ProjectConfig) {
    if let Some(problem) = design_problem(paths, config) {
        eprintln!("warning: {problem}");
    }
}

pub(crate) fn design_problem(paths: &ProjectPaths, config: &ProjectConfig) -> Option<String> {
    let formula = &config.deseq2.design;
    let why = inspect_design(&paths.samplesheet_path(), formula, config).ok()??;
    Some(format!(
        "`rnaa deseq2` cannot fit the design `{formula}`: {why}"
    ))
}

fn check_design(sheet: &std::path::Path, formula: &str, config: &ProjectConfig) -> Result<()> {
    match inspect_design(sheet, formula, config)? {
        Some(why) => bail!("the design `{formula}` cannot be fitted: {why}"),
        None => Ok(()),
    }
}

/// Why the effects cannot be told apart. An error means that the table lacks something.
fn inspect_design(
    sheet: &std::path::Path,
    formula: &str,
    config: &ProjectConfig,
) -> Result<Option<String>> {
    use rnaa_analysis::{design::confounding, metadata::FrozenMetadata};
    let mut sheet = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(sheet)?;
    let headers: Vec<String> = sheet.headers()?.iter().map(str::to_owned).collect();
    let names = rnaa_analysis::metadata::variables(formula, &headers, &config.metadata)?;
    let rows = sheet
        .records()
        .map(|row| Ok(row?.iter().map(str::to_owned).collect()))
        .collect::<Result<Vec<Vec<String>>>>()?;
    for name in names {
        let column = headers.iter().position(|header| *header == name);
        let empty = rows
            .iter()
            .filter(|row| {
                column
                    .and_then(|column| row.get(column))
                    .is_none_or(|value| value.trim().is_empty())
            })
            .count();
        if empty > 0 {
            bail!(
                "the design `{formula}` uses {name}, which has no value for {empty} of {} runs",
                rows.len()
            );
        }
    }
    let metadata = FrozenMetadata::resolve(&headers, &rows, formula, &config.metadata)?;
    let why = confounding::only_adds_columns(formula)
        .then(|| confounding::explain(&metadata))
        .flatten();
    Ok(why)
}

/// Normalise and go on as far as requested, with default settings.
fn analyse(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    until: LastStep,
) -> Result<()> {
    if until == LastStep::Normalize {
        return cmd_normalize(paths, db, config.clone(), command_defaults("normalize")?);
    }
    cmd_deseq2(paths, db, config.clone(), command_defaults("deseq2")?)?;
    if until == LastStep::Corr {
        cmd_corr(paths, db, config.clone(), command_defaults("corr")?)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use rnaa_storage::{LibraryLayout, RemoteFile, RunRecord, model::RemoteFileKind};

    #[test]
    fn a_failed_download_does_not_end_the_command() -> Result<()> {
        let root = tempfile::tempdir()?;
        let paths = ProjectPaths::new(root.path());
        paths.ensure_layout()?;
        let mut config = ProjectConfig::default();
        config.download.retries = 0;
        config.resources.pool_root = root.path().join("pool").display().to_string();
        config.save(&paths.config_path)?;
        let db = Database::create(root.path(), &config)?;
        let mut run = RunRecord::new(
            db.project_id(),
            "STUDY",
            "RUN1",
            LibraryLayout::Single,
            RunState::Resolved,
        );
        run.remote_files = vec![RemoteFile {
            url: "http://127.0.0.1:1/RUN1.fastq.gz".into(),
            md5: None,
            bytes: Some(10),
            kind: RemoteFileKind::Fastq,
            basename: "RUN1.fastq.gz".into(),
            layout_change: None,
        }];
        db.upsert_run(&run)?;
        let pipeline = Arc::default();
        let handle = download::spawn_worker_for(db.clone(), paths, config, pipeline)?;
        finish_downloads(&db, handle)?;
        assert_eq!(db.run_state("RUN1")?, Some(RunState::DownloadFailed));
        Ok(())
    }
}
