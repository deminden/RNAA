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
use crate::cli::{CorrArgs, Deseq2Args, DownloadArgs, QuantArgs, ResolveArgs, RunArgs};
use crate::ingest::inputs::{
    has_pending_download_runs, reconcile_verified_download_state, recover_interrupted_work,
};
use crate::ingest::quant::reconcile_quant_state;
use crate::ingest::scheduler::{QuantPreparation, drive_quant_phase};
use crate::metadata::refresh_samplesheet;
use crate::project::cmd_resolve;
use crate::quality;
use crate::resources::resolve_scheduler_budget;
use crate::run_state::is_quant_done_state;
use anyhow::{Result, bail};
use rnaa_core::Database;
use rnaa_core::config::ProjectConfig;
use rnaa_core::jobs::{JobLease, JobOutcome};
use rnaa_core::paths::ProjectPaths;
use rnaa_core::state::RunState;
use rnaa_stages::download::ReqwestDownloader;
use rnaa_stages::refs::EnsemblReferenceManager;

pub(crate) fn cmd_download(
    paths: &ProjectPaths,
    db: Database,
    config: ProjectConfig,
    args: DownloadArgs,
) -> Result<()> {
    let config = settings::download(config, &args)?;
    // Keep download's existing invocation overrides: the file is saved only
    // when a storage limit is explicitly requested; the catalog records execution.
    if args.storage_limit.is_some() {
        config.save(&paths.config_path)?;
    }
    db.set_project_config(&config)?;
    recover_interrupted_work(&db)?;
    let downloader = ReqwestDownloader;
    downloader.run_worker(
        db.clone(),
        paths.clone(),
        config.clone(),
        config.download.concurrency,
        args.forever,
        None,
    )?;
    if !args.forever {
        refresh_samplesheet(paths, &db)?;
    }
    println!("download\tcomplete");
    Ok(())
}

pub(crate) fn cmd_quant(
    paths: &ProjectPaths,
    db: &Database,
    config: ProjectConfig,
    args: QuantArgs,
) -> Result<()> {
    let config = settings::quant(config, args)?;
    config.save(&paths.config_path)?;
    db.set_project_config(&config)?;
    let result = quant_command(paths, db, config);
    finish_cleanup(paths, db, result)
}

fn finish_cleanup(paths: &ProjectPaths, db: &Database, result: Result<()>) -> Result<()> {
    let cleanup = ProjectConfig::load(&paths.config_path).and_then(|config| {
        rnaa_stages::cleanup::TrashCleaner.after_command(db, &config, result.is_ok())
    });
    match (result, cleanup) {
        (Err(primary), Err(cleanup)) => {
            tracing::warn!(error=%cleanup, "cleanup after failed command was deferred or held");
            Err(primary.context(format!("input cleanup also reported: {cleanup:#}")))
        }
        (Err(primary), _) => Err(primary),
        (Ok(()), cleanup) => cleanup,
    }
}

fn quant_command(paths: &ProjectPaths, db: &Database, config: ProjectConfig) -> Result<()> {
    recover_interrupted_work(db)?;
    reconcile_verified_download_state(db)?;
    let reference = EnsemblReferenceManager::new()?.ensure_reference(paths, db, &config)?;
    let mut interrupted = recovery::InterruptedDependencies::capture(db)?;
    quality::refresh_all(db, &config)?;
    let mut recovery = reconcile_quant_state(db, paths, &config, &reference)?;
    let restoring_trash = recovery.plans.iter().any(|plan| {
        matches!(
            plan.action,
            recovery::Action::RestoreTrash | recovery::Action::RestoreArchive
        )
    });
    let mut recovery_failed = recovery::restage(&recovery.plans, db, paths, &config)?;
    // Restoration changes physical availability while preserving scientific input
    // identity. Refresh its admission before selecting the next processing action.
    if restoring_trash {
        quality::refresh_all(db, &config)?;
        let refreshed = reconcile_quant_state(db, paths, &config, &reference)?;
        recovery.observed.extend(refreshed.observed);
        recovery.plans = refreshed.plans;
    }
    let blocked_runs = recovery
        .plans
        .iter()
        .filter(|plan| plan.action == recovery::Action::Blocked)
        .map(|plan| plan.run.clone())
        .collect();
    let scheduler = resolve_scheduler_budget(&config);
    let summary = drive_quant_phase(
        paths,
        db,
        &config,
        &reference,
        &scheduler,
        QuantPreparation {
            blocked_runs,
            observed_sources: recovery.observed,
        },
        || interrupted.poll(db, paths, &config, &reference, &mut recovery_failed),
    )?;

    for run in db.list_active_runs()? {
        if !is_quant_done_state(run.state)
            && db
                .generation_head(
                    rnaa_core::generations::OutputGroup::Quant,
                    &run.run_accession,
                )?
                .is_some()
        {
            recovery_failed.insert(run.run_accession);
        }
    }
    let recovery_failed = recovery_failed.len();
    let active_runs = db.list_active_runs()?;
    if !summary.did_work {
        println!("quant\tno_ready_runs");
        let blocked = quality::blocked_count(db, &config)?;
        let extraction_failed = active_runs
            .iter()
            .filter(|run| {
                run.state == RunState::ExtractFailed
                    || summary.failed_sources.contains(&run.run_accession)
            })
            .count();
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
        .filter(|run| tracked.contains(&run.run_accession) && is_quant_done_state(run.state))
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
        .count() as u64;
    println!("quant_workers\t{}", scheduler.quant_workers);
    println!("quant_completed\t{}", completed);
    println!("quant_failed\t{}", failed);
    let blocked = quality::blocked_count(db, &config)?;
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
    let config = settings::run(config, &args)?;
    config.save(&paths.config_path)?;
    db.set_project_config(&config)?;
    let result = run_command(paths, db, config, args);
    finish_cleanup(paths, db, result)
}

fn run_command(
    paths: &ProjectPaths,
    db: &Database,
    config: ProjectConfig,
    args: RunArgs,
) -> Result<()> {
    recover_interrupted_work(db)?;
    cmd_resolve(
        paths,
        db,
        &config,
        ResolveArgs {
            force: false,
            metadata_conflicts: "fail".into(),
        },
    )?;
    // Resolution establishes or refreshes the cohort selected by this command.
    // Ingest reconciliation must not demand that cohort before run creates it.
    reconcile_verified_download_state(db)?;
    let reference = EnsemblReferenceManager::new()?.ensure_reference(paths, db, &config)?;
    quality::refresh_all(db, &config)?;
    let recovery = recover_counts(db, paths, &config, &reference)?;
    let blocked_runs = recovery
        .plans
        .iter()
        .filter(|plan| plan.action == recovery::Action::Blocked)
        .map(|plan| plan.run.clone())
        .collect();
    let scheduler = resolve_scheduler_budget(&config);

    let mut download_handle = if args.no_download {
        let missing = recovery
            .plans
            .iter()
            .filter(|plan| {
                matches!(
                    plan.action,
                    recovery::Action::Download | recovery::Action::DownloadSra
                )
            })
            .count();
        if missing > 0 {
            bail!(
                "{missing} stale count dependencies require original reads, but --no-download disables input recovery; restore the reads or allow downloads"
            );
        }
        None
    } else {
        Some(ReqwestDownloader.spawn_worker(
            db.clone(),
            paths.clone(),
            config.clone(),
            scheduler.download_workers,
        )?)
    };
    let summary = drive_quant_phase(
        paths,
        db,
        &config,
        &reference,
        &scheduler,
        QuantPreparation {
            blocked_runs,
            observed_sources: recovery.observed,
        },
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

    check_success(db, &config, &summary, args.min_success_fraction)?;
    analyse(paths, db, &config, args.no_corr)?;
    println!("run\tcompleted");
    Ok(())
}

/// Reconcile quantification state, restoring trashed or archived inputs first
/// when recovery needs them.
fn recover_counts(
    db: &Database,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    reference: &rnaa_core::ReferenceBundle,
) -> Result<quant::ReconciledRuns> {
    let mut recovery = reconcile_quant_state(db, paths, config, reference)?;
    let restoring_trash = recovery.plans.iter().any(|plan| {
        matches!(
            plan.action,
            recovery::Action::RestoreTrash | recovery::Action::RestoreArchive
        )
    });
    for plan in recovery.plans.iter().filter(|plan| {
        matches!(
            plan.action,
            recovery::Action::RestoreTrash | recovery::Action::RestoreArchive
        )
    }) {
        recovery::restore_trash(db, paths, config, plan)?;
    }
    if restoring_trash {
        quality::refresh_all(db, config)?;
        let refreshed = reconcile_quant_state(db, paths, config, reference)?;
        recovery.observed.extend(refreshed.observed);
        recovery.plans = refreshed.plans;
    }
    Ok(recovery)
}

/// Continue when enough runs succeeded; fail below `--min-success-fraction`.
fn check_success(
    db: &Database,
    config: &ProjectConfig,
    summary: &scheduler::QuantPhaseSummary,
    min_success_fraction: f64,
) -> Result<()> {
    let failed = db
        .list_active_runs()?
        .iter()
        .filter(|run| {
            summary.failed_sources.contains(&run.run_accession)
                || matches!(
                    run.state,
                    RunState::DownloadFailed
                        | RunState::VerifyFailed
                        | RunState::ExtractFailed
                        | RunState::PreprocessFailed
                        | RunState::QuantFailed
                )
        })
        .count();
    let blocked = quality::blocked_count(db, config)?;
    if failed > 0 || blocked > 0 {
        let requested = db.list_active_runs()?.len().max(1);
        let usable = requested.saturating_sub(failed + blocked);
        let fraction = usable as f64 / requested as f64;
        if !(0.0..=1.0).contains(&min_success_fraction) {
            bail!("--min-success-fraction must be between 0 and 1");
        }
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
    cmd_deseq2(
        paths,
        db,
        config.clone(),
        Deseq2Args {
            design: None,
            contrast: Vec::new(),
        },
    )?;
    if !no_corr {
        cmd_corr(
            paths,
            db,
            config.clone(),
            CorrArgs {
                matrix: None,
                adjust: None,
                model: None,
                method: None,
                geneset: None,
                out_spec: None,
                module_gmt: None,
                module_top: 500,
                module_min_size: 25,
                module_neighbors: 20,
                module_communities: None,
                fgsea_permutations: 1000,
                fgsea_seed: 42,
                fgsea_min_size: 10,
                fgsea_max_size: None,
            },
        )?;
    }
    Ok(())
}

pub(crate) fn finish_boolean_job(lease: &mut JobLease, result: Result<bool>) -> Result<bool> {
    match result {
        Ok(success) => {
            lease.finish(
                if success {
                    JobOutcome::Succeeded
                } else {
                    JobOutcome::Failed
                },
                None,
            )?;
            Ok(success)
        }
        Err(error) => {
            if let Err(finish_error) = lease.finish(JobOutcome::Failed, Some(&format!("{error:#}")))
            {
                return Err(
                    error.context(format!("could not finalize failed job: {finish_error:#}"))
                );
            }
            Err(error)
        }
    }
}

#[cfg(test)]
mod finish_tests {
    use super::*;

    #[test]
    fn finalization_failure_preserves_the_original_error() -> Result<()> {
        let temp = tempfile::tempdir()?;
        let db = Database::create(temp.path(), &ProjectConfig::default())?;
        let mut lease = JobLease::try_acquire(&db, rnaa_core::jobs::JobStage::Export, None, &[])?
            .expect("lease");
        lease
            .database()
            .complete_owned_job(JobOutcome::Succeeded, None)?;
        let result = finish_boolean_job(&mut lease, Err(anyhow::anyhow!("original failure")));
        let message = format!("{:#}", result.unwrap_err());
        assert!(message.contains("original failure"), "{message}");
        assert!(
            message.contains("could not finalize failed job"),
            "{message}"
        );
        Ok(())
    }
}
