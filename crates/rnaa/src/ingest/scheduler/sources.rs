//! Follow exact archive owners and reconcile selected evidence before consumers.
use super::*;
use crate::ingest::quant::{ReconcileRuns, reconcile_quant};
use rnaa_storage::jobs::JobAttempt;

fn stop(state: &mut QuantSchedulerState, run: String) {
    state.reconcile_sources.remove(&run);
    state.attempts.insert(run.clone(), BLOCKED_STAGES);
    state.failed_sources.insert(run);
}

fn failed(
    db: &Database,
    state: &mut QuantSchedulerState,
    run: String,
    job: &JobAttempt,
) -> Result<()> {
    if job.stage == JobStage::ExtractSource {
        db.with_idle_run(&run, |db| {
            if db
                .latest_run_job(&run)?
                .is_some_and(|latest| latest.attempt_id == job.attempt_id)
                && db.run_state(&run)?.is_some_and(|state| {
                    matches!(
                        state,
                        RunState::ExtractPending
                            | RunState::Downloaded
                            | RunState::Verified
                            | RunState::PreprocessFailed
                            | RunState::QuantFailed
                    )
                })
            {
                db.set_run_state(
                    &run,
                    RunState::ExtractFailed,
                    Some(
                        job.last_error
                            .as_deref()
                            .unwrap_or("archive source selection failed"),
                    ),
                )?;
            }
            Ok(())
        })?;
    }
    stop(state, run);
    Ok(())
}

pub(super) fn completed(
    db: &Database,
    state: &mut QuantSchedulerState,
    completed: Vec<(String, String)>,
) -> Result<()> {
    let observations = db.job_attempts(completed.iter().map(|(_, attempt)| attempt.as_str()))?;
    for (run, attempt) in completed {
        let job = observations
            .get(&attempt)
            .ok_or_else(|| anyhow::anyhow!("completed source owner disappeared"))?;
        if job.state == "SUCCEEDED" && !job.cancel_requested {
            state.reconcile_sources.insert(run);
        } else if job.state == "RUNNING" {
            anyhow::bail!("source task ended without a terminal ownership record");
        } else {
            failed(db, state, run, job)?;
        }
    }
    Ok(())
}

pub(super) fn remember(
    db: &Database,
    state: &mut QuantSchedulerState,
    job: JobAttempt,
) -> Result<()> {
    if !matches!(job.stage, JobStage::Extract | JobStage::ExtractSource) {
        return Ok(());
    }
    let Some(run) = job.run_accession else {
        return Ok(());
    };
    // Initial reconciliation and a post-restoration refresh may see different
    // tokens. Resolve every observed owner; replacing one could erase cancellation.
    if state.failed_sources.contains(&run) {
        return Ok(());
    }
    let attempts = state.observed_extract.entry(run.clone()).or_default();
    if attempts.insert(job.attempt_id.clone()) {
        db.append_event(
            "extract",
            Some(&run),
            "waiting for existing extraction owner",
            serde_json::json!({"attempt_id":job.attempt_id,"stage":job.stage}),
        )?;
        tracing::debug!(run, attempt_id = %job.attempt_id, "waiting for existing extraction owner");
    }
    if job.stage == JobStage::ExtractSource {
        state.reconcile_sources.insert(run.clone());
    }
    Ok(())
}

pub(super) fn observe(db: &Database, state: &mut QuantSchedulerState) -> Result<Vec<RunRecord>> {
    // Inspect the observed attempt itself, rather than losing a cancellation when
    // another command has already claimed the next fencing token.
    let observed = std::mem::take(&mut state.observed_extract);
    let observations = db.job_attempts(observed.values().flatten().map(String::as_str))?;
    for (run, attempts) in observed {
        for attempt in attempts {
            let Some(job) = observations.get(&attempt) else {
                continue;
            };
            if job.cancel_requested || matches!(job.state.as_str(), "FAILED" | "CANCELLED") {
                failed(db, state, run.clone(), job)?;
                state.observed_extract.remove(&run);
                break;
            } else if job.state == "SUCCEEDED" {
                state.reconcile_sources.insert(run.clone());
                state.record_attempt(&run, JobStage::ExtractSource);
            } else if job.state == "RUNNING" {
                state
                    .observed_extract
                    .entry(run.clone())
                    .or_default()
                    .insert(attempt);
            }
        }
    }
    let runs = db.list_active_runs_for_progress()?;
    let active_runs: HashSet<&str> = runs.iter().map(|run| run.run_accession.as_str()).collect();
    for job in db.latest_running_jobs(&[JobStage::Extract, JobStage::ExtractSource])? {
        if job
            .resource
            .strip_prefix("run:")
            .is_none_or(|run| !active_runs.contains(run))
            || state
                .workers
                .tasks
                .iter()
                .any(|task| task.attempt_id == job.attempt_id)
        {
            continue;
        }
        remember(db, state, job)?;
    }
    Ok(runs)
}

pub(super) fn reconcile(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    reference: &rnaa_storage::ReferenceBundle,
    state: &mut QuantSchedulerState,
) -> Result<Option<bool>> {
    // Restoration needs maintenance exclusion. Drain our own readers first;
    // unrelated ready workers can finish while source evidence is pending.
    if state.reconcile_sources.is_empty() || state.has_workers() {
        return Ok(None);
    }
    let requested = state.reconcile_sources.clone();
    let Some(result) = reconcile_quant(
        ProjectCtx::new(paths, db, config),
        reference,
        ReconcileRuns::Sources(&state.reconcile_sources),
    )?
    else {
        return Ok(None);
    };
    let staged_work = !result.plans.is_empty();
    state.reconcile_sources = result.waiting;
    for job in result.observed {
        remember(db, state, job)?;
    }
    let restored = result
        .plans
        .iter()
        .filter(|plan| {
            matches!(
                plan.action,
                super::super::recovery::Action::RestoreTrash
                    | super::super::recovery::Action::RestoreArchive
            )
        })
        .map(|plan| plan.run.clone())
        .collect::<HashSet<_>>();
    let failures = super::super::recovery::restage(&result.plans, db, paths, config)?;
    for run in failures {
        stop(state, run);
    }
    state.reconcile_sources.extend(
        restored
            .into_iter()
            .filter(|run| !state.failed_sources.contains(run)),
    );
    // Merely revisiting the same live owner is not scheduling progress. Let the
    // driver sleep between polls instead of spinning through catalog reads.
    Ok(Some(staged_work || state.reconcile_sources != requested))
}
