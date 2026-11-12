//! Follow exact archive owners and reconcile selected evidence before consumers.
use super::*;
use rnaa_core::jobs::JobAttempt;
use rnaa_stages::extract::EXTRACTION_SOURCE_STAGE;

fn stop(state: &mut QuantSchedulerState, run: String) {
    state.reconcile_sources.remove(&run);
    state.attempted_source.insert(run.clone());
    state.attempted_extract.insert(run.clone());
    state.attempted_preprocess.insert(run.clone());
    state.attempted_quant.insert(run.clone());
    state.failed_sources.insert(run);
}

fn failed(
    db: &Database,
    state: &mut QuantSchedulerState,
    run: String,
    job: &JobAttempt,
) -> Result<()> {
    if job.stage == EXTRACTION_SOURCE_STAGE {
        db.with_idle_run(&run, |db| {
            if db
                .latest_run_job(&run)?
                .is_some_and(|latest| latest.attempt_id == job.attempt_id)
                && db.get_run(&run)?.is_some_and(|run| {
                    matches!(
                        run.state,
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
    for (run, attempt) in completed {
        let job = db
            .job_attempt(&attempt)?
            .ok_or_else(|| anyhow::anyhow!("completed source owner disappeared"))?;
        if job.state == "SUCCEEDED" && !job.cancel_requested {
            state.reconcile_sources.insert(run);
        } else if job.state == "RUNNING" {
            anyhow::bail!("source task ended without a terminal ownership record");
        } else {
            failed(db, state, run, &job)?;
        }
    }
    Ok(())
}

pub(super) fn remember(
    db: &Database,
    state: &mut QuantSchedulerState,
    job: JobAttempt,
) -> Result<()> {
    if !matches!(job.stage.as_str(), "extract" | EXTRACTION_SOURCE_STAGE) {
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
    }
    if job.stage == EXTRACTION_SOURCE_STAGE {
        state.reconcile_sources.insert(run.clone());
    }
    Ok(())
}

pub(super) fn observe(db: &Database, state: &mut QuantSchedulerState) -> Result<()> {
    // Inspect the observed attempt itself, rather than losing a cancellation when
    // another command has already claimed the next fencing token.
    for (run, attempts) in std::mem::take(&mut state.observed_extract) {
        for attempt in attempts {
            let Some(job) = db.job_attempt(&attempt)? else {
                continue;
            };
            if job.cancel_requested || matches!(job.state.as_str(), "FAILED" | "CANCELLED") {
                failed(db, state, run.clone(), &job)?;
                state.observed_extract.remove(&run);
                break;
            } else if job.state == "SUCCEEDED" {
                state.reconcile_sources.insert(run.clone());
                state.attempted_source.insert(run.clone());
            } else if job.state == "RUNNING" {
                state
                    .observed_extract
                    .entry(run.clone())
                    .or_default()
                    .insert(attempt);
            }
        }
    }
    for run in db.list_active_runs()? {
        let Some(job) = db.latest_run_job(&run.run_accession)? else {
            continue;
        };
        if job.state != "RUNNING"
            || state
                .source_tasks
                .iter()
                .chain(&state.extract_tasks)
                .any(|task| task.attempt_id == job.attempt_id)
        {
            continue;
        }
        remember(db, state, job)?;
    }
    Ok(())
}

pub(super) fn reconcile(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    reference: &rnaa_core::ReferenceBundle,
    state: &mut QuantSchedulerState,
) -> Result<bool> {
    // Restoration needs maintenance exclusion. Drain our own readers first;
    // unrelated ready workers can finish while source evidence is pending.
    if state.reconcile_sources.is_empty()
        || !state.source_tasks.is_empty()
        || !state.extract_tasks.is_empty()
        || !state.preprocess_tasks.is_empty()
        || !state.quant_tasks.is_empty()
    {
        return Ok(false);
    }
    let requested = state.reconcile_sources.clone();
    let Some(result) = super::super::quant::reconcile_source_runs(
        db,
        paths,
        config,
        reference,
        &state.reconcile_sources,
    )?
    else {
        return Ok(false);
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
    Ok(staged_work || state.reconcile_sources != requested)
}
