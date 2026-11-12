//! Protected count/QC reconciliation, including deferred source selections.
use super::*;
use rnaa_core::jobs::JobAttempt;
use std::collections::{HashMap, HashSet};

#[derive(Default)]
pub(crate) struct ReconciledRuns {
    pub plans: Vec<crate::ingest::recovery::Plan>,
    pub waiting: HashSet<String>,
    pub observed: Vec<JobAttempt>,
}

pub(crate) fn reconcile_source_runs(
    db: &Database,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    reference: &rnaa_core::ReferenceBundle,
    sources: &HashSet<String>,
) -> Result<Option<ReconciledRuns>> {
    db.with_idle_analysis(|db| {
        reconcile_quant_state_idle(db, paths, config, reference, None, Some(sources))
    })
}

pub(crate) fn reconcile_quant_state(
    db: &Database,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    reference: &rnaa_core::ReferenceBundle,
) -> Result<ReconciledRuns> {
    Ok(crate::ingest::idle::retry(db, config, None, || {
        db.with_idle_analysis(|db| {
            reconcile_quant_state_idle(db, paths, config, reference, None, None)
        })
    })?
    .unwrap_or_default())
}

/// Revisit only the interrupted dependencies observed by this invocation. The
/// analysis and run exclusion/replanning rules are identical to initial reconciliation.
/// None means another analysis still owns reconciliation; keep waiting.
pub(crate) fn reconcile_quant_dependencies(
    db: &Database,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    reference: &rnaa_core::ReferenceBundle,
    selected: &std::collections::HashMap<String, String>,
) -> Result<Option<Vec<crate::ingest::recovery::Plan>>> {
    db.with_idle_analysis(|db| {
        reconcile_quant_state_idle(db, paths, config, reference, Some(selected), None)
    })
    .map(|result| result.map(|runs| runs.plans))
}

fn reconcile_quant_state_idle(
    db: &Database,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    reference: &rnaa_core::model::ReferenceBundle,
    selected: Option<&HashMap<String, String>>,
    sources: Option<&HashSet<String>>,
) -> Result<ReconciledRuns> {
    let runs = db.list_active_runs()?;
    let mut result = ReconciledRuns::default();
    for queued in runs {
        if selected.is_some_and(|runs| !runs.contains_key(&queued.run_accession))
            || sources.is_some_and(|runs| !runs.contains(&queued.run_accession))
        {
            continue;
        }
        let expected = selected
            .and_then(|runs| runs.get(&queued.run_accession))
            .map(String::as_str);
        crate::ingest::reuse::preprocessing(db, paths, config, &queued)?;
        let mut observe = |job| result.observed.push(job);
        let Some((valid, plan)) = crate::ingest::idle::run_observing(
            db,
            config,
            &queued.run_accession,
            |db| {
                if !dependency_attempt_current(db, &queued.run_accession, expected)? {
                    return Ok((false, None));
                }
                reconcile_quant_run_idle(db, paths, config, reference, &queued.run_accession)
            },
            &mut observe,
        )?
        else {
            result.waiting.insert(queued.run_accession.clone());
            continue;
        };
        if plan.is_some() {
            let run = db
                .get_run(&queued.run_accession)?
                .context("recovery run disappeared")?;
            if crate::ingest::reuse::counts(db, paths, config, reference, &run, &mut observe)? {
                run_fastq_retention(db, paths, config, &queued.run_accession)?;
                continue;
            }
            // History verification releases the run lock. Another producer may
            // have restored reads or completed counts in that interval. Replan
            // under exclusion instead of publishing the earlier recovery action.
            if let Some((fresh_valid, fresh_plan)) = crate::ingest::idle::run_observing(
                db,
                config,
                &queued.run_accession,
                |db| {
                    if !dependency_attempt_current(db, &queued.run_accession, expected)? {
                        return Ok((false, None));
                    }
                    let (valid, plan) = reconcile_quant_run_idle(
                        db,
                        paths,
                        config,
                        reference,
                        &queued.run_accession,
                    )?;
                    if let Some(plan) = &plan {
                        let run = db
                            .get_run(&queued.run_accession)?
                            .context("recovery run disappeared")?;
                        plan.publish(db, &run)?;
                    }
                    Ok((valid, plan))
                },
                &mut observe,
            )? {
                if let Some(plan) = fresh_plan {
                    result.plans.push(plan);
                }
                if fresh_valid {
                    run_fastq_retention(db, paths, config, &queued.run_accession)?;
                }
            } else {
                result.waiting.insert(queued.run_accession.clone());
            }
        }
        if valid {
            run_fastq_retention(db, paths, config, &queued.run_accession)?;
        }
    }
    Ok(result)
}

/// A polled observation is not permission to retry a newer producer. Check the
/// exact interrupted owner again while holding run exclusion, including after
/// historical lookup releases that exclusion.
fn dependency_attempt_current(db: &Database, run: &str, expected: Option<&str>) -> Result<bool> {
    let Some(expected) = expected else {
        return Ok(true);
    };
    Ok(db.latest_run_job(run)?.is_some_and(|job| {
        job.attempt_id == expected && job.state == "INTERRUPTED" && !job.cancel_requested
    }))
}

fn reconcile_quant_run_idle(
    db: &Database,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    reference: &rnaa_core::ReferenceBundle,
    run_accession: &str,
) -> Result<(bool, Option<crate::ingest::recovery::Plan>)> {
    let Some(run) = db.get_run(run_accession)? else {
        return Ok((false, None));
    };
    // Another command may have replaced the report or source since the outer
    // refresh. Recovery decisions must inspect admission under the same run
    // exclusion that protects planning, rather than reuse that older decision.
    quality::refresh(db, config, run_accession)?;
    let reference_guard = reference::pin(db, reference, config, ReferenceScope::Index)?;
    let paths = paths.for_quant_run(db, run_accession)?;
    let complete = is_quant_done_state(run.state);
    // QC/report admission is independent of the validity of already-produced counts.
    let generation_valid = quant_generations_valid(db, run_accession, false)?;
    let reconciled =
        if generation_valid && rnaa_stages::quant::source_binding_current(db, &run, config)? {
            reconcile_current_quant_artifacts(db, &run, reference, &paths, config)?
        } else {
            None
        };
    if let Some(ReconciledQuant { artifacts, source }) = reconciled {
        if !quality::allowed(db, config, run_accession)? {
            if db
                .eligibility(run_accession)?
                .is_some_and(|value| value.descriptor.needs_preprocessing())
            {
                let plan = crate::ingest::recovery::Plan::capture(
                    db,
                    &paths,
                    config,
                    reference,
                    &run,
                    crate::ingest::recovery::Purpose::QcReport,
                )?;
                return Ok((false, Some(plan)));
            }
            return Ok((false, None));
        }
        if !complete {
            finalize_quant_success(
                db,
                config,
                &run,
                ReconciledQuant { artifacts, source },
                &reference_guard,
                false,
                "quantification reconciled from existing outputs",
            )?;
        } else {
            let source_guard = source.verify_current(db, &run, config)?;
            db.atomic(|db| source_guard.verify_catalog(db, &run, config))?;
        }
        return Ok((true, None));
    }
    let has_previous = complete
        || db
            .generation_head(OutputGroup::Quant, run_accession)?
            .is_some();
    if has_previous {
        let plan = crate::ingest::recovery::Plan::capture(
            db,
            &paths,
            config,
            reference,
            &run,
            crate::ingest::recovery::Purpose::Counts,
        )?;
        return Ok((false, Some(plan)));
    }
    Ok((false, None))
}
