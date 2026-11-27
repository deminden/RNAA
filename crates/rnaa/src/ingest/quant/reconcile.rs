//! Protected count/QC reconciliation, including deferred source selections.
use super::*;
use crate::ingest::recovery::{InterruptedDependencies, Plan, Purpose};
use rnaa_storage::jobs::JobAttempt;
use std::collections::{HashMap, HashSet};

#[derive(Default)]
pub(crate) struct ReconciledRuns {
    pub plans: Vec<Plan>,
    pub waiting: HashSet<String>,
    pub observed: Vec<JobAttempt>,
}

#[derive(Clone, Copy)]
pub(in crate::ingest) enum ReconcileRuns<'a> {
    Startup(Option<&'a InterruptedDependencies>),
    Sources(&'a HashSet<String>),
    Interrupted(&'a HashMap<String, String>),
}

enum Reconciliation {
    Current,
    Unchanged,
    Recovery,
}

pub(in crate::ingest) fn reconcile_quant(
    project: ProjectCtx<'_>,
    reference: &rnaa_storage::ReferenceBundle,
    selection: ReconcileRuns<'_>,
) -> Result<Option<ReconciledRuns>> {
    let reconcile = || {
        project.db.with_idle_analysis(|db| {
            reconcile_idle(ProjectCtx { db, ..project }, reference, selection)
        })
    };
    if matches!(selection, ReconcileRuns::Startup(_)) {
        crate::ingest::idle::retry(project.db, project.config, None, reconcile)
    } else {
        reconcile()
    }
}

fn reconcile_idle(
    project: ProjectCtx<'_>,
    reference: &rnaa_storage::ReferenceBundle,
    selection: ReconcileRuns<'_>,
) -> Result<ReconciledRuns> {
    let ProjectCtx { paths, db, config } = project;
    let runs = db.list_active_runs_for_progress()?;
    let mut result = ReconciledRuns::default();
    for queued in runs {
        let accession = &queued.run_accession;
        let expected = match selection {
            ReconcileRuns::Startup(waiting)
                if waiting.is_some_and(|runs| runs.contains(accession)) =>
            {
                continue;
            }
            ReconcileRuns::Sources(runs) if !runs.contains(accession) => continue,
            ReconcileRuns::Interrupted(runs) => match runs.get(accession) {
                Some(attempt) => Some(attempt.as_str()),
                None => continue,
            },
            _ => None,
        };
        crate::ingest::reuse::preprocessing(db, config, &queued, None, &db.job_fence())?;
        let mut observe = |job| result.observed.push(job);
        let reconcile = |mut plans: Option<&mut Vec<Plan>>, observe: &mut _| {
            crate::ingest::idle::run_observing(
                db,
                config,
                accession,
                |db| {
                    reconcile_run(
                        ProjectCtx { db, ..project },
                        reference,
                        accession,
                        expected,
                        plans.as_deref_mut(),
                    )
                },
                observe,
            )
        };
        let resolved = match reconcile(None, &mut observe)? {
            Some(Reconciliation::Recovery) => {
                let run = db
                    .get_run_for_ingest(accession)?
                    .context("recovery run disappeared")?;
                if crate::ingest::reuse::counts(db, paths, config, reference, &run, &mut observe)? {
                    Some(Reconciliation::Current)
                } else {
                    // History lookup releases run exclusion. Recheck and plan under
                    // the same exclusion that protects publication.
                    reconcile(Some(&mut result.plans), &mut observe)?
                }
            }
            resolved => resolved,
        };
        match resolved {
            Some(Reconciliation::Current) => {
                run_fastq_retention(db, paths, config, accession)?;
            }
            Some(Reconciliation::Unchanged | Reconciliation::Recovery) => {}
            None => {
                result.waiting.insert(accession.clone());
            }
        }
    }
    Ok(result)
}

fn reconcile_run(
    project: ProjectCtx<'_>,
    reference: &rnaa_storage::ReferenceBundle,
    run_accession: &str,
    expected_attempt: Option<&str>,
    plans: Option<&mut Vec<Plan>>,
) -> Result<Reconciliation> {
    let ProjectCtx { paths, db, config } = project;
    // Recheck the observed interrupted owner under each acquisition, including
    // after the historical lookup has released run exclusion.
    if let Some(expected) = expected_attempt
        && !db.latest_run_job(run_accession)?.is_some_and(|job| {
            job.attempt_id == expected && job.state == "INTERRUPTED" && !job.cancel_requested
        })
    {
        return Ok(Reconciliation::Unchanged);
    }
    let Some(run) = db.get_run_for_ingest(run_accession)? else {
        return Ok(Reconciliation::Unchanged);
    };
    // Another command may have replaced the report or source since the outer
    // refresh. Recovery decisions must inspect admission under the same run
    // exclusion that protects planning, rather than reuse that older decision.
    let fence = &db.job_fence();
    quality::refresh(db, config, run_accession, fence)?;
    let reference_guard = reference::pin(db, reference, config, ReferenceScope::Index)?;
    let paths = paths.for_quant_run(db, run_accession)?;
    let complete = is_quant_done_state(run.state);
    // QC/report admission is independent of the validity of already-produced counts.
    let purpose = if let Some(reconciled) = reconcile_current_quant_artifacts(
        ProjectCtx::new(&paths, db, config),
        &run,
        &reference_guard,
        None,
        SamplingThreads::Requested,
        fence,
    )? {
        if quality::allowed(db, config, run_accession)? {
            if !complete {
                finalize_existing_quant(db, config, &run, reconciled, &reference_guard, None)?;
            } else {
                let source_guard = reconciled.source.verify_current(
                    db,
                    &run,
                    config,
                    InputPolicy::Quantify,
                    fence,
                )?;
                db.atomic(|db| {
                    source_guard.verify_catalog(db, &run, config, InputPolicy::Quantify)
                })?;
            }
            return Ok(Reconciliation::Current);
        }
        if !db
            .eligibility(run_accession)?
            .is_some_and(|value| value.descriptor.needs_preprocessing())
        {
            return Ok(Reconciliation::Unchanged);
        }
        Purpose::QcReport
    } else if complete
        || db
            .generation_head(OutputGroup::Quant, run_accession)?
            .is_some()
    {
        Purpose::Counts
    } else {
        return Ok(Reconciliation::Unchanged);
    };
    if let Some(plans) = plans {
        let plan = Plan::capture(db, &paths, config, &reference_guard, &run, purpose)?;
        plan.publish(db, &run)?;
        plans.push(plan);
    }
    Ok(Reconciliation::Recovery)
}
