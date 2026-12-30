//! Protected count/QC reconciliation, including deferred source selections.
use super::*;
use crate::ingest::recovery::{Action, InterruptedDependencies, Plan, Purpose};
use crate::progress::Steps;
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
    let mut steps = matches!(selection, ReconcileRuns::Startup(_))
        .then(|| Steps::new("checking runs", runs.len() as u64));
    for queued in runs {
        if let Some(steps) = &mut steps {
            steps.advance();
        }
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
    let again = result.plans.iter().filter(|plan| plan.for_extras);
    let runs = again.count();
    if runs > 0 {
        // Restored reads are planned a second time in the same command.
        static NOTED: std::sync::Once = std::sync::Once::new();
        NOTED.call_once(|| {
            let quant = &config.quant;
            let which = if quant.recount_before.is_some() {
                "quantified runs that are counted again as asked for".to_owned()
            } else {
                let missing = [
                    (quant.recount_classes, "read classes"),
                    (quant.unique_counts, "unique counts"),
                    (quant.recount_bootstraps, "the requested bootstraps"),
                ];
                let missing = missing.into_iter().filter(|(asked, _)| *asked);
                let missing: Vec<_> = missing.map(|(_, name)| name).collect();
                format!("quantified runs without {}", missing.join(" or "))
            };
            eprintln!(
                "note: {which}: {runs}. Counting them needs the \
                 reads again, which are downloaded if they are no longer on disk."
            );
        });
    }
    Ok(result)
}

/// Whether the selected counts are current apart from unique fragments and bootstraps.
fn counts_without_extras(
    project: ProjectCtx<'_>,
    run: &RunRecord,
    reference: &ReferenceSelection,
    fence: &Fence<'_>,
) -> Result<bool> {
    let ProjectCtx { paths, db, config } = project;
    let (paths, selected) = paths.with_count_selection(db, &run.run_accession)?;
    let mut plain = config.clone();
    plain.quant.unique_counts = false;
    plain.quant.recount_bootstraps = false;
    plain.quant.recount_classes = false;
    plain.quant.recount_before = None;
    Ok(reconcile_current_quant_artifacts(
        ProjectCtx::new(&paths, db, &plain),
        selected.map(|head| (head, QuantArtifacts::for_run(&paths, &run.run_accession))),
        run,
        reference,
        None,
        SamplingThreads::Requested,
        fence,
    )?
    .is_some())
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
    let eligibility = quality::refresh(db, config, run_accession, fence)?.current;
    let (paths, selected) = paths.with_count_selection(db, run_accession)?;
    let complete = run.state == RunState::QuantDone;
    if selected.is_none() && !complete {
        return Ok(Reconciliation::Unchanged);
    }
    let reference_guard = db.pin_reference(reference, config, ReferenceScope::Index)?;
    // Counts from outside, such as those of a queue, have no reads here to repeat them.
    if complete
        && rnaa_ingest::quant::external_quant_matches(
            run_accession,
            &paths.quant_run_dir(run_accession),
            &reference_guard.index,
            fence,
        )?
    {
        return Ok(Reconciliation::Unchanged);
    }
    // QC/report admission is independent of the validity of already-produced counts.
    let purpose = if let Some(reconciled) = reconcile_current_quant_artifacts(
        ProjectCtx::new(&paths, db, config),
        selected.map(|head| (head, QuantArtifacts::for_run(&paths, run_accession))),
        &run,
        &reference_guard,
        None,
        SamplingThreads::Requested,
        fence,
    )? {
        if eligibility.descriptor.eligible() {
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
        if !eligibility.descriptor.needs_preprocessing() {
            return Ok(Reconciliation::Unchanged);
        }
        Purpose::QcReport
    } else {
        Purpose::Counts
    };
    if let Some(plans) = plans {
        let mut plan = Plan::capture(db, config, &reference_guard, &run, purpose)?;
        plan.for_extras = purpose == Purpose::Counts
            && config.quant.asks_for_recounts()
            && counts_without_extras(project, &run, &reference_guard, fence)?;
        if plan.for_extras && complete && plan.action == Action::Blocked {
            tracing::warn!(
                run = run_accession,
                "its reads are unavailable, so it keeps its counts as they are"
            );
            return Ok(Reconciliation::Unchanged);
        }
        plan.publish(db, &run)?;
        plans.push(plan);
    }
    Ok(Reconciliation::Recovery)
}
