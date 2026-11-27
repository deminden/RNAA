//! Follow an already-running dependency producer without taking its ownership.
use super::restage;
use crate::context::ProjectCtx;
use crate::ingest::quant::{ReconcileRuns, reconcile_quant};
use anyhow::Result;
use rnaa_storage::{
    Database, ProjectConfig, ProjectPaths, ReferenceBundle, RunState, generations::OutputGroup,
    jobs::JobStage,
};
use std::collections::{HashMap, HashSet};

#[derive(Default)]
pub(crate) struct InterruptedDependencies {
    waiting: HashMap<String, String>,
}
impl InterruptedDependencies {
    pub(crate) fn capture(db: &Database) -> Result<Self> {
        let runs = db.list_active_runs_for_progress()?;
        let active = runs
            .iter()
            .filter(|run| matches!(run.state, RunState::Downloading | RunState::ExtractRunning))
            .map(|run| run.run_accession.as_str());
        let mut counted: HashSet<_> = db
            .generation_heads_for_subjects(OutputGroup::Quant, active)?
            .into_iter()
            .map(|head| head.subject)
            .collect();
        if counted.is_empty() {
            return Ok(Self::default());
        }
        let waiting = db
            .latest_running_jobs(&[JobStage::Download, JobStage::Extract])?
            .into_iter()
            .filter_map(|job| {
                let run = counted.take(job.resource.strip_prefix("run:")?)?;
                tracing::debug!(
                    %run,
                    attempt_id = %job.attempt_id,
                    "following active dependency producer"
                );
                Some((run, job.attempt_id))
            })
            .collect();
        Ok(Self { waiting })
    }

    pub(crate) fn contains(&self, run: &str) -> bool {
        self.waiting.contains_key(run)
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.waiting.is_empty()
    }

    pub(crate) fn poll(
        &mut self,
        db: &Database,
        paths: &ProjectPaths,
        config: &ProjectConfig,
        reference: &ReferenceBundle,
        failed: &mut HashSet<String>,
    ) -> Result<bool> {
        let mut interrupted = HashMap::new();
        let mut finished = Vec::new();
        let jobs = db.job_attempts(self.waiting.values().map(String::as_str))?;
        for (run, attempt) in &self.waiting {
            let Some(job) = jobs.get(attempt) else {
                finished.push(run.clone());
                continue;
            };
            if job.state == "RUNNING" {
                continue;
            } else if job.cancel_requested || matches!(job.state.as_str(), "CANCELLED" | "FAILED") {
                failed.insert(run.clone());
                finished.push(run.clone());
            } else if job.state == "INTERRUPTED"
                && db.run_state(run)?.is_some_and(|state| {
                    matches!(state, RunState::DownloadFailed | RunState::ExtractFailed)
                })
            {
                interrupted.insert(run.clone(), attempt.clone());
            } else {
                finished.push(run.clone());
            }
        }
        for run in finished {
            self.waiting.remove(&run);
        }
        if interrupted.is_empty() {
            return Ok(false);
        }
        let reconcile = || {
            reconcile_quant(
                ProjectCtx::new(paths, db, config),
                reference,
                ReconcileRuns::Interrupted(&interrupted),
            )
        };
        let Some(result) = reconcile()? else {
            return Ok(false);
        };
        // Consume this retry before staging. Transfer retry exhaustion must stay
        // a terminal failure for this invocation, with old counts intact.
        for run in interrupted.keys() {
            self.waiting.remove(run);
        }
        failed.extend(restage(&result.plans, db, paths, config)?);
        if result.plans.iter().any(|plan| plan.action.restores_trash()) {
            // Restoring changes availability. Recheck current QC and scientific
            // dependencies through the same protected planner before scheduling.
            reconcile()?;
        }
        Ok(true)
    }
}
