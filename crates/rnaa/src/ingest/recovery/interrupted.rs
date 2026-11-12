//! Follow an already-running dependency producer without taking its ownership.
use super::{Action, restage};
use crate::ingest::quant::reconcile_quant_dependencies;
use anyhow::Result;
use rnaa_core::{
    Database, ProjectConfig, ProjectPaths, ReferenceBundle, RunState, generations::OutputGroup,
};
use std::collections::{HashMap, HashSet};

#[derive(Default)]
pub(crate) struct InterruptedDependencies {
    waiting: HashMap<String, String>,
}
impl InterruptedDependencies {
    pub(crate) fn capture(db: &Database) -> Result<Self> {
        let mut waiting = HashMap::new();
        for run in
            db.list_active_runs_in_states(&[RunState::Downloading, RunState::ExtractRunning])?
        {
            if db
                .generation_head(OutputGroup::Quant, &run.run_accession)?
                .is_some()
                && let Some(job) = db.latest_run_job(&run.run_accession)?
                && matches!(job.stage.as_str(), "download" | "extract")
                && job.state == "RUNNING"
            {
                waiting.insert(run.run_accession, job.attempt_id);
            }
        }
        Ok(Self { waiting })
    }

    pub(crate) fn poll(
        &mut self,
        db: &Database,
        paths: &ProjectPaths,
        config: &ProjectConfig,
        reference: &ReferenceBundle,
        failed: &mut HashSet<String>,
    ) -> Result<(bool, bool)> {
        let mut interrupted = HashMap::new();
        let mut finished = Vec::new();
        for (run, attempt) in &self.waiting {
            let Some(job) = db.latest_run_job(run)? else {
                finished.push(run.clone());
                continue;
            };
            // Only the exact producer observed at entry can trigger a retry.
            // A cancelled/failed producer or any replacement belongs to another
            // decision; do not turn its terminal outcome into a retry loop.
            if job.attempt_id != *attempt || job.cancel_requested {
                finished.push(run.clone());
            } else if job.state == "INTERRUPTED"
                && db.get_run(run)?.is_some_and(|run| {
                    matches!(
                        run.state,
                        RunState::DownloadFailed | RunState::ExtractFailed
                    )
                })
            {
                interrupted.insert(run.clone(), attempt.clone());
            } else if job.state != "RUNNING" {
                finished.push(run.clone());
            }
        }
        for run in finished {
            self.waiting.remove(&run);
        }
        if interrupted.is_empty() {
            return Ok((false, !self.waiting.is_empty()));
        }
        let Some(plans) = reconcile_quant_dependencies(db, paths, config, reference, &interrupted)?
        else {
            return Ok((false, true));
        };
        // Consume this retry before staging. Transfer retry exhaustion must stay
        // a terminal failure for this invocation, with old counts intact.
        for run in interrupted.keys() {
            self.waiting.remove(run);
        }
        failed.extend(restage(&plans, db, paths, config)?);
        if plans
            .iter()
            .any(|plan| matches!(plan.action, Action::RestoreTrash | Action::RestoreArchive))
        {
            // Restoring changes availability. Recheck current QC and scientific
            // dependencies through the same protected planner before scheduling.
            reconcile_quant_dependencies(db, paths, config, reference, &interrupted)?;
        }
        Ok((true, !self.waiting.is_empty()))
    }
}
