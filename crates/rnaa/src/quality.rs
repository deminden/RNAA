//! QC evidence evaluation, frozen cohort admission and reevaluation commands.
mod exclusions;
mod snapshot;
use crate::cli::{QcArgs, QcCommand, QcReevaluateArgs};
use crate::ingest::inputs::recover_interrupted_work;
use anyhow::{Context, Result, bail};
pub(crate) use exclusions::{exclusions, report_excluded};
use rnaa_storage::ProjectPaths;
use rnaa_storage::{
    ArtifactKind, Database, Fence, ProjectConfig, RunRecord, RunState,
    eligibility::{self, EligibilityChange, EligibilityState, QcPolicy},
    error::Condition,
    generations::{GenerationHead, OutputGroup},
};
pub use snapshot::Snapshot;
use std::collections::{BTreeMap, BTreeSet};

#[derive(Default)]
pub struct Summary {
    pub evaluated: u64,
    pub eligible: u64,
    pub rejected: u64,
    pub required: u64,
    pub invalid: u64,
    pub busy: u64,
    pub changed: u64,
}

pub fn refresh(
    db: &Database,
    config: &ProjectConfig,
    run: &str,
    fence: &Fence<'_>,
) -> Result<EligibilityChange> {
    let assessment = eligibility::assess(db, config, run, fence)?;
    db.record_eligibility(run, &assessment)
}
fn refresh_runs<'a>(
    db: &Database,
    config: &ProjectConfig,
    accessions: impl Iterator<Item = &'a str>,
) -> Result<Summary> {
    let mut summary = Summary::default();
    let fence = &db.job_fence();
    for run in accessions {
        let Some(change) = db.with_idle_run(run, |db| refresh(db, config, run, fence))? else {
            summary.busy += 1;
            continue;
        };
        summary.evaluated += 1;
        summary.changed += u64::from(change.changed);
        match change.current.descriptor.state {
            EligibilityState::Eligible => summary.eligible += 1,
            EligibilityState::Rejected => summary.rejected += 1,
            EligibilityState::PreprocessRequired => summary.required += 1,
            EligibilityState::InvalidEvidence => summary.invalid += 1,
        }
    }
    Ok(summary)
}

/// Omit settled decisions that carry no report evidence. A registered report
/// or changed policy still triggers the full check under the run writer lock.
pub(crate) fn reconcile(db: &Database, config: &ProjectConfig, runs: &[RunRecord]) -> Result<()> {
    config.quant.validate()?;
    let accessions = || runs.iter().map(|run| run.run_accession.as_str());
    let missing = eligibility::Assessment::without_report(QcPolicy::from_config(config));
    let reported = if missing.descriptor.policy.enabled {
        db.runs_with_artifacts(accessions(), &[ArtifactKind::PreprocessReport])?
    } else {
        BTreeSet::new()
    };
    let decisions = db.eligibilities_for(accessions())?;
    let pending = accessions().filter(|run| {
        reported.contains(*run)
            || decisions
                .get(*run)
                .is_none_or(|stored| stored.descriptor != missing.descriptor)
    });
    refresh_runs(db, config, pending)?;
    Ok(())
}

pub fn allowed(db: &Database, config: &ProjectConfig, run: &str) -> Result<bool> {
    if !config.quant.preprocess {
        return Ok(true);
    }
    Ok(db.eligibility(run)?.is_some_and(|value| {
        value.descriptor.policy == QcPolicy::from_config(config) && value.descriptor.eligible()
    }))
}
/// Eligibility for one scheduling pass. Workers still verify admission when
/// they acquire their leases, since a decision may change after this read.
pub(crate) struct SchedulingEligibility(
    Option<std::collections::HashMap<String, EligibilityState>>,
);

impl SchedulingEligibility {
    pub(crate) fn read<'a>(
        db: &Database,
        config: &ProjectConfig,
        candidates: impl Iterator<Item = &'a str>,
    ) -> Result<Self> {
        if !config.quant.preprocess {
            return Ok(Self(None));
        }
        let policy = QcPolicy::from_config(config);
        Ok(Self(Some(
            db.eligibilities_for(candidates)?
                .into_iter()
                .filter(|(_, value)| value.descriptor.policy == policy)
                .map(|(run, value)| (run, value.descriptor.state))
                .collect(),
        )))
    }

    pub(crate) fn allows(&self, run: &str) -> bool {
        self.0
            .as_ref()
            .is_none_or(|states| states.get(run).is_some_and(|state| state.eligible()))
    }

    pub(crate) fn needs_repair(&self, db: &Database, run: &str) -> Result<bool> {
        let state = self.0.as_ref().and_then(|states| states.get(run));
        Ok(state.is_some_and(|state| state.needs_preprocessing()) && raw_available(db, run)?)
    }
}
pub fn raw_available(db: &Database, run: &str) -> Result<bool> {
    Ok(db
        .list_artifacts_for_run(Some(run))?
        .iter()
        .any(|file| file.kind.is_raw_fastq() && std::path::Path::new(&file.path).is_file()))
}
pub fn blocked_count(db: &Database, config: &ProjectConfig, runs: &[RunRecord]) -> Result<usize> {
    if !config.quant.preprocess {
        return Ok(0);
    }
    let decisions =
        db.eligibilities_for(qc_candidates(runs).map(|run| run.run_accession.as_str()))?;
    Ok(count_blocked(runs, config, &decisions))
}

pub(crate) fn count_blocked(
    runs: &[RunRecord],
    config: &ProjectConfig,
    decisions: &BTreeMap<String, eligibility::StoredEligibility>,
) -> usize {
    if !config.quant.preprocess {
        return 0;
    }
    let policy = QcPolicy::from_config(config);
    qc_candidates(runs)
        .filter(|run| {
            !decisions.get(&run.run_accession).is_some_and(|decision| {
                decision.descriptor.policy == policy && decision.descriptor.eligible()
            })
        })
        .count()
}

/// Runs that QC has excluded, leaving out runs still waiting for a decision.
pub(crate) fn count_excluded(
    runs: &[RunRecord],
    config: &ProjectConfig,
    decisions: &BTreeMap<String, eligibility::StoredEligibility>,
) -> usize {
    let waiting = |run: &&RunRecord| {
        run.state == RunState::Verified
            && decisions.get(&run.run_accession).is_none_or(|decision| {
                decision.descriptor.state == eligibility::EligibilityState::PreprocessRequired
            })
    };
    let decided = runs
        .iter()
        .filter(|run| !waiting(run))
        .cloned()
        .collect::<Vec<_>>();
    count_blocked(&decided, config, decisions)
}

fn qc_candidates(runs: &[RunRecord]) -> impl Iterator<Item = &RunRecord> {
    runs.iter().filter(|run| {
        matches!(
            run.state,
            RunState::Verified
                | RunState::PreprocessDone
                | RunState::PreprocessFailed
                | RunState::QuantFailed
                | RunState::QuantDone
        )
    })
}

pub(crate) fn cmd_qc(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    args: QcArgs,
) -> Result<()> {
    match args.command {
        QcCommand::Samples { all, json } => {
            crate::count_limits::print(paths, db, config, (all, json))
        }
        QcCommand::Reevaluate(args) => cmd_qc_reevaluate(paths, db, config, args),
    }
}

fn cmd_qc_reevaluate(
    _paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    _args: QcReevaluateArgs,
) -> Result<()> {
    recover_interrupted_work(db)?;
    db.with_idle_analysis(|db| reevaluate_qc_idle(db, config))?
        .context("QC reevaluation requires the current analysis writer to finish")
}

fn reevaluate_qc_idle(db: &Database, config: &ProjectConfig) -> Result<()> {
    let runs = db.list_active_runs_for_progress()?;
    let summary = refresh_runs(
        db,
        config,
        runs.iter().map(|run| run.run_accession.as_str()),
    )?;
    println!("qc_reevaluated\t{}", summary.evaluated);
    println!("qc_passed\t{}", summary.eligible);
    println!(
        "qc_failed\t{}",
        summary.rejected + summary.required + summary.invalid
    );
    println!("qc_state_changes\t0");
    println!("qc_gate_outcome_changed\t{}", summary.changed);
    println!("qc_missing_reports\t{}", summary.required);
    println!("qc_invalid_evidence\t{}", summary.invalid);
    println!("qc_busy_runs\t{}", summary.busy);
    println!(
        "project_outputs_invalidated\t{}",
        if summary.changed > 0 { "yes" } else { "no" }
    );
    if summary.invalid > 0 {
        bail!(
            "QC evidence failed verification for {} run(s)",
            summary.invalid
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests;
