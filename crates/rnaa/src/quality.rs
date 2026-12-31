//! QC evidence evaluation, frozen cohort admission and reevaluation commands.
use crate::cli::{QcArgs, QcCommand, QcReevaluateArgs};
use crate::ingest::inputs::recover_interrupted_work;
use anyhow::{Context, Result, bail};
use rnaa_storage::ProjectPaths;
use rnaa_storage::{
    ArtifactKind, Database, Fence, ProjectConfig, RunRecord, RunState,
    eligibility::{self, EligibilityChange, EligibilityState, QcPolicy},
    error::Condition,
    generations::{GenerationHead, OutputGroup},
};
use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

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

/// Print a line for each run that trimming excluded: the limit that it crossed,
/// what became of its reads, and where the report is. Returns the number of
/// runs that are not eligible.
pub(crate) fn report_excluded(
    db: &Database,
    config: &ProjectConfig,
    runs: &[RunRecord],
) -> Result<usize> {
    let blocked = blocked_count(db, config, runs)?;
    if blocked == 0 {
        return Ok(0);
    }
    let accessions = || runs.iter().map(|run| run.run_accession.as_str());
    let mut decisions = db.eligibilities_for(accessions())?;
    decisions.retain(|_, decision| decision.descriptor.state == EligibilityState::Rejected);
    for run in db.report_runs(&db.job_fence())? {
        let Some(decision) = decisions.get(&run.run_accession) else {
            continue;
        };
        eprintln!(
            "excluded: {} after trimming: {}{}",
            run.run_accession,
            why_excluded(decision, run.qc.as_ref()),
            decision
                .descriptor
                .evidence
                .as_ref()
                .map_or_else(String::new, |evidence| format!(
                    " [report: {}]",
                    evidence.report.path
                )),
        );
        if let Some(evidence) = &decision.descriptor.evidence
            && let Some(hint) = short_mate_hint(Path::new(&evidence.report.path))
        {
            eprintln!("note: {}: {hint}", run.run_accession);
        }
    }
    if !decisions.is_empty() {
        eprintln!(
            "note: the limits are under [quant.qc_gate] in rnaa.toml. After changing them run `rnaa qc reevaluate`, which reads the kept reports, and `rnaa quant`"
        );
    }
    Ok(blocked)
}

/// The limits that a run crossed, and what trimming did with its reads.
fn why_excluded(
    decision: &eligibility::StoredEligibility,
    qc: Option<&rnaa_storage::ReportRunQc>,
) -> String {
    let reason = decision.descriptor.reason.as_deref();
    format!(
        "{}{}",
        reason.unwrap_or("no reason was recorded"),
        qc.map_or_else(String::new, |qc| format!(". {}", trimming_rates(qc))),
    )
}

/// The runs that trimming excluded by the present limits, and why. They stay excluded
/// until a limit changes.
pub(crate) fn exclusions(
    db: &Database,
    config: &ProjectConfig,
    runs: &[RunRecord],
) -> Result<BTreeMap<String, String>> {
    if !config.quant.preprocess {
        return Ok(BTreeMap::new());
    }
    let policy = QcPolicy::from_config(config);
    let candidates = qc_candidates(runs).filter(|run| run.state != RunState::QuantDone);
    let mut decisions = db.eligibilities_for(candidates.map(|run| run.run_accession.as_str()))?;
    decisions.retain(|_, decision| {
        decision.descriptor.state == EligibilityState::Rejected
            && decision.descriptor.policy == policy
    });
    if decisions.is_empty() {
        return Ok(BTreeMap::new());
    }
    let reported = db.report_runs(&db.job_fence())?;
    let explained = decisions.into_iter().map(|(run, decision)| {
        let qc = reported
            .iter()
            .find(|reported| reported.run_accession == run)
            .and_then(|reported| reported.qc.as_ref());
        let mut why = why_excluded(&decision, qc);
        if let Some(evidence) = &decision.descriptor.evidence
            && let Some(hint) = short_mate_hint(Path::new(&evidence.report.path))
        {
            why = format!("{why}. {hint}");
        }
        (run, why)
    });
    Ok(explained.collect())
}

/// Name the likely library if one mate of nearly all pairs is only a tag.
fn short_mate_hint(report: &Path) -> Option<String> {
    let report: serde_json::Value = serde_json::from_slice(&std::fs::read(report).ok()?).ok()?;
    let number = |pointer| report.pointer(pointer).and_then(serde_json::Value::as_f64);
    let first = number("/summary/before_filtering/read1_mean_length")?;
    let second = number("/summary/before_filtering/read2_mean_length")?;
    let too_short = number("/filtering_result/too_short_reads")?;
    let reads = number("/summary/before_filtering/total_reads")?;
    let (long, short, mate) = if first < second {
        (second, first, 2)
    } else {
        (first, second, 1)
    };
    let tagged = short <= 32.0 && long >= 2.0 * short && too_short > reads / 2.0;
    tagged.then(|| {
        format!(
            "mate 1 has {first:.0} bases on average and mate 2 has {second:.0}. A mate this short is usually a barcode or a UMI, as in single-cell and tag libraries, and not a part of the transcript. Leave the run out with `rnaa remove`, or, if the cells may be counted together, add the file of mate {mate} alone with `rnaa add --fastq FILE --run NAME`"
        )
    })
}

/// What trimming did with the reads of a run.
pub(crate) fn trimming_rates(qc: &rnaa_storage::ReportRunQc) -> String {
    let share = |count: u64| 100.0 * count as f64 / qc.reads.max(1) as f64;
    format!(
        "Of {} reads, {:.1}% passed; {:.1}% had low quality, {:.1}% were too short, {:.1}% had too many N, {:.1}% had low complexity",
        qc.reads,
        100.0 * qc.pass_rate,
        share(qc.low_quality),
        share(qc.too_short),
        share(qc.too_many_n),
        share(qc.low_complexity),
    )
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

/// Freeze both admitted and excluded quantified runs. A newly quantified run or
/// an eligibility change invalidates publication even if it was not fitted.
pub struct Snapshot {
    cohort: rnaa_storage::cohorts::CohortSnapshot,
    policy: QcPolicy,
    decisions: BTreeMap<String, String>,
    abundances: BTreeMap<String, Option<rnaa_storage::fingerprint::InputIdentity>>,
    quant_heads: BTreeMap<String, String>,
    pub eligible: BTreeSet<String>,
    limits: rnaa_storage::config::CountLimits,
    reports: Vec<rnaa_storage::ManifestArtifact>,
}

type VerifiedCountSources = (Vec<RunRecord>, Vec<GenerationHead>);

fn quantified_accessions(runs: &[RunRecord]) -> impl Iterator<Item = &str> {
    runs.iter()
        .filter(|run| run.state == RunState::QuantDone)
        .map(|run| run.run_accession.as_str())
}

impl Snapshot {
    pub(crate) fn cohort(&self) -> &rnaa_storage::cohorts::CohortSnapshot {
        &self.cohort
    }

    pub(crate) fn request_encoded_bound(&self, fence: &Fence<'_>) -> Result<u64> {
        let bytes = rnaa_storage::util::json_size_checked(
            &(&self.reports, &self.decisions, &self.abundances),
            fence,
        )?;
        bytes
            .checked_add(self.cohort.identity_encoded_bytes(fence)?)
            .context("cohort request encoding size overflow")
    }

    /// Validate eligible candidates while holding the same run lock as QC.
    /// A count validator returning false has excluded the run from quantification.
    pub(crate) fn admit<'a>(
        db: &Database,
        config: &ProjectConfig,
        candidates: impl IntoIterator<Item = &'a str>,
        mut validate_counts: impl FnMut(&Database, &str, &Fence<'_>) -> Result<bool>,
    ) -> Result<(Self, Vec<RunRecord>)> {
        let candidates = candidates.into_iter().collect::<BTreeSet<_>>();
        let fence = &db.job_fence();
        let (snapshot, mut runs) = Self::capture_impl(db, config, fence, |db, run| {
            let assessment = eligibility::assess(db, config, run, fence)?;
            if assessment.descriptor.eligible()
                && candidates.contains(run)
                && !validate_counts(db, run, fence)?
            {
                // An invalidated count leaves the quantified cohort.
                return Ok(None);
            }
            Ok(Some(db.record_eligibility(run, &assessment)?.current))
        })?;
        runs.retain(|run| {
            candidates.contains(run.run_accession.as_str())
                && snapshot.eligible.contains(&run.run_accession)
        });
        Ok((snapshot, runs))
    }

    /// Observe existing eligibility without changing QC decisions or stage state.
    /// Stale or absent evidence is rejected rather than refreshed implicitly.
    pub(crate) fn observe(
        db: &Database,
        config: &ProjectConfig,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        Self::capture_impl(db, config, fence, |db, run| {
            verified_eligibility(db, config, run, fence).map(Some)
        })
        .map(|(snapshot, _)| snapshot)
    }

    fn capture_impl(
        db: &Database,
        config: &ProjectConfig,
        fence: &Fence<'_>,
        mut decide: impl FnMut(&Database, &str) -> Result<Option<eligibility::StoredEligibility>>,
    ) -> Result<(Self, Vec<RunRecord>)> {
        let (cohort, runs) = rnaa_storage::cohorts::CohortSnapshot::capture(db)?;
        let heads =
            db.generation_heads_for_subjects(OutputGroup::Quant, quantified_accessions(&runs))?;
        let paths = ProjectPaths::new(db.project()?.root_dir).with_generation_selection(&heads)?;
        let mut snapshot = Self {
            cohort,
            policy: QcPolicy::from_config(config),
            decisions: Default::default(),
            abundances: Default::default(),
            quant_heads: heads
                .into_iter()
                .map(|head| (head.subject, head.generation_id))
                .collect(),
            eligible: Default::default(),
            limits: Default::default(),
            reports: Vec::new(),
        };
        for run in quantified_accessions(&runs) {
            let Some(decision) =
                db.with_idle_run(run, |db| decide(db, run))?
                    .with_context(|| {
                        format!("run {run} is busy; retry analysis after its worker finishes")
                    })?
            else {
                snapshot.quant_heads.remove(run);
                continue;
            };
            if decision.descriptor.eligible() {
                snapshot.eligible.insert(run.to_owned());
            }
            if let Some(evidence) = &decision.descriptor.evidence
                && evidence.report.matches_file_checked(fence)?
            {
                snapshot
                    .reports
                    .push(evidence.report.with_kind(&format!("QC_REPORT:{run}")));
            }
            snapshot
                .abundances
                .insert(run.to_owned(), current_abundance(&paths, run, fence)?);
            snapshot
                .decisions
                .insert(run.to_owned(), decision.fingerprint);
        }
        let (runs, _) = snapshot.verify_catalog(db, config)?;
        snapshot.limits = config.qc.clone();
        crate::count_limits::apply(&paths, &config.qc, &runs, &mut snapshot.eligible, fence)?;
        Ok((snapshot, runs))
    }
    pub fn digest(&self) -> Result<String> {
        let mut parameters = serde_json::json!({"policy":self.policy,"decisions":self.decisions,"abundances":self.abundances,"active_cohort":self.cohort.digest()?});
        if self.limits.are_set() {
            parameters["count_limits"] = serde_json::to_value(&self.limits)?;
        }
        rnaa_storage::fingerprint::StageRequest::new("eligibility_cohort", 2, parameters).digest()
    }
    pub fn bind<P>(
        &self,
        request: &mut rnaa_stages::analysis_request::AnalysisRequest<P>,
    ) -> Result<()> {
        request
            .request
            .dependencies
            .insert("eligibility".into(), self.digest()?);
        request
            .request
            .dependencies
            .insert("active_cohort".into(), self.cohort.digest()?);
        for report in &self.reports {
            request
                .request
                .inputs
                .push(rnaa_storage::fingerprint::InputIdentity::from(report));
            request.inputs.push(report.clone());
        }
        Ok(())
    }
    /// Only catalog reads belong in the final publication transaction. Large
    /// payload hashes are checked immediately before it while heartbeats can renew.
    pub fn verify_catalog(
        &self,
        db: &Database,
        config: &ProjectConfig,
    ) -> Result<VerifiedCountSources> {
        let runs = self.cohort.verify_catalog(db)?;
        let persisted: ProjectConfig = db.catalog_config()?;
        if self.policy != QcPolicy::from_config(config)
            || self.policy != QcPolicy::from_config(&persisted)
        {
            return Err(Condition::InputChanged.with_message("QC policy changed during analysis"));
        }
        let decisions = db.eligibility_fingerprints_for(quantified_accessions(&runs))?;
        let heads = db.generation_heads_for_subjects(
            OutputGroup::Quant,
            decisions.keys().map(String::as_str),
        )?;
        if decisions != self.decisions
            || heads.len() != self.quant_heads.len()
            || heads
                .iter()
                .any(|head| self.quant_heads.get(&head.subject) != Some(&head.generation_id))
        {
            return Err(Condition::InputChanged.with_message(
                "quantified cohort, count generation or QC eligibility changed during analysis",
            ));
        }
        Ok((runs, heads))
    }
    pub fn verify_current(
        &self,
        db: &Database,
        config: &ProjectConfig,
        fence: &Fence<'_>,
    ) -> Result<()> {
        let (runs, heads) = self.verify_catalog(db, config)?;
        let project = db.project()?;
        let paths = ProjectPaths::new(project.root_dir);
        let disk = db.load_inspection_config(&paths.config_path, fence)?;
        self.cohort.verify_config(config)?;
        self.cohort.verify_config(&disk)?;
        if QcPolicy::from_config(&disk) != self.policy {
            return Err(Condition::InputChanged
                .with_message("QC policy changed during analysis; retry with the current policy"));
        }
        let paths = paths.with_generation_selection(&heads)?;
        for run in quantified_accessions(&runs) {
            fence.poll()?;
            let stored = verified_eligibility(db, config, run, fence)?;
            if self.decisions.get(run) != Some(&stored.fingerprint)
                || self.abundances.get(run) != Some(&current_abundance(&paths, run, fence)?)
            {
                return Err(Condition::InputChanged.with_message("quantified cohort or QC eligibility changed during analysis; retry with the current cohort"));
            }
        }
        Ok(())
    }
}

fn verified_eligibility(
    db: &Database,
    config: &ProjectConfig,
    run: &str,
    fence: &Fence<'_>,
) -> Result<eligibility::StoredEligibility> {
    let stored = db.eligibility(run)?.with_context(|| {
        format!("QC eligibility is missing for {run}; rerun analysis or reevaluate QC")
    })?;
    let current = eligibility::assess(db, config, run, fence)?.descriptor;
    if stored.descriptor != current || stored.fingerprint != current.fingerprint()? {
        return Err(Condition::InputChanged.with_message(format_args!(
            "QC eligibility is stale for {run}; rerun analysis or reevaluate QC"
        )));
    }
    Ok(stored)
}

fn current_abundance(
    paths: &ProjectPaths,
    run: &str,
    fence: &rnaa_storage::Fence<'_>,
) -> Result<Option<rnaa_storage::fingerprint::InputIdentity>> {
    let (path, _) = rnaa_stages::abundance::run_paths(&paths.quant_run_dir(run));
    if !path.exists() {
        return Ok(None);
    }
    Ok(Some(rnaa_storage::fingerprint::InputIdentity::from(
        &rnaa_storage::ManifestArtifact::snapshot_checked(
            &format!("ABUNDANCE:{run}"),
            &path,
            fence,
        )?,
    )))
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
