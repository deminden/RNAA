//! The quantified runs of an analysis, with their QC decisions, as they are at one time.
use super::*;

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
