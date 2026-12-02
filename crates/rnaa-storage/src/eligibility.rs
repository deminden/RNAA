//! QC eligibility is a versioned decision about verified evidence. It never
//! rewrites ingest/quantification progress or published scientific outputs.
use crate::db::Connection;
use crate::{
    ArtifactKind, ArtifactRecord, Database, Fence, ManifestArtifact, PreprocessQcRecord,
    ProjectConfig,
    error::{Condition, condition},
    fingerprint::{InputIdentity, StageRequest},
    generations::{GenerationHead, OutputGroup},
    util::now_rfc3339,
};
use anyhow::{Context, Result, bail};
use rusqlite::params;
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, BTreeSet},
    io::Read,
    path::Path,
};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct QcPolicy {
    pub enabled: bool,
    pub strict: Option<bool>,
    pub gate: Option<crate::PreprocessQcGate>,
}
impl QcPolicy {
    pub fn from_config(config: &ProjectConfig) -> Self {
        Self {
            enabled: config.quant.preprocess,
            strict: config
                .quant
                .preprocess
                .then_some(config.quant.preprocess_strict),
            gate: config
                .quant
                .preprocess
                .then(|| config.quant.qc_gate.clone()),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "SCREAMING_SNAKE_CASE")]
pub enum EligibilityState {
    Eligible,
    Rejected,
    PreprocessRequired,
    InvalidEvidence,
}
impl EligibilityState {
    pub fn eligible(self) -> bool {
        self == Self::Eligible
    }

    pub fn needs_preprocessing(self) -> bool {
        matches!(self, Self::PreprocessRequired | Self::InvalidEvidence)
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Evidence {
    pub report: ManifestArtifact,
    pub producer_generation: String,
}

impl Evidence {
    fn new(report: &ArtifactRecord, producer: &GenerationHead) -> Self {
        Self {
            report: report.into(),
            producer_generation: producer.generation_id.clone(),
        }
    }
}
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Eligibility {
    pub policy: QcPolicy,
    pub state: EligibilityState,
    pub reason: Option<String>,
    pub evidence: Option<Evidence>,
}
impl Eligibility {
    pub fn fingerprint(&self) -> Result<String> {
        let inputs = self
            .evidence
            .iter()
            .filter(|item| item.report.checksum_type == "sha256")
            .map(|item| InputIdentity {
                role: "QC_REPORT".into(),
                name: "preprocess_report".into(),
                sha256: item.report.checksum.clone(),
                bytes: item.report.bytes,
            })
            .collect();
        StageRequest::new(
            "eligibility",
            1,
            serde_json::json!({"policy":self.policy, "state":self.state, "reason":self.reason}),
        )
        .with_inputs(inputs)
        .digest()
    }
    pub fn eligible(&self) -> bool {
        self.state.eligible()
    }

    pub fn needs_preprocessing(&self) -> bool {
        self.state.needs_preprocessing()
    }
}
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StoredEligibility {
    pub decision_id: String,
    pub project_id: String,
    pub run_accession: String,
    pub fingerprint: String,
    pub descriptor: Eligibility,
    pub created_at: String,
}
pub struct EligibilityChange {
    pub previous: Option<StoredEligibility>,
    pub current: StoredEligibility,
    pub changed: bool,
}
pub struct Assessment {
    pub descriptor: Eligibility,
    pub qc: Option<PreprocessQcRecord>,
}

impl Assessment {
    pub fn without_report(policy: QcPolicy) -> Self {
        if policy.enabled {
            return Self::blocked(
                policy,
                None,
                EligibilityState::PreprocessRequired,
                "no verified preprocessing report is available",
            );
        }
        Self {
            descriptor: Eligibility {
                policy,
                state: EligibilityState::Eligible,
                reason: None,
                evidence: None,
            },
            qc: None,
        }
    }

    pub fn from_registered_report(
        db: &Database,
        config: &ProjectConfig,
        producer: &GenerationHead,
        report: &ArtifactRecord,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let evidence = Evidence::new(report, producer);
        let qc = parse_report_admitted(
            db,
            &producer.subject,
            &evidence.report,
            &config.quant.qc_gate,
            fence,
        )?;
        Ok(Self::from_qc(config, evidence, qc))
    }

    fn from_qc(config: &ProjectConfig, evidence: Evidence, mut qc: PreprocessQcRecord) -> Self {
        let state = if qc.mode == "bypass" {
            qc.gate_passed = !config.quant.preprocess_strict;
            qc.gate_reason = config
                .quant
                .preprocess_strict
                .then(|| "preprocessing bypass is disabled by current policy".into());
            if qc.gate_passed {
                EligibilityState::Eligible
            } else {
                EligibilityState::PreprocessRequired
            }
        } else if qc.gate_passed {
            EligibilityState::Eligible
        } else {
            EligibilityState::Rejected
        };
        Self {
            descriptor: Eligibility {
                policy: QcPolicy::from_config(config),
                state,
                reason: qc.gate_reason.clone(),
                evidence: Some(evidence),
            },
            qc: Some(qc),
        }
    }

    fn blocked(
        policy: QcPolicy,
        evidence: Option<Evidence>,
        state: EligibilityState,
        reason: impl Into<String>,
    ) -> Self {
        Self {
            descriptor: Eligibility {
                policy,
                evidence,
                state,
                reason: Some(reason.into()),
            },
            qc: None,
        }
    }
}

/// Verify the persisted report and producer, including intentional FASTQ pruning.
/// Missing evidence is not inferred from an earlier progress state or a QC row.
pub fn assess(
    db: &Database,
    config: &ProjectConfig,
    run: &str,
    fence: &Fence<'_>,
) -> Result<Assessment> {
    let checks = db.ownership_fence(Some(fence));
    checks.poll()?;
    config.quant.validate()?;
    let policy = QcPolicy::from_config(config);
    if !policy.enabled {
        return Ok(Assessment::without_report(policy));
    }
    let Some(producer) = db.selected_generation(OutputGroup::Preprocess, run)? else {
        return Ok(Assessment::without_report(policy));
    };
    let [single, first, second] = ArtifactKind::RAW_FASTQS;
    let artifacts = db.run_artifacts_by_kind(
        [run],
        &[ArtifactKind::PreprocessReport, single, first, second],
    )?;
    let report_path = producer.head().preprocess_dir().join("fasterp.json");
    let Some(report) = artifacts.iter().find(|item| {
        item.kind == ArtifactKind::PreprocessReport && Path::new(&item.path) == report_path
    }) else {
        return Ok(Assessment::without_report(policy));
    };
    let evidence = Evidence::new(report, producer.head());
    if !db.verify_present_generation_output(producer.head(), &evidence.report, &checks)? {
        return Ok(Assessment::blocked(
            policy,
            Some(evidence),
            EligibilityState::InvalidEvidence,
            "preprocessing generation failed integrity verification",
        ));
    }
    let sources_current =
        preprocessing_sources_current(db, run, producer.inputs(), &artifacts, &checks)?;
    let report_bytes = match read_verified_report(db, &evidence.report, &checks) {
        Ok(bytes) => bytes,
        Err(error) if condition(&error) == Some(Condition::InputChanged) => {
            return Ok(Assessment::blocked(
                policy,
                Some(evidence),
                EligibilityState::InvalidEvidence,
                "preprocessing report is missing or changed since publication",
            ));
        }
        Err(error) => return Err(error),
    };
    if !sources_current {
        return Ok(Assessment::blocked(
            policy,
            Some(evidence),
            EligibilityState::PreprocessRequired,
            "preprocessing source set changed or disappeared without retention evidence",
        ));
    }
    let qc = match parse_report_bytes(
        db.project_id(),
        run,
        Path::new(&report.path),
        &config.quant.qc_gate,
        &report_bytes,
    ) {
        Ok(qc) => qc,
        Err(_) => {
            return Ok(Assessment::blocked(
                policy,
                Some(evidence),
                EligibilityState::InvalidEvidence,
                "preprocessing report is malformed",
            ));
        }
    };
    Ok(Assessment::from_qc(config, evidence, qc))
}

fn preprocessing_sources_current(
    db: &Database,
    run: &str,
    sources: &[ManifestArtifact],
    artifacts: &[ArtifactRecord],
    fence: &Fence<'_>,
) -> Result<bool> {
    let active = artifacts
        .iter()
        .filter(|item| item.kind.is_raw_fastq())
        .map(|item| (item.path.as_str(), item.kind.as_str()))
        .collect::<BTreeSet<_>>();
    let recorded = sources
        .iter()
        .map(|source| (source.path.as_str(), source.kind.as_str()))
        .collect::<BTreeSet<_>>();
    if sources.is_empty() || !active.is_subset(&recorded) {
        return Ok(false);
    }
    // This lookup supplies only a reusable digest. Local reads and unqualified
    // file identities still prove their recorded bytes through the normal check.
    let mut producers: Vec<_> = db
        .raw_run_generation_heads(run)
        .unwrap_or_default()
        .into_iter()
        .map(|head| (head, Vec::new()))
        .collect();
    let mut retained = None;
    for source in sources {
        fence.poll()?;
        let registered = active.contains(&(source.path.as_str(), source.kind.as_str()));
        let present = Path::new(&source.path).exists();
        if (!present || !registered) && !db.retained_input_matches(run, source, &mut retained)? {
            return Ok(false);
        }
        if present {
            if let Some((_, uncached)) = producers
                .iter_mut()
                .find(|(head, _)| db.restore_sealed_digest(head, source))
            {
                uncached.push(source);
            }
            if !source.matches_file_checked(fence)? {
                return Ok(false);
            }
        }
    }
    for (head, uncached) in producers {
        db.cache_sealed_digests(&head, uncached);
    }
    Ok(true)
}

macro_rules! selected_eligibility {
    ($filter:literal) => {
        concat!(
            "SELECT h.run_accession,d.decision_id,d.fingerprint,d.descriptor_json,d.created_at,d.project_id,d.run_accession
             FROM eligibility_heads h LEFT JOIN eligibility_decisions d ON d.decision_id=h.decision_id
             WHERE h.project_id=?1 AND ",
            $filter
        )
    };
}

fn read_head(db: &Database, row: &rusqlite::Row<'_>) -> Result<StoredEligibility> {
    let run_accession: String = row.get(0)?;
    let owner: Option<String> = row.get(5)?;
    let subject: Option<String> = row.get(6)?;
    if owner.as_deref() != Some(db.project_id())
        || subject.as_deref() != Some(run_accession.as_str())
    {
        bail!("eligibility head points to a missing or unrelated decision");
    }
    let decision_id: String = row.get(1)?;
    let fingerprint: String = row.get(2)?;
    let json = db
        .inspection_optional_str(row, 3)?
        .context("missing eligibility descriptor")?;
    let created_at: String = row.get(4)?;
    let descriptor: Eligibility = serde_json::from_str(json)?;
    if descriptor.fingerprint()? != fingerprint {
        bail!("stored eligibility fingerprint is corrupt");
    }
    Ok(StoredEligibility {
        decision_id,
        fingerprint,
        descriptor,
        created_at,
        project_id: db.project_id().into(),
        run_accession,
    })
}

fn read_current(
    connection: &Connection,
    db: &Database,
    run: &str,
) -> Result<Option<StoredEligibility>> {
    let mut statement = connection.prepare_cached(selected_eligibility!("h.run_accession=?2"))?;
    let mut rows = statement.query(params![db.project_id(), run])?;
    rows.next()?.map(|row| read_head(db, row)).transpose()
}

impl Database {
    pub fn eligibility(&self, run: &str) -> Result<Option<StoredEligibility>> {
        self.read(|connection| read_current(connection, self, run))
    }

    /// Read the current decisions in one catalog snapshot and authenticate each head.
    pub fn current_eligibilities(&self) -> Result<Vec<StoredEligibility>> {
        self.read_eligibilities(None, std::convert::identity)
    }

    pub fn eligibilities_for<'a>(
        &self,
        runs: impl Iterator<Item = &'a str>,
    ) -> Result<BTreeMap<String, StoredEligibility>> {
        self.selected_eligibilities(runs, |decision| (decision.run_accession.clone(), decision))
    }

    /// Retain fingerprints only, while authenticating every referenced decision.
    pub fn eligibility_fingerprints_for<'a>(
        &self,
        runs: impl Iterator<Item = &'a str>,
    ) -> Result<BTreeMap<String, String>> {
        self.selected_eligibilities(runs, |decision| {
            (decision.run_accession, decision.fingerprint)
        })
    }

    fn selected_eligibilities<'a, T>(
        &self,
        runs: impl Iterator<Item = &'a str>,
        map: impl FnMut(StoredEligibility) -> (String, T),
    ) -> Result<BTreeMap<String, T>> {
        let runs = runs.collect::<Vec<_>>();
        if runs.is_empty() {
            return Ok(BTreeMap::new());
        }
        self.read_eligibilities(Some(&serde_json::to_string(&runs)?), map)
    }

    fn read_eligibilities<T, C: FromIterator<T>>(
        &self,
        runs: Option<&str>,
        mut map: impl FnMut(StoredEligibility) -> T,
    ) -> Result<C> {
        self.read(|connection| {
            let mut statement = connection.prepare_cached(selected_eligibility!(
                "(?2 IS NULL OR h.run_accession IN (SELECT value FROM json_each(?2)))"
            ))?;
            statement
                .query_and_then(params![self.project_id(), runs], |row| {
                    read_head(self, row).map(&mut map)
                })?
                .collect()
        })
    }

    pub fn record_eligibility(
        &self,
        run: &str,
        assessment: &Assessment,
    ) -> Result<EligibilityChange> {
        self.write(|connection| {
            if let Some(evidence) = &assessment.descriptor.evidence
                && Self::generation_retired_in(connection, &evidence.producer_generation)? {
                bail!("restore retired QC evidence before selecting it");
            }
            let previous=read_current(connection,self,run)?;
            if let Some(current)=&previous && current.descriptor == assessment.descriptor {
                return Ok(EligibilityChange {current:current.clone(),previous,changed:false});
            }
            let current=StoredEligibility {decision_id:uuid::Uuid::new_v4().to_string(),project_id:self.project_id().into(),run_accession:run.into(),
                fingerprint:assessment.descriptor.fingerprint()?,descriptor:assessment.descriptor.clone(),created_at:now_rfc3339()};
            connection.execute("INSERT INTO eligibility_decisions(decision_id,project_id,run_accession,fingerprint,descriptor_json,created_at)
                VALUES(?1,?2,?3,?4,?5,?6)",params![current.decision_id,self.project_id(),run,current.fingerprint,serde_json::to_string(&current.descriptor)?,current.created_at])?;
            connection.execute("INSERT INTO eligibility_heads(project_id,run_accession,decision_id) VALUES(?1,?2,?3)
                ON CONFLICT(project_id,run_accession) DO UPDATE SET decision_id=excluded.decision_id",params![self.project_id(),run,current.decision_id])?;
            // Eligibility changes never demote or restore scientific progress.
            self.invalidate_analysis_tx(connection, crate::AnalysisInvalidation::Existing, "QC eligibility changed")?;
            connection.execute("INSERT INTO events(project_id,ts,stage,run_accession,message,context_json) VALUES(?1,?2,'qc',?3,'QC eligibility updated',?4)",
                params![self.project_id(),now_rfc3339(),run,serde_json::json!({"decision_id":current.decision_id,"fingerprint":current.fingerprint,
                    "eligible":current.descriptor.eligible(),"decision":current.descriptor.state,"reason":current.descriptor.reason,
                    "previous_decision_id":previous.as_ref().map(|old|&old.decision_id)}).to_string()])?;
            if let Some(qc) = &assessment.qc {
                Self::record_preprocess_qc_tx(connection, qc)?;
            }
            Ok(EligibilityChange { previous,current,changed:true })
        })
    }
}

fn read_verified_report(
    db: &Database,
    report: &ManifestArtifact,
    fence: &Fence<'_>,
) -> Result<Vec<u8>> {
    fence.poll()?;
    if report.checksum_type != "sha256" || report.checksum.len() != 64 {
        return Err(
            Condition::InputChanged.with_message("preprocessing QC report has no valid digest")
        );
    }
    if db
        .inspection_limits
        .is_some_and(|limits| report.bytes > limits.max_json_bytes)
    {
        return Err(Condition::ResourceRefused
            .with_message("preprocessing QC report exceeds its admitted inspection byte limit"));
    }
    let mut reader = report.reader_checked(fence)?;
    let mut bytes = Vec::new();
    reader.read_to_end(&mut bytes)?;
    reader.finish()?;
    Ok(bytes)
}

/// Decode the exact report registered by the preprocessing producer.
fn parse_report_admitted(
    db: &Database,
    run: &str,
    report: &ManifestArtifact,
    gate: &crate::PreprocessQcGate,
    fence: &Fence<'_>,
) -> Result<crate::PreprocessQcRecord> {
    let bytes = read_verified_report(db, report, fence)?;
    parse_report_bytes(db.project_id(), run, Path::new(&report.path), gate, &bytes)
}

fn parse_report_bytes(
    project_id: &str,
    run_accession: &str,
    report_path: &Path,
    gate: &crate::PreprocessQcGate,
    report_text: &[u8],
) -> Result<crate::PreprocessQcRecord> {
    let report: serde_json::Value = serde_json::from_slice(report_text).with_context(|| {
        format!(
            "failed to parse preprocess QC report {}",
            report_path.display()
        )
    })?;

    let filtering = &report["filtering_result"];
    let adapters = &report["adapter_cutting"];
    let passed_reads = filtering["passed_filter_reads"]
        .as_u64()
        .or_else(|| report["passed_reads"].as_u64())
        .unwrap_or(0);
    let low_quality_reads = filtering["low_quality_reads"].as_u64().unwrap_or(0);
    let low_complexity_reads = filtering["low_complexity_reads"].as_u64().unwrap_or(0);
    let too_many_n_reads = filtering["too_many_N_reads"].as_u64().unwrap_or(0);
    let too_short_reads = filtering["too_short_reads"].as_u64().unwrap_or(0);
    let failed_reads = match report["failed_reads"].as_u64() {
        Some(failed_reads) => failed_reads,
        None => [
            low_quality_reads,
            low_complexity_reads,
            too_many_n_reads,
            too_short_reads,
        ]
        .into_iter()
        .try_fold(0u64, u64::checked_add)
        .context("preprocessing report failure counts overflow")?,
    };
    let total_reads_before = report["summary"]["before_filtering"]["total_reads"]
        .as_u64()
        .unwrap_or(passed_reads.saturating_add(failed_reads));
    let total_reads_before = total_reads_before.max(passed_reads.saturating_add(failed_reads));
    let pass_rate = ratio(passed_reads, total_reads_before);
    let failed_rate = ratio(failed_reads, total_reads_before);
    let duplicated_reads = report["duplicated_reads"].as_u64().unwrap_or(0);
    let duplication_rate = report["duplication"]["rate"].as_f64();
    let adapter_count = |field: &str| adapters[field].as_u64().unwrap_or(0);
    let mode = report["mode"].as_str().unwrap_or("unknown").to_owned();
    let threads = report["threads"].as_u64().unwrap_or(1);

    let mut qc = PreprocessQcRecord {
        project_id: project_id.to_string(),
        run_accession: run_accession.to_string(),
        report_path: report_path.display().to_string(),
        mode,
        threads,
        total_reads_before,
        passed_reads,
        failed_reads,
        pass_rate,
        failed_rate,
        low_quality_reads,
        low_complexity_reads,
        too_many_n_reads,
        too_short_reads,
        duplicated_reads,
        duplication_rate,
        adapter_trimmed_reads: adapter_count("adapter_trimmed_reads"),
        adapter_trimmed_bases: adapter_count("adapter_trimmed_bases"),
        gate_passed: true,
        gate_reason: None,
        updated_at: now_rfc3339(),
    };
    qc.gate_reason = gate_failure_reason(&qc, gate);
    qc.gate_passed = qc.gate_reason.is_none();
    Ok(qc)
}

fn gate_failure_reason(qc: &PreprocessQcRecord, gate: &crate::PreprocessQcGate) -> Option<String> {
    let mut failures = Vec::new();
    if qc.passed_reads == 0 {
        failures.push("no reads passed preprocessing".into());
    }
    if let Some(minimum) = gate.min_pass_rate
        && qc.pass_rate < minimum
    {
        failures.push(format!("pass_rate {:.4} < {minimum:.4}", qc.pass_rate));
    }
    let total = qc.total_reads_before;
    for (reason, rate, maximum) in [
        (
            "low_quality_rate",
            ratio(qc.low_quality_reads, total),
            gate.max_low_quality_rate,
        ),
        (
            "low_complexity_rate",
            ratio(qc.low_complexity_reads, total),
            gate.max_low_complexity_rate,
        ),
        (
            "too_many_n_rate",
            ratio(qc.too_many_n_reads, total),
            gate.max_too_many_n_rate,
        ),
        (
            "too_short_rate",
            ratio(qc.too_short_reads, total),
            gate.max_too_short_rate,
        ),
        (
            "duplication_rate",
            qc.duplication_rate.unwrap_or(0.0),
            gate.max_duplication_rate,
        ),
    ] {
        if let Some(maximum) = maximum
            && rate > maximum
        {
            failures.push(format!("{reason} {rate:.4} > {maximum:.4}"));
        }
    }
    (!failures.is_empty()).then(|| failures.join("; "))
}

fn ratio(numerator: u64, denominator: u64) -> f64 {
    if denominator == 0 {
        0.0
    } else {
        numerator as f64 / denominator as f64
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::RunState;
    use crate::{
        PreprocessQcGate,
        generations::Generation,
        jobs::{JobLease, JobStage},
        test_support::{retry_while_busy, run_record, write_artifact},
    };
    use std::fs;

    const REPORT: &str = r#"{"mode":"single","passed_reads":8,"failed_reads":2}"#;
    const NORMALIZED_REPORT: &[u8] = br#"{
              "mode":"single",
              "threads":16,
              "summary":{"before_filtering":{"total_reads":100},"after_filtering":{"total_reads":92}},
              "filtering_result":{
                "passed_filter_reads":92,
                "low_quality_reads":3,
                "low_complexity_reads":2,
                "too_many_N_reads":1,
                "too_short_reads":2,
                "too_long_reads":0
              },
              "duplicated_reads":7,
              "duplication":{"rate":0.07},
              "adapter_cutting":{"adapter_trimmed_reads":40,"adapter_trimmed_bases":120}
            }"#;

    #[test]
    fn parses_normalized_preprocess_qc_and_computes_rates() -> Result<()> {
        let qc = parse_report_bytes(
            "P1",
            "RUN1",
            Path::new("fasterp.json"),
            &PreprocessQcGate::default(),
            NORMALIZED_REPORT,
        )?;
        assert_eq!(qc.threads, 16);
        assert_eq!(qc.total_reads_before, 100);
        assert_eq!(qc.passed_reads, 92);
        assert_eq!(qc.failed_reads, 8);
        assert_eq!(qc.low_quality_reads, 3);
        assert_eq!(qc.too_many_n_reads, 1);
        assert_eq!(qc.adapter_trimmed_reads, 40);
        assert_eq!(qc.adapter_trimmed_bases, 120);
        assert!(qc.gate_passed);
        assert_eq!(qc.pass_rate, 0.92);
        assert_eq!(qc.failed_rate, 0.08);
        Ok(())
    }

    #[test]
    fn qc_gate_rejects_run_when_thresholds_fail() -> Result<()> {
        let qc = parse_report_bytes(
            "P1",
            "RUN1",
            Path::new("fasterp.json"),
            &PreprocessQcGate {
                min_pass_rate: Some(0.95),
                max_low_quality_rate: Some(0.02),
                ..PreprocessQcGate::default()
            },
            NORMALIZED_REPORT,
        )?;
        assert!(!qc.gate_passed);
        let reason = qc.gate_reason.expect("expected gate reason");
        assert!(reason.contains("pass_rate"));
        assert!(reason.contains("low_quality_rate"));
        Ok(())
    }

    #[test]
    fn default_qc_gate_uses_conservative_fail_fast_thresholds() {
        let gate = PreprocessQcGate::default();
        assert_eq!(gate.min_pass_rate, Some(0.60));
        assert_eq!(gate.max_low_quality_rate, Some(0.30));
        assert_eq!(gate.max_too_many_n_rate, Some(0.10));
        assert_eq!(gate.max_too_short_rate, Some(0.40));
        assert_eq!(gate.max_low_complexity_rate, None);
        assert_eq!(gate.max_duplication_rate, None);
    }

    #[test]
    fn admitted_qc_parser_checks_bounds_and_the_registered_bytes() -> Result<()> {
        let (root, db, config, report) = setup(REPORT)?;
        let fence = &Fence::never();
        let witness = ManifestArtifact::snapshot_checked("PREPROCESS_REPORT", &report, fence)?;
        let bytes = witness.bytes;
        let mut limits = crate::generations::GenerationInspectionLimits {
            max_json_bytes: bytes - 1,
            max_catalog_rows: 4096,
            max_tree_entries: 4096,
            max_tree_depth: 64,
            config_file_bytes: None,
        };
        let refused = parse_report_admitted(
            &db.with_inspection_limits(limits)?,
            "RUN1",
            &witness,
            &config.quant.qc_gate,
            fence,
        )
        .unwrap_err();
        assert_eq!(condition(&refused), Some(Condition::ResourceRefused));
        limits.max_json_bytes = bytes;
        let admitted = parse_report_admitted(
            &db.with_inspection_limits(limits)?,
            "RUN1",
            &witness,
            &config.quant.qc_gate,
            fence,
        )?;
        assert_eq!((admitted.passed_reads, admitted.failed_reads), (8, 2));
        assert_eq!(
            (
                admitted.gate_passed,
                admitted.pass_rate,
                admitted.mode.as_str()
            ),
            (true, 0.8, "single")
        );
        let counts = root.path().join("run_info.json");
        db.record_artifact(&write_artifact(
            &db,
            ArtifactKind::QuantRunInfo,
            &counts,
            Some("RUN1"),
            b"{}",
        )?)?;
        limits.max_json_bytes = 4096;
        limits.max_catalog_rows = 2;
        let bounded = db.with_inspection_limits(limits)?;
        assert!(bounded.list_artifacts_for_run(Some("RUN1")).is_err());
        assert!(
            assess(&bounded, &config, "RUN1", fence)?
                .descriptor
                .eligible()
        );

        crate::generations::make_payload_writable(&report)?;
        fs::write(
            &report,
            r#"{"mode":"single","passed_reads":9,"failed_reads":1}"#,
        )?;
        assert_eq!(fs::metadata(&report)?.len(), bytes);
        let changed =
            parse_report_admitted(&db, "RUN1", &witness, &config.quant.qc_gate, fence).unwrap_err();
        assert_eq!(condition(&changed), Some(Condition::InputChanged));
        assert_eq!(
            assess(&db, &config, "RUN1", fence)?.descriptor.state,
            EligibilityState::InvalidEvidence
        );
        Ok(())
    }

    #[test]
    fn overflowing_failure_counts_invalidate_registered_qc_evidence() -> Result<()> {
        let (_root, db, config, _) = setup(
            r#"{"passed_reads":8,"filtering_result":{"low_quality_reads":18446744073709551615,"too_short_reads":1}}"#,
        )?;

        let assessment = assess(&db, &config, "RUN1", &Fence::never())?;
        assert_eq!(
            assessment.descriptor.state,
            EligibilityState::InvalidEvidence
        );
        assert!(assessment.descriptor.evidence.is_some());
        Ok(())
    }

    fn setup(
        json: &str,
    ) -> Result<(
        tempfile::TempDir,
        Database,
        ProjectConfig,
        std::path::PathBuf,
    )> {
        let root = tempfile::tempdir()?;
        let mut config = ProjectConfig::default();
        config.quant.preprocess = true;
        let db = Database::create(root.path(), &config)?;
        db.upsert_run(&run_record(&db, "RUN1", RunState::QuantDone))?;
        let raw = write_artifact(
            &db,
            ArtifactKind::FastqSingle,
            &root.path().join("raw.fastq"),
            Some("RUN1"),
            b"@R1\nACGT\n+\nIIII\n",
        )?;
        db.record_artifact(&raw)?;
        let lease = retry_while_busy(
            || {
                JobLease::try_acquire(
                    &db,
                    JobStage::Preprocess,
                    Some("RUN1"),
                    &[RunState::QuantDone],
                )
            },
            Option::is_none,
        )?
        .context("could not acquire preprocessing fixture lease")?;
        let owned = lease.database();
        let digest = "c".repeat(64);
        owned.set_job_request(&digest)?;
        let mut generation = Generation::begin(&owned, OutputGroup::Preprocess)?;
        let report = generation.head().preprocess_dir().join("fasterp.json");
        let record = write_artifact(
            &db,
            ArtifactKind::PreprocessReport,
            &report,
            Some("RUN1"),
            json,
        )?;
        generation.seal_with_inputs(std::slice::from_ref(&report), &digest, &[(&raw).into()])?;
        generation.commit(&[record], |db| {
            db.set_run_state("RUN1", RunState::QuantDone, None)
        })?;
        Ok((root, db, config, report))
    }
    #[test]
    fn decisions_are_independent_idempotent_and_rolled_back_with_their_head_and_event() -> Result<()>
    {
        let (_root, db, mut config, _) = setup(REPORT)?;
        let gate_passed = || -> Result<bool> {
            Ok(db.report_runs(&crate::Fence::never())?[0]
                .qc
                .as_ref()
                .unwrap()
                .gate_passed)
        };
        let decision_count = || {
            db.read_cached_rows::<_, Vec<_>>(
                "SELECT run_accession, decision_id, fingerprint, descriptor_json, created_at, project_id, run_accession
                 FROM eligibility_decisions WHERE project_id = ?1 AND run_accession = 'RUN1'",
                [db.project_id()],
                |row| read_head(&db, row),
            )
            .map(|history| history.len())
        };
        let first =
            db.record_eligibility("RUN1", &assess(&db, &config, "RUN1", &Fence::never())?)?;
        assert!(first.current.descriptor.eligible());
        assert!(gate_passed()?);
        assert!(
            !db.record_eligibility("RUN1", &assess(&db, &config, "RUN1", &Fence::never())?)?
                .changed
        );
        config.quant.qc_gate.min_pass_rate = Some(0.95);
        let rejected = assess(&db, &config, "RUN1", &Fence::never())?;
        let events = db.list_events(100)?.len();
        let failed: Result<()> = db.atomic(|db| {
            db.record_eligibility("RUN1", &rejected)?;
            bail!("injected rollback")
        });
        assert!(failed.is_err());
        assert_eq!(decision_count()?, 1);
        assert_eq!(db.list_events(100)?.len(), events);
        assert!(gate_passed()?);
        assert_eq!(
            db.eligibility("RUN1")?.unwrap().decision_id,
            first.current.decision_id
        );
        assert!(db.record_eligibility("RUN1", &rejected)?.changed);
        assert!(!gate_passed()?);
        let decisions = db.current_eligibilities()?;
        assert_eq!(decisions.len(), 1);
        assert_eq!(
            decisions[0].decision_id,
            db.eligibility("RUN1")?.unwrap().decision_id
        );
        assert_eq!(decisions[0].descriptor, rejected.descriptor);
        let selected = db.eligibilities_for(["RUN1", "absent"].into_iter())?;
        assert_eq!(selected.len(), 1);
        assert_eq!(selected["RUN1"].decision_id, decisions[0].decision_id);
        assert_eq!(
            db.eligibility_fingerprints_for(["RUN1", "absent"].into_iter())?,
            BTreeMap::from([("RUN1".into(), decisions[0].fingerprint.clone())])
        );
        assert_eq!(db.run_state("RUN1")?.unwrap(), RunState::QuantDone);
        assert_eq!(decision_count()?, 2);
        let mut relocated = rejected.descriptor.clone();
        relocated.evidence.as_mut().unwrap().report.path = "/elsewhere/qc.json".into();
        relocated.evidence.as_mut().unwrap().producer_generation = "other-publication".into();
        assert_eq!(relocated.fingerprint()?, rejected.descriptor.fingerprint()?);
        Ok(())
    }
    #[test]
    fn a_head_cannot_silently_refer_to_another_runs_decision() -> Result<()> {
        let (_root, db, config, _) = setup(REPORT)?;
        let first =
            db.record_eligibility("RUN1", &assess(&db, &config, "RUN1", &Fence::never())?)?;
        db.write(|connection| {
            connection.execute(
                "UPDATE eligibility_decisions SET run_accession='RUN2' WHERE decision_id=?1",
                [&first.current.decision_id],
            )?;
            Ok(())
        })?;
        assert!(db.eligibility("RUN1").is_err());
        assert!(db.current_eligibilities().is_err());
        assert!(db.eligibilities_for(std::iter::once("RUN1")).is_err());
        assert!(
            db.eligibility_fingerprints_for(std::iter::once("RUN1"))
                .is_err()
        );
        assert!(db.eligibilities_for(std::iter::once("RUN2"))?.is_empty());
        Ok(())
    }
    #[test]
    fn strict_bypass_requires_processing_but_zero_passing_reads_are_always_rejected() -> Result<()>
    {
        let (_root, db, mut config, _) = setup(REPORT)?;
        let assessment = assess(&db, &config, "RUN1", &Fence::never())?;
        let evidence = assessment.descriptor.evidence.unwrap();
        let mut qc = assessment.qc.unwrap();
        qc.mode = "bypass".into();
        config.quant.preprocess_strict = true;
        assert_eq!(
            Assessment::from_qc(&config, evidence.clone(), qc.clone())
                .descriptor
                .state,
            EligibilityState::PreprocessRequired
        );
        config.quant.preprocess_strict = false;
        assert!(
            Assessment::from_qc(&config, evidence.clone(), qc)
                .descriptor
                .eligible()
        );
        let report = Path::new(&evidence.report.path);
        let gate = crate::PreprocessQcGate {
            min_pass_rate: None,
            max_low_complexity_rate: None,
            max_low_quality_rate: None,
            max_too_many_n_rate: None,
            max_too_short_rate: None,
            max_duplication_rate: None,
        };
        let qc = parse_report_bytes(
            db.project_id(),
            "RUN1",
            report,
            &gate,
            br#"{"mode":"single","passed_reads":0,"failed_reads":1}"#,
        )?;
        assert!(!qc.gate_passed);
        Ok(())
    }
}
