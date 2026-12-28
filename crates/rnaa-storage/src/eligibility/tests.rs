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
fn decisions_are_independent_idempotent_and_rolled_back_with_their_head_and_event() -> Result<()> {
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
    let first = db.record_eligibility("RUN1", &assess(&db, &config, "RUN1", &Fence::never())?)?;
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
    let first = db.record_eligibility("RUN1", &assess(&db, &config, "RUN1", &Fence::never())?)?;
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
fn strict_bypass_requires_processing_but_zero_passing_reads_are_always_rejected() -> Result<()> {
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
