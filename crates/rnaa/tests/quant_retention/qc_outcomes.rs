//! Native QC rejection, explicit bypass and retained policy decisions.
use super::*;

#[test]
fn all_rejected_reads_publish_failed_qc_without_engine_error_bypass() {
    for shared in [false, true] {
        rejected_reads_case(shared);
    }
}

fn rejected_reads_case(shared: bool) {
    use rnaa_core::generations::OutputGroup;
    let temp = TempDir::new().unwrap();
    let root = temp.path().to_str().unwrap();
    run_ok(&["init", "--root", root], None);
    let (paths, db, _) = setup_project(temp.path());
    if shared {
        enable_input_views(&paths, &db);
    }
    let args = [
        "quant",
        "--root",
        root,
        "--preprocess",
        "--preprocess-bypass",
        "--worker-budget",
        "1",
    ];
    let result = run_cmd(&args, None);
    assert!(!result.status.success());
    assert_eq!(
        db.get_run("RUN1").unwrap().unwrap().state,
        RunState::PreprocessDone
    );
    assert!(
        db.generation_head(OutputGroup::Quant, "RUN1")
            .unwrap()
            .is_none()
    );
    let head = db
        .generation_head(OutputGroup::Preprocess, "RUN1")
        .unwrap()
        .unwrap();
    assert!(
        db.verify_generation(OutputGroup::Preprocess, "RUN1")
            .unwrap()
    );
    let current = paths.with_generation_heads(&db).unwrap();
    assert_eq!(
        file_size(
            &current
                .preprocess_run_dir("RUN1", "kallistors")
                .join("trimmed.fastq")
        )
        .unwrap(),
        0
    );
    let qc = db.get_preprocess_qc("RUN1").unwrap().unwrap();
    assert_eq!((qc.passed_reads, qc.failed_reads), (0, 1));
    assert!(!qc.gate_passed);
    let attempt = db.list_job_attempts(1).unwrap().remove(0);
    assert_eq!(attempt.state, "FAILED");
    assert!(attempt.last_error.unwrap().contains("no reads passed"));
    let report = current
        .preprocess_run_dir("RUN1", "kallistors")
        .join("fasterp.json");
    let bytes = fs::read(&report).unwrap();
    let result = run_cmd(&args, None);
    assert!(!result.status.success());
    assert_eq!(
        db.generation_head(OutputGroup::Preprocess, "RUN1")
            .unwrap()
            .unwrap(),
        head
    );
    assert_eq!(fs::read(report).unwrap(), bytes);
    assert_eq!(
        db.list_job_attempts(100)
            .unwrap()
            .iter()
            .filter(|attempt| attempt.stage == "preprocess")
            .count(),
        1,
        "an unchanged QC rejection must not rerun preprocessing"
    );
    assert_eq!(
        db.eligibility("RUN1").unwrap().unwrap().descriptor.state,
        rnaa_core::eligibility::EligibilityState::Rejected
    );
    assert!(
        !db.list_events(100)
            .unwrap()
            .iter()
            .any(|event| event.message.contains("preprocessing bypassed"))
    );
    if shared {
        assert!(
            !db.list_events(100)
                .unwrap()
                .iter()
                .any(|e| e.message == "input shared views prepared")
        );
        for record in db
            .list_artifacts_for_run(Some("RUN1"))
            .unwrap()
            .into_iter()
            .filter(|r| {
                matches!(
                    r.kind,
                    ArtifactKind::PreprocessReport | ArtifactKind::FastqTrimmedSingle
                )
            })
        {
            assert!(record.blob_id.is_none() && record.shared_path.is_none());
        }
    }
}

#[test]
fn explicit_engine_error_bypass_retires_stale_trimmed_reads_and_strict_failure_preserves_prior_generations()
 {
    for shared in [false, true] {
        explicit_bypass_case(shared);
    }
}

fn enable_input_views(paths: &ProjectPaths, db: &Database) {
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    config.storage.shared_root = paths.root.join("store").display().to_string();
    config.save(&paths.config_path).unwrap();
    db.set_project_config(&config).unwrap();
}

fn explicit_bypass_case(shared: bool) {
    use rnaa_core::generations::OutputGroup;
    let temp = TempDir::new().unwrap();
    let root = temp.path().to_str().unwrap();
    run_ok(&["init", "--root", root], None);
    let (paths, db, _) = setup_project(temp.path());
    if shared {
        enable_input_views(&paths, &db);
    }
    replace_raw(&paths, &db, &good_read());
    run_ok(
        &[
            "quant",
            "--root",
            root,
            "--preprocess",
            "--worker-budget",
            "1",
        ],
        None,
    );
    let first = db
        .generation_head(OutputGroup::Preprocess, "RUN1")
        .unwrap()
        .unwrap();
    let old = paths
        .with_generation_heads(&db)
        .unwrap()
        .preprocess_run_dir("RUN1", "kallistors")
        .join("trimmed.fastq");
    let old_bytes = fs::read(&old).unwrap();
    replace_raw(&paths, &db, &good_read().repeat(6000));
    run_ok(
        &[
            "quant",
            "--root",
            root,
            "--preprocess-bypass",
            "--preprocess-max-mb",
            "1",
            "--worker-budget",
            "1",
        ],
        None,
    );
    let bypass = db
        .generation_head(OutputGroup::Preprocess, "RUN1")
        .unwrap()
        .unwrap();
    assert_ne!(bypass, first);
    assert!(
        db.verify_generation(OutputGroup::Preprocess, "RUN1")
            .unwrap()
    );
    assert!(db.verify_generation(OutputGroup::Quant, "RUN1").unwrap());
    let qc = db.get_preprocess_qc("RUN1").unwrap().unwrap();
    assert_eq!(qc.mode, "bypass");
    assert!(qc.gate_passed);
    if shared {
        assert!(
            db.generation_output_artifacts(&bypass)
                .unwrap()
                .iter()
                .all(|f| matches!(f.kind.as_str(), "MANIFEST" | "PREPROCESS_REPORT"))
        );
        let report = db
            .list_artifacts_for_run(Some("RUN1"))
            .unwrap()
            .into_iter()
            .find(|r| r.kind == ArtifactKind::PreprocessReport)
            .unwrap();
        assert!(report.blob_id.is_none() && report.shared_path.is_none());
        assert!(old.metadata().unwrap().permissions().readonly());
    }
    assert!(
        !db.list_artifacts_for_run(Some("RUN1"))
            .unwrap()
            .iter()
            .any(|record| matches!(
                record.kind,
                ArtifactKind::FastqTrimmedSingle
                    | ArtifactKind::FastqTrimmedR1
                    | ArtifactKind::FastqTrimmedR2
            ))
    );
    let current = paths.with_generation_heads(&db).unwrap();
    let manifest: rnaa_core::StageManifest = serde_json::from_slice(
        &fs::read(
            current
                .quant_run_dir("RUN1", "kallistors")
                .join("rnaa_quant_manifest.json"),
        )
        .unwrap(),
    )
    .unwrap();
    assert_eq!(manifest.input_artifacts.len(), 1);
    assert_eq!(manifest.input_artifacts[0].kind, "FASTQ_SINGLE");
    let info: serde_json::Value = serde_json::from_slice(
        &fs::read(
            current
                .quant_run_dir("RUN1", "kallistors")
                .join("run_info.json"),
        )
        .unwrap(),
    )
    .unwrap();
    assert_eq!(info["n_processed"], 6000);
    assert_eq!(fs::read(&old).unwrap(), old_bytes);
    let quant = db
        .generation_head(OutputGroup::Quant, "RUN1")
        .unwrap()
        .unwrap();
    let result = run_cmd(
        &[
            "quant",
            "--root",
            root,
            "--preprocess-strict",
            "--worker-budget",
            "1",
        ],
        None,
    );
    assert!(!result.status.success());
    assert_eq!(
        db.get_run("RUN1").unwrap().unwrap().state,
        RunState::PreprocessFailed
    );
    assert_eq!(
        db.generation_head(OutputGroup::Preprocess, "RUN1")
            .unwrap()
            .unwrap(),
        bypass
    );
    assert_eq!(
        db.generation_head(OutputGroup::Quant, "RUN1")
            .unwrap()
            .unwrap(),
        quant
    );
    assert_eq!(fs::read(old).unwrap(), old_bytes);
}

#[test]
fn qc_policy_changes_preserve_counts_and_need_no_reads_under_every_retention_policy() {
    use rnaa_core::{eligibility::EligibilityState, generations::OutputGroup};
    for retention in ["both", "original", "trimmed", "none"] {
        let temp = TempDir::new().unwrap();
        let root = temp.path().to_str().unwrap();
        run_ok(&["init", "--root", root], None);
        let (paths, db, _) = setup_project(temp.path());
        let bad = format!("@bad\n{}\n+\n{}\n", "ACGT".repeat(25), "!".repeat(100));
        replace_raw(&paths, &db, &format!("{}{bad}", good_read().repeat(4)));
        let args = [
            "quant",
            "--root",
            root,
            "--preprocess",
            "--fastq-retention",
            retention,
            "--worker-budget",
            "1",
        ];
        run_ok(&args, None);
        let head = db
            .generation_head(OutputGroup::Quant, "RUN1")
            .unwrap()
            .unwrap();
        let current = paths.with_generation_heads(&db).unwrap();
        let manifest = current
            .quant_run_dir("RUN1", "kallistors")
            .join("rnaa_quant_manifest.json");
        let bytes = fs::read(&manifest).unwrap();
        let attempts = db.list_job_attempts(100).unwrap().len();
        let history = db.eligibility_history("RUN1").unwrap().len();
        let mut config = ProjectConfig::load(&paths.config_path).unwrap();
        config.quant.qc_gate.min_pass_rate = Some(0.95);
        config.save(&paths.config_path).unwrap();
        let result = run_cmd(&["quant", "--root", root], None);
        assert!(!result.status.success(), "{retention}");
        assert_eq!(
            db.get_run("RUN1").unwrap().unwrap().state,
            RunState::QuantDone
        );
        assert_eq!(
            db.eligibility("RUN1").unwrap().unwrap().descriptor.state,
            EligibilityState::Rejected
        );
        config.quant.qc_gate.min_pass_rate = Some(0.6);
        config.save(&paths.config_path).unwrap();
        run_ok(&["quant", "--root", root], None);
        assert_eq!(
            db.eligibility("RUN1").unwrap().unwrap().descriptor.state,
            EligibilityState::Eligible
        );
        assert_eq!(
            db.generation_head(OutputGroup::Quant, "RUN1")
                .unwrap()
                .unwrap(),
            head
        );
        assert_eq!(fs::read(&manifest).unwrap(), bytes);
        assert_eq!(
            db.list_job_attempts(100).unwrap().len(),
            attempts,
            "QC policy alone must not rerun an engine or cleanup"
        );
        assert_eq!(db.eligibility_history("RUN1").unwrap().len(), history + 2);
        assert!(
            db.verify_generation(OutputGroup::Preprocess, "RUN1")
                .unwrap()
        );
    }
}
