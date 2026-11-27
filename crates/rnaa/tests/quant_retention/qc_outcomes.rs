//! Native QC rejection, explicit bypass and retained policy decisions.
use super::*;
use crate::support::catalog::assert_no_generation;
use crate::support::catalog::published_paths;
use crate::support::catalog::{attempt_count, eligibility, generation_head, run_state};
use crate::support::catalog::{preprocess_qc, read_catalog};
use crate::support::project::configure_project;
use crate::support::tables::read_json;

#[test]
fn all_rejected_reads_publish_failed_qc_without_engine_error_bypass() {
    for shared in [false, true] {
        rejected_reads_case(shared);
    }
}

fn rejected_reads_case(shared: bool) {
    let temp = TempDir::new().unwrap();
    let root = temp.path();
    let (paths, db) = setup_project(temp.path());
    if shared {
        enable_input_views(&paths, &db);
    }
    let args = [
        "quant",
        "--preprocess",
        "--preprocess-bypass",
        "--worker-budget",
        "1",
    ];
    failure(root, &args);
    assert_eq!(run_state(&db, "RUN1"), RunState::PreprocessDone);
    assert_no_generation(&db, OutputGroup::Quant, "RUN1");
    let head = generation_head(&db, OutputGroup::Preprocess, "RUN1");
    assert_verified_generation(&db, OutputGroup::Preprocess, "RUN1");
    let current = head.preprocess_dir();
    let trimmed = current.join("trimmed.fastq.gz");
    let payload = fs::read(trimmed).unwrap();
    assert!(payload.starts_with(&[0x1f, 0x8b]));
    let mut decoded = Vec::new();
    std::io::Read::read_to_end(
        &mut flate2::read::MultiGzDecoder::new(payload.as_slice()),
        &mut decoded,
    )
    .unwrap();
    assert!(decoded.is_empty());
    let qc = preprocess_qc(&db, "RUN1");
    assert_eq!((qc.passed_reads, qc.failed_reads), (0, 1));
    assert!(!qc.gate_passed);
    assert_eq!(qc.mode, "single");
    let attempt = db.list_job_attempts(1).unwrap().remove(0);
    assert_eq!(attempt.state, "FAILED");
    let report = current.join("fasterp.json");
    let before: serde_json::Value = read_json(&report);
    failure(root, &args);
    assert_eq!(generation_head(&db, OutputGroup::Preprocess, "RUN1"), head);
    assert_eq!(read_json::<serde_json::Value>(report), before);
    assert_eq!(
        attempt_count(&db, "preprocess"),
        1,
        "an unchanged QC rejection must not rerun preprocessing"
    );
    assert_eq!(
        eligibility(&db, "RUN1").descriptor.state,
        rnaa_storage::eligibility::EligibilityState::Rejected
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
    configure_project(paths, db, |config| {
        config.storage.shared_root = paths.root.join("store").display().to_string()
    });
}

fn explicit_bypass_case(shared: bool) {
    let temp = TempDir::new().unwrap();
    let root = temp.path();
    let (paths, db) = setup_project(temp.path());
    if shared {
        enable_input_views(&paths, &db);
    }
    replace_raw(&paths, &db, &good_read());
    success(
        Path::new(root),
        &["quant", "--preprocess", "--worker-budget", "1"],
    );
    let first = generation_head(&db, OutputGroup::Preprocess, "RUN1");
    let old = first.preprocess_dir().join("trimmed.fastq.gz");
    let old_bytes = fs::read(&old).unwrap();
    replace_raw(&paths, &db, &good_read().repeat(6000));
    success(
        Path::new(root),
        &[
            "quant",
            "--preprocess",
            "--preprocess-bypass",
            "--preprocess-max-mb",
            "1",
            "--worker-budget",
            "1",
        ],
    );
    let bypass = generation_head(&db, OutputGroup::Preprocess, "RUN1");
    assert_ne!(bypass, first);
    assert_verified_generation(&db, OutputGroup::Preprocess, "RUN1");
    assert_verified_generation(&db, OutputGroup::Quant, "RUN1");
    let qc = preprocess_qc(&db, "RUN1");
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
    let current = published_paths(&paths, &db);
    let manifest: rnaa_storage::StageManifest =
        crate::support::tables::quant_manifest(&current, "RUN1");
    assert_eq!(manifest.input_artifacts.len(), 1);
    assert_eq!(manifest.input_artifacts[0].kind, "FASTQ_SINGLE");
    let info: serde_json::Value = crate::support::tables::quant_run_info(&current, "RUN1");
    assert_eq!(info["n_processed"], 6000);
    assert_eq!(fs::read(&old).unwrap(), old_bytes);
    let quant = generation_head(&db, OutputGroup::Quant, "RUN1");
    let result = command(
        Path::new(root),
        &[
            "quant",
            "--preprocess",
            "--preprocess-strict",
            "--preprocess-max-mb",
            "1",
            "--worker-budget",
            "1",
        ],
    );
    assert!(!result.status.success());
    assert_eq!(run_state(&db, "RUN1"), RunState::PreprocessFailed);
    assert_eq!(
        generation_head(&db, OutputGroup::Preprocess, "RUN1"),
        bypass
    );
    assert_eq!(generation_head(&db, OutputGroup::Quant, "RUN1"), quant);
    assert_eq!(fs::read(old).unwrap(), old_bytes);
}

#[test]
fn qc_policy_changes_preserve_counts_and_need_no_reads_under_every_retention_policy() {
    use rnaa_storage::eligibility::EligibilityState;
    for retention in ["both", "original", "trimmed", "none"] {
        let temp = TempDir::new().unwrap();
        let root = temp.path();
        let (paths, db) = setup_project(temp.path());
        let bad = format!("@bad\n{}\n+\n{}\n", "ACGT".repeat(25), "!".repeat(100));
        replace_raw(&paths, &db, &format!("{}{bad}", good_read().repeat(4)));
        let args = [
            "quant",
            "--preprocess",
            "--fastq-retention",
            retention,
            "--worker-budget",
            "1",
        ];
        success(root, &args);
        let head = generation_head(&db, OutputGroup::Quant, "RUN1");
        let manifest = quant_manifest_path(&published_paths(&paths, &db), "RUN1");
        let bytes = fs::read(&manifest).unwrap();
        let attempts = db.list_job_attempts(100).unwrap().len();
        let decision_count = || {
            read_catalog(&db)
                .query_row(
                    "SELECT COUNT(*) FROM eligibility_decisions WHERE project_id = ?1 AND run_accession = 'RUN1'",
                    [db.project_id()],
                    |row| row.get::<_, i64>(0),
                )
                .unwrap()
        };
        let history = decision_count();
        let mut config = ProjectConfig::load(&paths.config_path).unwrap();
        config.quant.qc_gate.min_pass_rate = Some(0.95);
        config.save(&paths.config_path).unwrap();
        let result = command(root, &args);
        assert!(!result.status.success(), "{retention}");
        assert_eq!(run_state(&db, "RUN1"), RunState::QuantDone);
        assert_eq!(
            eligibility(&db, "RUN1").descriptor.state,
            EligibilityState::Rejected
        );
        config.quant.qc_gate.min_pass_rate = Some(0.6);
        config.save(&paths.config_path).unwrap();
        success(root, &args);
        assert_eq!(
            eligibility(&db, "RUN1").descriptor.state,
            EligibilityState::Eligible
        );
        assert_eq!(generation_head(&db, OutputGroup::Quant, "RUN1"), head);
        assert_eq!(fs::read(&manifest).unwrap(), bytes);
        assert_eq!(
            db.list_job_attempts(100).unwrap().len(),
            attempts,
            "QC policy alone must not rerun an engine or cleanup"
        );
        assert_eq!(decision_count(), history + 2);
        assert_verified_generation(&db, OutputGroup::Preprocess, "RUN1");
    }
}
