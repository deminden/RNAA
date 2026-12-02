use crate::support::catalog::preprocess_qc;
use crate::support::catalog::{
    assert_run_failure_conditions, generation_head, published_paths, run_state,
};
use crate::support::commands::{command, success};
use crate::support::project::{TestProject, artifact_record, edit_project_config, run_record};
use crate::support::quant::record_raw;
use std::fs;

use std::path::{Path, PathBuf};

use rnaa_storage::Database;
use rnaa_storage::config::ProjectConfig;
use rnaa_storage::error::Condition;
use rnaa_storage::model::{ArtifactKind, LibraryLayout, RunRecord};
use rnaa_storage::paths::ProjectPaths;
use rnaa_storage::state::RunState;
use rnaa_storage::util::{Sha256, file_checksum};
use tempfile::TempDir;

fn setup_custom_reference(root: &Path) -> (ProjectPaths, Database, String) {
    let (paths, db) = TestProject::new(root).with_reference_sources(2).parts();

    let project_id = db.project().expect("failed to load project").project_id;
    (paths, db, project_id)
}

#[test]
fn shared_snapshot_survives_requantification_and_preprocess_respects_budget() {
    let temp = TempDir::new().unwrap();
    let root = temp.path();
    let (paths, db, project_id) = setup_custom_reference(root);
    edit_project_config(&paths, |config| {
        config.storage.shared_root = root.join("shared").display().to_string()
    });
    let raw = paths.raw_run_dir("RUN1").join("RUN1.fastq");
    fs::create_dir_all(raw.parent().unwrap()).unwrap();
    let sequence = "ACGTTCGATCGGATCGATCGATCGATGCTAGCTAGCATCGATCGTAGCTAGCTAGCTGACTGATCGATCGTAGCTAGCTGATCGTAGCTAGCTAGCATCGA";
    let read = format!("@r1\n{sequence}\n+\n{}\n", "I".repeat(sequence.len()));
    fs::write(&raw, &read).unwrap();
    record_raw(&db, "RUN1", &raw);
    db.upsert_run(&RunRecord {
        sample_accession: Some("SAMP1".into()),
        ..run_record(&project_id, "SRPTEST", "RUN1", RunState::Verified)
    })
    .unwrap();
    success(root, &["quant", "--worker-budget", "1"]);
    let info: serde_json::Value =
        crate::support::tables::quant_run_info(&published_paths(&paths, &db), "RUN1");
    assert_eq!(info["n_processed"], 1);
    assert_eq!(
        info["n_pseudoaligned"], 0,
        "this fixture exercises unmapped reads"
    );
    let original_head = generation_head(&db, rnaa_storage::generations::OutputGroup::Quant, "RUN1");
    let original = db
        .list_artifacts_for_run(Some("RUN1"))
        .unwrap()
        .into_iter()
        .find(|a| a.kind == ArtifactKind::QuantAbundanceH5)
        .unwrap();
    let shared = PathBuf::from(original.shared_path.unwrap());
    let old_checksum = file_checksum::<Sha256>(&shared).unwrap();
    let extra = paths.raw_run_dir("RUN1").join("extra.fastq");
    fs::write(&extra, read.repeat(2)).unwrap();
    record_raw(&db, "RUN1", &extra);
    success(root, &["quant", "--worker-budget", "1"]);
    let info: serde_json::Value =
        crate::support::tables::quant_run_info(&published_paths(&paths, &db), "RUN1");
    assert_eq!(
        info["n_processed"], 3,
        "newly registered FASTQ must invalidate the completed request"
    );
    let manifest_path = published_paths(&paths, &db)
        .quant_run_dir("RUN1")
        .join("rnaa_quant_manifest.json");
    let saved_generation = file_checksum::<Sha256>(&manifest_path).unwrap();
    success(root, &["quant", "--worker-budget", "1", "--threads", "2"]);
    assert_eq!(
        file_checksum::<Sha256>(&manifest_path).unwrap(),
        saved_generation,
        "CPU-only changes must reuse scientific outputs"
    );
    fs::write(&raw, read.repeat(3)).unwrap();
    record_raw(&db, "RUN1", &raw);
    success(root, &["quant", "--worker-budget", "1"]);
    assert_eq!(file_checksum::<Sha256>(&shared).unwrap(), old_checksum);
    // These reads do not map: new inputs change the scientific request and run
    // observations, while the exact zero-abundance data stay identical. The old
    // HDF5 embedded n_processed/time, so its hash inequality never proved that
    // the numerical payload changed. Check independent generations/immutability
    // and actual changed observations instead of introducing timestamp entropy.
    let replacement = generation_head(&db, rnaa_storage::generations::OutputGroup::Quant, "RUN1");
    assert_ne!(replacement.generation_id, original_head.generation_id);
    assert_ne!(replacement.request_sha256, original_head.request_sha256);
    assert!(db.verify_generation_head(&original_head).unwrap());
    assert!(db.verify_generation_head(&replacement).unwrap());
    let current = published_paths(&paths, &db).quant_run_dir("RUN1");
    let info: serde_json::Value = crate::support::tables::read_json(current.join("run_info.json"));
    assert_eq!(info["n_processed"], 5);
    assert_eq!(info["n_pseudoaligned"], 0);
    assert!(!current.join("abundance.tsv").exists());
    assert_eq!(
        file_checksum::<Sha256>(
            &published_paths(&paths, &db)
                .quant_run_dir("RUN1")
                .join("abundance.h5")
        )
        .unwrap(),
        old_checksum
    );
    success(
        root,
        &[
            "quant",
            "--worker-budget",
            "1",
            "--preprocess",
            "--preprocess-threads",
            "16",
        ],
    );
    let report: serde_json::Value = crate::support::tables::read_json(
        generation_head(
            &db,
            rnaa_storage::generations::OutputGroup::Preprocess,
            "RUN1",
        )
        .preprocess_dir()
        .join("fasterp.json"),
    );
    assert_eq!(report["threads"], 1);
    let qc = preprocess_qc(&db, "RUN1");
    assert_eq!(qc.total_reads_before, 5);
    assert_eq!(file_checksum::<Sha256>(&shared).unwrap(), old_checksum);
    // A changed QC policy must revisit eligibility even when trimmed outputs
    // can be reused. Five good reads and one rejected read pass defaults.
    let bad = format!("@bad\n{sequence}\n+\n{}\n", "!".repeat(sequence.len()));
    fs::write(&raw, format!("{}{bad}", read.repeat(3))).unwrap();
    record_raw(&db, "RUN1", &raw);
    success(root, &["quant", "--worker-budget", "1", "--preprocess"]);
    let mut current = ProjectConfig::load(&paths.config_path).unwrap();
    current.quant.qc_gate.min_pass_rate = Some(0.95);
    current.save(&paths.config_path).unwrap();
    crate::support::commands::failure(root, &["quant", "--worker-budget", "1", "--preprocess"]);
    assert_eq!(run_state(&db, "RUN1"), RunState::QuantDone);
    assert!(!preprocess_qc(&db, "RUN1").gate_passed);
}

#[test]
fn missing_paired_mate_is_a_failed_command() {
    let temp = TempDir::new().unwrap();
    let root = temp.path().to_str().unwrap();
    let (paths, db, project_id) = setup_custom_reference(temp.path());
    let raw = paths.raw_run_dir("RUN1").join("RUN1_1.fastq");
    fs::create_dir_all(raw.parent().unwrap()).unwrap();
    fs::write(&raw, "@read/1\nACGT\n+\nIIII\n").unwrap();
    let mut artifact = artifact_record(&project_id, Some("RUN1"), ArtifactKind::FastqSingle, &raw);
    artifact.kind = ArtifactKind::FastqR1;
    db.record_artifact(&artifact).unwrap();
    db.upsert_run(&RunRecord::new(
        project_id,
        "study",
        "RUN1",
        LibraryLayout::Paired,
        RunState::Verified,
    ))
    .unwrap();
    let result = command(Path::new(root), &["quant", "--worker-budget", "1"]);
    assert!(!result.status.success());
    assert!(String::from_utf8_lossy(&result.stdout).contains("quant_failed\t1"));
    assert_eq!(run_state(&db, "RUN1"), RunState::QuantFailed);
    assert_run_failure_conditions(&db, 0, "quant", &["RUN1"], Condition::InvalidInput);
}
