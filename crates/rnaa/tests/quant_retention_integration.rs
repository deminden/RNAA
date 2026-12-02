use crate::support::catalog::{
    assert_verified_generation, attempt_count, generation_head, published_paths, run_state,
    seal_path, stage_attempts,
};
use crate::support::commands::{command, failure, success};
use crate::support::project::{TestProject, mock_run_metadata};
use crate::support::quant::record_raw;
use crate::support::tables::quant_manifest_path;
#[path = "quant_retention/producers.rs"]
mod producers;
#[path = "quant_retention/qc_outcomes.rs"]
mod qc_outcomes;
use std::fs;

use std::path::{Path, PathBuf};

use rnaa_storage::Database;
use rnaa_storage::generations::{GenerationHead, OutputGroup};
use rnaa_storage::model::ArtifactKind;
use rnaa_storage::paths::ProjectPaths;
use rnaa_storage::state::RunState;
use rnaa_storage::util::{Sha256, file_checksum};
use tempfile::TempDir;

fn setup_project(root: &Path) -> (ProjectPaths, Database) {
    let (paths, db) = TestProject::new(root)
        .with_reference_sources(1)
        .with_runs(1, "SRPTEST", RunState::Verified, mock_run_metadata)
        .parts();
    replace_raw(&paths, &db, "@r1\nACGT\n+\n!!!!\n");
    (paths, db)
}

fn quantified_project() -> (TempDir, ProjectPaths, Database) {
    let project = crate::support::project::temporary_project(setup_project);
    success(project.0.path(), &["quant"]);
    project
}

fn registered_outputs(db: &Database, head: &GenerationHead) -> Vec<(PathBuf, Vec<u8>)> {
    db.list_artifacts_for_run(Some("RUN1"))
        .unwrap()
        .into_iter()
        .filter(|record| Path::new(&record.path).starts_with(&head.payload_path))
        .map(|record| {
            let contents = fs::read(&record.path).unwrap();
            (PathBuf::from(record.path), contents)
        })
        .collect()
}

#[track_caller]
fn assert_output_bytes(files: &[(PathBuf, Vec<u8>)]) {
    for (path, original) in files {
        assert_eq!(fs::read(path).unwrap(), *original, "{}", path.display());
    }
}

#[test]
fn quant_retention_trimmed_deletes_original_fastq() {
    check_fastq_retention("trimmed", true);
}

#[test]
fn quant_retention_none_removes_both_original_and_trimmed_fastq() {
    check_fastq_retention("none", false);
}

fn check_fastq_retention(policy: &str, keep_trimmed: bool) {
    let (temp, paths, db) = crate::support::project::temporary_project(setup_project);
    let root = temp.path();
    replace_raw(&paths, &db, &good_read());

    success(
        root,
        &["quant", "--preprocess", "--fastq-retention", policy],
    );

    let raw_dir = paths.raw_run_dir("RUN1");
    let preprocess = generation_head(&db, OutputGroup::Preprocess, "RUN1").preprocess_dir();
    let trimmed_fastq = preprocess.join("trimmed.fastq.gz");
    let artifacts = db.list_artifacts_for_run(Some("RUN1")).unwrap();
    assert!(!raw_dir.join("RUN1.fastq").exists());
    assert!(!raw_dir.exists(), "empty raw run dir should be pruned");
    assert_eq!(trimmed_fastq.exists(), keep_trimmed);
    assert!(
        preprocess.join("fasterp.json").exists(),
        "QC evidence must survive FASTQ cleanup"
    );
    assert_eq!(
        artifacts
            .iter()
            .any(|item| item.kind == ArtifactKind::FastqTrimmedSingle),
        keep_trimmed
    );
    assert!(
        artifacts
            .iter()
            .all(|item| item.kind != ArtifactKind::FastqSingle)
    );
    let manifest = quant_manifest_path(&published_paths(&paths, &db), "RUN1");
    let generation = file_checksum::<Sha256>(&manifest).unwrap();
    assert!(!db.retained_inputs("RUN1").unwrap().is_empty());
    success(root, &["quant", "--preprocess"]);
    assert_eq!(
        file_checksum::<Sha256>(&manifest).unwrap(),
        generation,
        "authorized retention must preserve cache reuse"
    );
    if keep_trimmed {
        // Updating the policy on completed work must also execute retention.
        success(
            root,
            &["quant", "--preprocess", "--fastq-retention", "none"],
        );
        assert!(!trimmed_fastq.exists());
        assert_eq!(file_checksum::<Sha256>(&manifest).unwrap(), generation);
    }
}

#[test]
fn accidental_deletion_cannot_be_reconciled_as_success() {
    let (temp, paths, db) = quantified_project();
    let root = temp.path();
    fs::remove_file(paths.raw_run_dir("RUN1").join("RUN1.fastq")).unwrap();
    failure(root, &["quant"]);
    assert_eq!(run_state(&db, "RUN1"), RunState::QuantFailed);
    assert!(db.retained_inputs("RUN1").unwrap().is_empty());
}

#[test]
fn failed_native_replacement_preserves_outputs_and_retention_follows_atomic_completion() {
    let (temp, paths, db) = quantified_project();
    let root = temp.path();
    let first = generation_head(&db, OutputGroup::Quant, "RUN1");
    let old_files = registered_outputs(&db, &first);
    assert_eq!(old_files.len(), 3);
    success(root, &["quant", "--threads", "2"]);
    assert_eq!(generation_head(&db, OutputGroup::Quant, "RUN1"), first);
    let raw = paths.raw_run_dir("RUN1").join("RUN1.fastq");
    fs::write(&raw, "@broken\nACGT\n+\n!\n").unwrap();
    failure(root, &["quant", "--fastq-retention", "none"]);
    assert!(raw.exists(), "failed replacement must not prune its inputs");
    assert_eq!(generation_head(&db, OutputGroup::Quant, "RUN1"), first);
    assert_verified_generation(&db, OutputGroup::Quant, "RUN1");
    assert_output_bytes(&old_files);
    assert_eq!(attempt_count(&db, "retention"), 0);
    fs::write(&raw, "@r1\nACGT\n+\nIIII\n@r2\nACGT\n+\nIIII\n").unwrap();
    crate::support::quant::record_raw(&db, "RUN1", &raw);
    success(root, &["quant", "--fastq-retention", "none"]);
    let next = generation_head(&db, OutputGroup::Quant, "RUN1");
    assert_ne!(next.generation_id, first.generation_id);
    assert!(!raw.exists());
    assert_eq!(run_state(&db, "RUN1"), RunState::QuantDone);
    assert_verified_generation(&db, OutputGroup::Quant, "RUN1");
    assert_output_bytes(&old_files);
    let artifacts = db.list_artifacts_for_run(Some("RUN1")).unwrap();
    assert_eq!(artifacts.len(), 3);
    assert!(
        artifacts
            .iter()
            .all(|artifact| Path::new(&artifact.path).starts_with(&next.payload_path))
    );
    assert!(
        artifacts
            .iter()
            .any(|artifact| artifact.kind == ArtifactKind::QuantAbundanceH5)
    );
    assert_eq!(
        db.job_attempts([next.attempt_id.as_str()]).unwrap()[next.attempt_id.as_str()].state,
        "SUCCEEDED"
    );
    let retention = stage_attempts(&db, "retention").next().unwrap();
    assert_eq!(retention.state, "SUCCEEDED");
    assert!(retention.request_sha256.is_some());
    let manifest = quant_manifest_path(&published_paths(&paths, &db), "RUN1");
    let manifest_digest = file_checksum::<Sha256>(&manifest).unwrap();
    assert!(
        db.retained_inputs("RUN1")
            .unwrap()
            .iter()
            .all(|input| input.generation_sha256 == manifest_digest)
    );
    success(root, &["quant"]);
    assert_eq!(generation_head(&db, OutputGroup::Quant, "RUN1"), next);
    fs::remove_file(seal_path(&next.payload_path)).unwrap();
    let result = command(root, &["quant"]);
    assert!(
        !result.status.success(),
        "retained counts require their generation witness"
    );
    assert_eq!(run_state(&db, "RUN1"), RunState::QuantFailed);
    assert_eq!(generation_head(&db, OutputGroup::Quant, "RUN1"), next);
    assert_output_bytes(&old_files);
}

#[test]
fn retention_from_another_generation_cannot_authorize_missing_input() {
    let (temp, paths, db) = quantified_project();
    let root = temp.path();
    let raw = paths.raw_run_dir("RUN1").join("RUN1.fastq");
    let snapshot = rnaa_storage::ManifestArtifact::snapshot("FASTQ_SINGLE", &raw).unwrap();
    // Inject a receipt for an unrelated generation without the retention proof.
    rusqlite::Connection::open(db.path())
        .unwrap()
        .execute(
            "INSERT INTO retained_inputs (project_id, run_accession, generation_sha256, path, artifact_json, recorded_at)
             VALUES (?1, 'RUN1', ?2, ?3, ?4, CURRENT_TIMESTAMP)",
            rusqlite::params![db.project_id(), "0".repeat(64), snapshot.path, serde_json::to_string(&snapshot).unwrap()],
        )
        .unwrap();
    fs::remove_file(raw).unwrap();
    failure(root, &["quant"]);
    assert_eq!(run_state(&db, "RUN1"), RunState::QuantFailed);
}

fn good_read() -> String {
    let sequence = "ACGTTCGATCGGATCGATCGATCGATGCTAGCTAGCATCGATCGTAGCTAGCTAGCTGACTGATCGATCGTAGCTAGCTGATCGTAGCTAGCTAGCATCGA";
    format!("@read\n{sequence}\n+\n{}\n", "I".repeat(sequence.len()))
}

fn replace_raw(paths: &ProjectPaths, db: &Database, contents: &str) -> PathBuf {
    let raw = paths.raw_run_dir("RUN1").join("RUN1.fastq");
    fs::create_dir_all(raw.parent().unwrap()).unwrap();
    fs::write(&raw, contents).unwrap();
    record_raw(db, "RUN1", &raw);
    raw
}
