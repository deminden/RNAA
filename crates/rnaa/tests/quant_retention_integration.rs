#[path = "quant_retention/producers.rs"]
mod producers;
#[path = "quant_retention/qc_outcomes.rs"]
mod qc_outcomes;
use std::collections::BTreeMap;
use std::fs;
use std::io::Write;

use flate2::Compression;
use flate2::write::GzEncoder;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use rnaa_core::Database;
use rnaa_core::config::ProjectConfig;
use rnaa_core::model::{ArtifactKind, ArtifactRecord, LibraryLayout, RunRecord};
use rnaa_core::paths::ProjectPaths;
use rnaa_core::state::RunState;
use rnaa_core::util::{compute_sha256, file_size, now_rfc3339};
use tempfile::TempDir;

fn rnaa_bin() -> &'static str {
    env!("CARGO_BIN_EXE_rnaa")
}

fn run_cmd(args: &[&str], extra_path: Option<&Path>) -> Output {
    let mut cmd = Command::new(rnaa_bin());
    cmd.args(args);
    if let Some(path) = extra_path {
        let current_path = std::env::var("PATH").unwrap_or_default();
        cmd.env("PATH", format!("{}:{}", path.display(), current_path));
    }
    cmd.output().expect("failed to execute rnaa")
}

fn run_ok(args: &[&str], extra_path: Option<&Path>) {
    let output = run_cmd(args, extra_path);
    assert!(
        output.status.success(),
        "command failed: rnaa {}\nstdout:\n{}\nstderr:\n{}",
        args.join(" "),
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
}

fn write_gzip(path: &Path, contents: &[u8]) {
    let file = fs::File::create(path).expect("failed to create gzip fixture");
    let mut encoder = GzEncoder::new(file, Compression::default());
    encoder
        .write_all(contents)
        .expect("failed to write gzip fixture");
    encoder.finish().expect("failed to finish gzip fixture");
}

fn write_minimal_inputs(root: &Path) -> (PathBuf, PathBuf) {
    let cdna = root.join("test.cdna.fa.gz");
    let gtf = root.join("test.gtf.gz");
    write_gzip(
        &cdna,
        br#">tx1
ACGTACGTACGT
"#,
    );
    write_gzip(&gtf, br#"chr1	src	transcript	1	100	.	+	.	gene_id "G1"; gene_name "Gene1"; gene_biotype "protein_coding"; transcript_id "tx1";
"#);
    (cdna, gtf)
}

fn setup_project(root: &Path) -> (ProjectPaths, Database, String) {
    let paths = ProjectPaths::new(root);
    let db = Database::open(root).expect("failed to open database");
    let (cdna, gtf) = write_minimal_inputs(root);

    let mut config = ProjectConfig::load(&paths.config_path).expect("failed to load config");
    config.refs.custom_cdna = cdna.display().to_string();
    config.refs.custom_gtf = gtf.display().to_string();
    config
        .save(&paths.config_path)
        .expect("failed to save project config");
    db.set_project_config(&config)
        .expect("failed to persist project config");

    let cdna_sha = compute_sha256(&cdna).expect("failed to hash cdna");
    let gtf_sha = compute_sha256(&gtf).expect("failed to hash gtf");
    let reference_id = format!("custom_{}_{}", &cdna_sha[..12], &gtf_sha[..12]);
    let reference_dir = paths.reference_dir(&reference_id);
    fs::create_dir_all(&reference_dir).expect("failed to create reference dir");
    fs::write(reference_dir.join("kallisto.index"), b"index").expect("failed to write index");
    fs::write(
        reference_dir.join("tx2gene.tsv"),
        b"transcript_id\tgene_id\ntx1\tG1\n",
    )
    .expect("failed to write tx2gene");
    fs::write(
        reference_dir.join("gene_annotation.tsv"),
        b"gene_id\tgene_name\tgene_biotype\nG1\tGene1\tprotein_coding\n",
    )
    .expect("failed to write annotation");

    let project_id = db.project().expect("failed to load project").project_id;
    let run = RunRecord {
        project_id: project_id.clone(),
        study_accession: "SRPTEST".to_string(),
        source_study_accession: None,
        run_accession: "RUN1".to_string(),
        sample_accession: Some("SAMP_RUN1".to_string()),
        experiment_accession: Some("EXP_RUN1".to_string()),
        library_layout: LibraryLayout::Single,
        instrument_platform: Some("ILLUMINA".to_string()),
        instrument_model: Some("TEST".to_string()),
        remote_files: Vec::new(),
        metadata: BTreeMap::new(),
        state: RunState::Verified,
        last_error: None,
        updated_at: now_rfc3339(),
    };
    db.upsert_run(&run).expect("failed to upsert run");

    let raw_dir = paths.raw_run_dir("RUN1");
    fs::create_dir_all(&raw_dir).expect("failed to create raw dir");
    let raw_fastq = raw_dir.join("RUN1.fastq");
    fs::write(&raw_fastq, b"@r1\nACGT\n+\n!!!!\n").expect("failed to write fastq");
    db.record_artifact(&ArtifactRecord {
        project_id: project_id.clone(),
        run_accession: Some("RUN1".to_string()),
        kind: ArtifactKind::FastqSingle,
        path: raw_fastq.display().to_string(),
        blob_id: None,
        shared_path: None,
        checksum_type: "sha256".to_string(),
        checksum: compute_sha256(&raw_fastq).expect("failed to hash raw fastq"),
        bytes: file_size(&raw_fastq).expect("failed to stat raw fastq"),
        created_at: now_rfc3339(),
    })
    .expect("failed to record artifact");

    (paths, db, project_id)
}

fn seed_trimmed_fastq(paths: &ProjectPaths, db: &Database, project_id: &str) {
    use rnaa_core::{VerifiedFile, traits::Preprocessor};
    let raw = replace_raw(paths, db, &good_read());
    let run = db.get_run("RUN1").unwrap().unwrap();
    let config = ProjectConfig::load(&paths.config_path).unwrap();
    let inputs = [VerifiedFile {
        artifact_kind: ArtifactKind::FastqSingle,
        checksum_type: "sha256".into(),
        checksum: compute_sha256(&raw).unwrap(),
        bytes: file_size(&raw).unwrap(),
        integrity_source: "fixture".into(),
        path: raw,
    }];
    let artifacts = rnaa_stages::preprocess::FasterpInProcessPreprocessor
        .preprocess(&run, &inputs, paths, &config)
        .unwrap();
    for (kind, path) in [
        (
            ArtifactKind::FastqTrimmedSingle,
            artifacts.fastqs[0].path.clone(),
        ),
        (ArtifactKind::PreprocessReport, artifacts.report_json),
        (
            ArtifactKind::Manifest,
            artifacts.out_dir.join("rnaa_preprocess_manifest.json"),
        ),
    ] {
        db.record_artifact(&ArtifactRecord {
            project_id: project_id.into(),
            run_accession: Some("RUN1".into()),
            kind,
            path: path.display().to_string(),
            blob_id: None,
            shared_path: None,
            checksum_type: "sha256".into(),
            checksum: compute_sha256(&path).unwrap(),
            bytes: file_size(&path).unwrap(),
            created_at: now_rfc3339(),
        })
        .unwrap();
    }
    db.set_run_state("RUN1", RunState::PreprocessDone, None)
        .unwrap();
}

#[test]
fn quant_retention_trimmed_deletes_original_fastq() {
    let temp = TempDir::new().expect("failed to create tempdir");
    let root = temp.path();
    run_ok(
        &["init", "--root", root.to_str().expect("invalid root path")],
        None,
    );
    let (paths, db, project_id) = setup_project(root);
    seed_trimmed_fastq(&paths, &db, &project_id);

    run_ok(
        &[
            "quant",
            "--root",
            root.to_str().expect("invalid root path"),
            "--preprocess",
            "--fastq-retention",
            "trimmed",
        ],
        None,
    );

    let raw_fastq = paths.raw_run_dir("RUN1").join("RUN1.fastq");
    let trimmed_fastq = paths
        .preprocess_run_dir("RUN1", "kallistors")
        .join("trimmed.fastq");
    let artifacts = db
        .list_artifacts_for_run(Some("RUN1"))
        .expect("failed to list artifacts");
    assert!(
        !raw_fastq.exists(),
        "raw FASTQ should be removed from raw dir"
    );
    assert!(
        !paths.raw_run_dir("RUN1").exists(),
        "empty raw run dir should be pruned"
    );
    assert!(trimmed_fastq.exists(), "trimmed FASTQ should remain");
    assert!(
        artifacts
            .iter()
            .any(|item| item.kind == ArtifactKind::FastqTrimmedSingle)
    );
    assert!(
        !artifacts
            .iter()
            .any(|item| item.kind == ArtifactKind::FastqSingle)
    );
    assert!(
        !artifacts
            .iter()
            .any(|item| item.kind == ArtifactKind::Trash),
        "retention should not record trash artifacts"
    );
    let manifest = paths
        .with_generation_heads(&db)
        .unwrap()
        .quant_run_dir("RUN1", "kallistors")
        .join("rnaa_quant_manifest.json");
    let generation = compute_sha256(&manifest).unwrap();
    assert!(!db.retained_inputs("RUN1").unwrap().is_empty());
    run_ok(
        &["quant", "--root", root.to_str().unwrap(), "--preprocess"],
        None,
    );
    assert_eq!(
        compute_sha256(&manifest).unwrap(),
        generation,
        "authorized retention must preserve cache reuse"
    );
    // Updating a retention policy on already completed work must also execute it.
    run_ok(
        &[
            "quant",
            "--root",
            root.to_str().unwrap(),
            "--fastq-retention",
            "none",
        ],
        None,
    );
    assert!(!trimmed_fastq.exists());
    assert_eq!(compute_sha256(&manifest).unwrap(), generation);
}

#[test]
fn quant_retention_none_removes_both_original_and_trimmed_fastq() {
    let temp = TempDir::new().expect("failed to create tempdir");
    let root = temp.path();
    run_ok(
        &["init", "--root", root.to_str().expect("invalid root path")],
        None,
    );
    let (paths, db, project_id) = setup_project(root);
    seed_trimmed_fastq(&paths, &db, &project_id);

    run_ok(
        &[
            "quant",
            "--root",
            root.to_str().expect("invalid root path"),
            "--preprocess",
            "--fastq-retention",
            "none",
        ],
        None,
    );

    let raw_fastq = paths.raw_run_dir("RUN1").join("RUN1.fastq");
    let trimmed_fastq = paths
        .preprocess_run_dir("RUN1", "kallistors")
        .join("trimmed.fastq");

    let artifacts = db
        .list_artifacts_for_run(Some("RUN1"))
        .expect("failed to list artifacts");
    assert!(!raw_fastq.exists(), "raw FASTQ should be removed");
    assert!(!trimmed_fastq.exists(), "trimmed FASTQ should be removed");
    assert!(
        !paths.raw_run_dir("RUN1").exists(),
        "empty raw run dir should be pruned"
    );
    assert!(
        paths
            .preprocess_run_dir("RUN1", "kallistors")
            .join("fasterp.json")
            .exists(),
        "QC evidence must survive FASTQ cleanup"
    );
    assert!(!artifacts.iter().any(|item| {
        matches!(
            item.kind,
            ArtifactKind::FastqSingle | ArtifactKind::FastqTrimmedSingle
        )
    }));
    assert!(
        !artifacts
            .iter()
            .any(|item| item.kind == ArtifactKind::Trash),
        "retention should not record trash artifacts"
    );
    let manifest = paths
        .with_generation_heads(&db)
        .unwrap()
        .quant_run_dir("RUN1", "kallistors")
        .join("rnaa_quant_manifest.json");
    let generation = compute_sha256(&manifest).unwrap();
    assert!(!db.retained_inputs("RUN1").unwrap().is_empty());
    run_ok(
        &["quant", "--root", root.to_str().unwrap(), "--preprocess"],
        None,
    );
    assert_eq!(
        compute_sha256(&manifest).unwrap(),
        generation,
        "authorized retention must preserve cache reuse"
    );
}

#[test]
fn accidental_deletion_cannot_be_reconciled_as_success() {
    let temp = TempDir::new().unwrap();
    let root = temp.path();
    run_ok(&["init", "--root", root.to_str().unwrap()], None);
    let (paths, db, _) = setup_project(root);
    run_ok(&["quant", "--root", root.to_str().unwrap()], None);
    fs::remove_file(paths.raw_run_dir("RUN1").join("RUN1.fastq")).unwrap();
    let result = run_cmd(&["quant", "--root", root.to_str().unwrap()], None);
    assert!(!result.status.success());
    assert_eq!(
        db.get_run("RUN1").unwrap().unwrap().state,
        RunState::QuantFailed
    );
    assert!(db.retained_inputs("RUN1").unwrap().is_empty());
}

#[test]
fn failed_native_replacement_preserves_outputs_and_retention_follows_atomic_completion() {
    use rnaa_core::generations::OutputGroup;
    let temp = TempDir::new().unwrap();
    let root = temp.path();
    let root_str = root.to_str().unwrap();
    run_ok(&["init", "--root", root_str], None);
    let (paths, db, project_id) = setup_project(root);
    run_ok(&["quant", "--root", root_str], None);
    let first = db
        .generation_head(OutputGroup::Quant, "RUN1")
        .unwrap()
        .unwrap();
    let old_files = db
        .list_artifacts_for_run(Some("RUN1"))
        .unwrap()
        .into_iter()
        .filter(|artifact| Path::new(&artifact.path).starts_with(&first.payload_path))
        .map(|artifact| {
            let contents = fs::read(&artifact.path).unwrap();
            (PathBuf::from(artifact.path), contents)
        })
        .collect::<Vec<_>>();
    assert_eq!(old_files.len(), 3);
    let assert_old_unchanged = || {
        for (path, contents) in &old_files {
            assert_eq!(fs::read(path).unwrap(), *contents);
        }
    };
    run_ok(&["quant", "--root", root_str, "--threads", "2"], None);
    assert_eq!(
        db.generation_head(OutputGroup::Quant, "RUN1")
            .unwrap()
            .unwrap(),
        first
    );
    let raw = paths.raw_run_dir("RUN1").join("RUN1.fastq");
    fs::write(&raw, "@broken\nACGT\n+\n!\n").unwrap();
    let result = run_cmd(
        &["quant", "--root", root_str, "--fastq-retention", "none"],
        None,
    );
    assert!(!result.status.success());
    assert!(raw.exists(), "failed replacement must not prune its inputs");
    assert_eq!(
        db.generation_head(OutputGroup::Quant, "RUN1")
            .unwrap()
            .unwrap(),
        first
    );
    assert!(db.verify_generation(OutputGroup::Quant, "RUN1").unwrap());
    assert_old_unchanged();
    assert!(
        !db.list_job_attempts(100)
            .unwrap()
            .iter()
            .any(|attempt| attempt.stage == "retention")
    );
    fs::write(&raw, "@r1\nACGT\n+\nIIII\n@r2\nACGT\n+\nIIII\n").unwrap();
    db.record_artifact(&ArtifactRecord {
        project_id,
        run_accession: Some("RUN1".into()),
        kind: ArtifactKind::FastqSingle,
        path: raw.display().to_string(),
        blob_id: None,
        shared_path: None,
        checksum_type: "sha256".into(),
        checksum: compute_sha256(&raw).unwrap(),
        bytes: file_size(&raw).unwrap(),
        created_at: now_rfc3339(),
    })
    .unwrap();
    run_ok(&["quant", "--root", root_str], None);
    let next = db
        .generation_head(OutputGroup::Quant, "RUN1")
        .unwrap()
        .unwrap();
    assert_ne!(next.generation_id, first.generation_id);
    assert!(!raw.exists());
    assert_eq!(
        db.get_run("RUN1").unwrap().unwrap().state,
        RunState::QuantDone
    );
    assert!(db.verify_generation(OutputGroup::Quant, "RUN1").unwrap());
    assert_old_unchanged();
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
    let attempts = db.list_job_attempts(100).unwrap();
    assert_eq!(
        attempts
            .iter()
            .find(|attempt| attempt.attempt_id == next.attempt_id)
            .unwrap()
            .state,
        "SUCCEEDED"
    );
    let retention = attempts
        .iter()
        .find(|attempt| attempt.stage == "retention")
        .unwrap();
    assert_eq!(retention.state, "SUCCEEDED");
    assert!(retention.request_sha256.is_some());
    let current = paths.with_generation_heads(&db).unwrap();
    let manifest = current
        .quant_run_dir("RUN1", "kallistors")
        .join("rnaa_quant_manifest.json");
    let manifest_digest = compute_sha256(&manifest).unwrap();
    assert!(
        db.retained_inputs("RUN1")
            .unwrap()
            .iter()
            .all(|input| input.generation_sha256 == manifest_digest)
    );
    run_ok(&["quant", "--root", root_str], None);
    assert_eq!(
        db.generation_head(OutputGroup::Quant, "RUN1")
            .unwrap()
            .unwrap(),
        next
    );
    fs::remove_file(next.payload_path.parent().unwrap().join("seal.json")).unwrap();
    let result = run_cmd(&["quant", "--root", root_str], None);
    assert!(
        !result.status.success(),
        "retained counts require their generation witness"
    );
    assert_eq!(
        db.get_run("RUN1").unwrap().unwrap().state,
        RunState::QuantFailed
    );
    assert_eq!(
        db.generation_head(OutputGroup::Quant, "RUN1")
            .unwrap()
            .unwrap(),
        next
    );
    assert_old_unchanged();
}

#[test]
fn retention_from_another_generation_cannot_authorize_missing_input() {
    let temp = TempDir::new().unwrap();
    let root = temp.path();
    run_ok(&["init", "--root", root.to_str().unwrap()], None);
    let (paths, db, _) = setup_project(root);
    run_ok(&["quant", "--root", root.to_str().unwrap()], None);
    let raw = paths.raw_run_dir("RUN1").join("RUN1.fastq");
    let snapshot = rnaa_core::ManifestArtifact::snapshot("FASTQ_SINGLE", &raw).unwrap();
    db.record_retained_input("RUN1", &"0".repeat(64), &snapshot)
        .unwrap();
    fs::remove_file(raw).unwrap();
    let result = run_cmd(&["quant", "--root", root.to_str().unwrap()], None);
    assert!(!result.status.success());
    assert_eq!(
        db.get_run("RUN1").unwrap().unwrap().state,
        RunState::QuantFailed
    );
}

fn good_read() -> String {
    let sequence = "ACGTTCGATCGGATCGATCGATCGATGCTAGCTAGCATCGATCGTAGCTAGCTAGCTGACTGATCGATCGTAGCTAGCTGATCGTAGCTAGCTAGCATCGA";
    format!("@read\n{sequence}\n+\n{}\n", "I".repeat(sequence.len()))
}

fn replace_raw(paths: &ProjectPaths, db: &Database, contents: &str) -> PathBuf {
    let raw = paths.raw_run_dir("RUN1").join("RUN1.fastq");
    fs::create_dir_all(raw.parent().unwrap()).unwrap();
    fs::write(&raw, contents).unwrap();
    db.record_artifact(&ArtifactRecord {
        project_id: db.project_id().into(),
        run_accession: Some("RUN1".into()),
        kind: ArtifactKind::FastqSingle,
        path: raw.display().to_string(),
        blob_id: None,
        shared_path: None,
        checksum_type: "sha256".into(),
        checksum: compute_sha256(&raw).unwrap(),
        bytes: file_size(&raw).unwrap(),
        created_at: now_rfc3339(),
    })
    .unwrap();
    raw
}
