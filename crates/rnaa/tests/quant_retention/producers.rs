//! Producer generations preserve reports, retained history and count evidence.
use super::*;
use crate::support::catalog::preprocess_qc;
use crate::support::catalog::published_paths;
use crate::support::catalog::{annotated_run, attempt_count, generation_head, run_state};
use crate::support::project::edit_project_config;

const PRUNE_FASTQS: &[&str] = &[
    "quant",
    "--preprocess",
    "--fastq-retention",
    "none",
    "--worker-budget",
    "1",
];

fn setup_preprocessing(root: &Path) -> (ProjectPaths, Database) {
    let (paths, db) = setup_project(root);
    edit_project_config(&paths, |config| config.quant.preprocess = true);
    (paths, db)
}

#[test]
fn unsealed_preprocessing_files_do_not_replace_generation_publication() -> anyhow::Result<()> {
    let fixture = TempDir::new()?;
    let (fixture_paths, fixture_db) = setup_preprocessing(fixture.path());
    let reads = good_read().repeat(3);
    replace_raw(&fixture_paths, &fixture_db, &reads);
    success(fixture.path(), &["quant", "--worker-budget", "1"]);
    let outputs = generation_head(&fixture_db, OutputGroup::Preprocess, "RUN1").preprocess_dir();

    let temp = TempDir::new()?;
    let root = temp.path();
    let (paths, db) = setup_preprocessing(root);
    replace_raw(&paths, &db, &reads);
    let unsealed = paths.quant_run_dir("RUN1").join("fasterp");
    fs::create_dir_all(&unsealed)?;
    for file in fs::read_dir(outputs)? {
        let file = file?;
        fs::copy(file.path(), unsealed.join(file.file_name()))?;
    }
    let report_path = unsealed.join("fasterp.json");
    let report = fs::read(&report_path)?;

    success(root, &["quant", "--worker-budget", "1"]);
    let head = generation_head(&db, OutputGroup::Preprocess, "RUN1");
    assert!(db.verify_generation_head(&head)?);
    assert_verified_generation(&db, OutputGroup::Quant, "RUN1");
    assert_eq!(fs::read(report_path)?, report);
    Ok(())
}

#[test]
fn preprocessing_generations_preserve_prior_files_and_authorize_only_consumed_trimmed_reads() {
    let temp = TempDir::new().unwrap();
    let root = temp.path();
    let (paths, db) = setup_preprocessing(root);
    replace_raw(&paths, &db, &good_read().repeat(3));
    success(root, &["quant", "--preprocess", "--worker-budget", "1"]);
    let first = generation_head(&db, OutputGroup::Preprocess, "RUN1");
    let original = registered_outputs(&db, &first);
    assert_eq!(original.len(), 3);
    edit_project_config(&paths, |config| {
        config.quant.qc_gate.min_pass_rate = Some(0.7)
    });
    success(root, &["quant", "--worker-budget", "1"]);
    assert_eq!(
        generation_head(&db, OutputGroup::Preprocess, "RUN1"),
        first,
        "a policy reevaluation can reuse outputs without writing into the published generation"
    );
    replace_raw(&paths, &db, &good_read().repeat(4));
    success(
        root,
        &[
            "quant",
            "--worker-budget",
            "1",
            "--fastq-retention",
            "original",
        ],
    );
    let next = generation_head(&db, OutputGroup::Preprocess, "RUN1");
    assert_ne!(next.generation_id, first.generation_id);
    let current = next.preprocess_dir();
    let trimmed = current.join("trimmed.fastq.gz");
    assert!(!trimmed.exists());
    assert_verified_generation(&db, OutputGroup::Preprocess, "RUN1");
    assert_verified_generation(&db, OutputGroup::Quant, "RUN1");
    assert!(
        db.retained_inputs("RUN1")
            .unwrap()
            .iter()
            .any(|record| record.artifact.path == trimmed.display().to_string())
    );
    assert_output_bytes(&original);
    assert!(
        !db.list_artifacts_for_run(Some("RUN1"))
            .unwrap()
            .iter()
            .any(|record| Path::new(&record.path).starts_with(&first.payload_path))
    );
    success(root, &["quant"]);
    assert_eq!(generation_head(&db, OutputGroup::Preprocess, "RUN1"), next);
    let report = current.join("fasterp.json");
    crate::support::shared_analysis::overwrite(&report, "corrupted");
    assert!(!db.verify_generation_head(&next).unwrap());
    success(root, &["quant", "--worker-budget", "1"]);
    assert_ne!(generation_head(&db, OutputGroup::Preprocess, "RUN1"), next);
    assert_eq!(
        fs::read_to_string(report).unwrap(),
        "corrupted",
        "repair must publish a new generation"
    );
    assert_verified_generation(&db, OutputGroup::Preprocess, "RUN1");
    assert_output_bytes(&original);
}

#[test]
fn generation_retention_preserves_reports_and_does_not_mask_report_corruption() {
    let temp = TempDir::new().unwrap();
    let root = temp.path();
    let (paths, db) = setup_preprocessing(root);
    let raw = replace_raw(&paths, &db, &good_read().repeat(3));
    success(root, PRUNE_FASTQS);
    let preprocess = generation_head(&db, OutputGroup::Preprocess, "RUN1");
    let quant = generation_head(&db, OutputGroup::Quant, "RUN1");
    let current = preprocess.preprocess_dir();
    let report = current.join("fasterp.json");
    assert!(!raw.exists());
    assert!(!current.join("trimmed.fastq.gz").exists());
    assert!(report.is_file());
    assert_verified_generation(&db, OutputGroup::Preprocess, "RUN1");
    assert_verified_generation(&db, OutputGroup::Quant, "RUN1");
    success(root, &["quant"]);
    assert_eq!(
        generation_head(&db, OutputGroup::Preprocess, "RUN1"),
        preprocess
    );
    assert_eq!(generation_head(&db, OutputGroup::Quant, "RUN1"), quant);
    success(root, &["qc", "reevaluate"]);
    let before = preprocess_qc(&db, "RUN1");
    let mut lease = rnaa_storage::jobs::JobLease::try_acquire(
        &db,
        rnaa_storage::jobs::JobStage::Preprocess,
        Some("RUN1"),
        &[RunState::QuantDone],
    )
    .unwrap()
    .unwrap();
    let result = command(root, &["qc", "reevaluate"]);
    assert!(result.status.success());
    assert!(String::from_utf8_lossy(&result.stdout).contains("qc_busy_runs\t1"));
    assert_eq!(run_state(&db, "RUN1"), RunState::PreprocessRunning);
    assert_eq!(preprocess_qc(&db, "RUN1").updated_at, before.updated_at);
    lease
        .database()
        .set_run_state("RUN1", RunState::QuantDone, None)
        .unwrap();
    lease
        .finish(rnaa_storage::jobs::JobOutcome::Succeeded, None)
        .unwrap();
    drop(lease);
    let mut analysis = rnaa_storage::jobs::JobLease::try_acquire(
        &db,
        rnaa_storage::jobs::JobStage::Normalize,
        None,
        &[],
    )
    .unwrap()
    .unwrap();
    failure(root, &["qc", "reevaluate"]);
    assert_eq!(preprocess_qc(&db, "RUN1").updated_at, before.updated_at);
    analysis
        .finish(
            rnaa_storage::jobs::JobOutcome::Failed,
            Some("test finished"),
        )
        .unwrap();
    drop(analysis);
    crate::support::shared_analysis::overwrite(&report, "damaged");
    failure(root, &["qc", "reevaluate"]);
    assert_eq!(preprocess_qc(&db, "RUN1").updated_at, before.updated_at);
    failure(root, &["quant"]);
    assert_eq!(run_state(&db, "RUN1"), RunState::QuantDone);
    assert_eq!(generation_head(&db, OutputGroup::Quant, "RUN1"), quant);
}

fn downloaded_preprocessing_fixture(root: &Path) -> (ProjectPaths, Database) {
    use crate::support::download::Server;
    let (paths, db) = setup_preprocessing(root);
    let server = Server::new();
    server.origin(
        "/download.fastq",
        good_read().repeat(3).into_bytes(),
        Some("\"reads-v1\""),
        200,
    );
    let mut run = annotated_run(&db, "RUN1");
    run.remote_files = vec![server.remote(root, "/download.fastq", "download.fastq", false)];
    db.upsert_run(&run).unwrap();
    db.set_run_state("RUN1", RunState::Resolved, None).unwrap();
    edit_project_config(&paths, |config| config.download.retries = 0);
    success(root, &["download", "--concurrency", "1"]);
    server.assert_requests(&["GET /download.fastq"]);
    (paths, db)
}

#[test]
fn cached_preprocessing_digests_still_detect_same_size_changes() -> anyhow::Result<()> {
    use crate::support::commands::success_metrics;
    use rnaa_storage::eligibility::EligibilityState::{InvalidEvidence, PreprocessRequired};

    let temp = TempDir::new()?;
    let root = temp.path();
    let (paths, db) = downloaded_preprocessing_fixture(root);
    success(root, &["quant", "--worker-budget", "1"]);
    let quant = generation_head(&db, OutputGroup::Quant, "RUN1");
    let raw = published_paths(&paths, &db)
        .raw_run_dir("RUN1")
        .join("download.fastq");
    let trimmed = generation_head(&db, OutputGroup::Preprocess, "RUN1")
        .preprocess_dir()
        .join("trimmed.fastq.gz");
    let qc = ["qc", "reevaluate"];
    let qualified = rnaa_storage::filesystem::type_name(&raw).as_deref() == Some("apfs");
    let metrics = success_metrics(root, &qc);
    if qualified {
        assert_eq!(metrics.counters.digest_bytes_fastq, 0);
    }

    for (path, expected) in [(raw, PreprocessRequired), (trimmed, InvalidEvidence)] {
        let permissions = fs::metadata(&path)?.permissions();
        let original = fs::read(&path)?;
        let mut changed = original.clone();
        changed[0] ^= 1;
        crate::support::shared_analysis::make_writable(&path);
        fs::write(&path, changed)?;
        fs::set_permissions(&path, permissions.clone())?;
        assert_eq!(
            command(root, &qc).status.success(),
            expected != InvalidEvidence
        );
        assert_eq!(db.eligibility("RUN1")?.unwrap().descriptor.state, expected);
        assert_eq!(generation_head(&db, OutputGroup::Quant, "RUN1"), quant);
        crate::support::shared_analysis::make_writable(&path);
        fs::write(&path, original)?;
        fs::set_permissions(&path, permissions)?;
        success(root, &qc);
        if qualified {
            assert_eq!(success_metrics(root, &qc).counters.digest_bytes_fastq, 0);
        }
    }
    Ok(())
}

#[test]
fn downloaded_and_preprocessed_generations_remain_verified_after_all_fastqs_are_pruned() {
    let temp = TempDir::new().unwrap();
    let root = temp.path();
    let (paths, db) = downloaded_preprocessing_fixture(root);
    let download = generation_head(&db, OutputGroup::Download, "RUN1");
    let downloaded = published_paths(&paths, &db);
    let raw = downloaded.raw_run_dir("RUN1").join("download.fastq");
    assert!(raw.is_file());
    success(root, PRUNE_FASTQS);
    assert!(!raw.exists());
    for group in [
        OutputGroup::Download,
        OutputGroup::Preprocess,
        OutputGroup::Quant,
    ] {
        assert_verified_generation(&db, group, "RUN1");
    }
    assert!(downloaded.manifest_path("download", "RUN1").is_file());
    let quant = generation_head(&db, OutputGroup::Quant, "RUN1");
    // The HTTP server is gone: retention evidence must prevent a false redownload.
    success(root, &["download", "--concurrency", "1"]);
    success(root, &["quant"]);
    assert_eq!(run_state(&db, "RUN1"), RunState::QuantDone);
    assert_eq!(
        generation_head(&db, OutputGroup::Download, "RUN1"),
        download
    );
    assert_eq!(generation_head(&db, OutputGroup::Quant, "RUN1"), quant);
    assert_eq!(attempt_count(&db, "download"), 1);
}
