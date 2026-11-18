//! Producer generations preserve reports, retained history and count evidence.
use super::*;

#[test]
fn preprocessing_generations_preserve_prior_files_and_authorize_only_consumed_trimmed_reads() {
    use rnaa_core::generations::OutputGroup;
    let temp = TempDir::new().unwrap();
    let root = temp.path().to_str().unwrap();
    run_ok(&["init", "--root", root], None);
    let (paths, db, _) = setup_project(temp.path());
    replace_raw(&paths, &db, &good_read().repeat(3));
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
    let original = db
        .list_artifacts_for_run(Some("RUN1"))
        .unwrap()
        .into_iter()
        .filter(|record| Path::new(&record.path).starts_with(&first.payload_path))
        .map(|record| {
            let contents = fs::read(&record.path).unwrap();
            (PathBuf::from(record.path), contents)
        })
        .collect::<Vec<_>>();
    assert_eq!(original.len(), 3);
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    config.quant.qc_gate.min_pass_rate = Some(0.7);
    config.save(&paths.config_path).unwrap();
    run_ok(&["quant", "--root", root, "--worker-budget", "1"], None);
    assert_eq!(
        db.generation_head(OutputGroup::Preprocess, "RUN1")
            .unwrap()
            .unwrap(),
        first,
        "a policy reevaluation can reuse outputs without writing into the published generation"
    );
    replace_raw(&paths, &db, &good_read().repeat(4));
    run_ok(
        &[
            "quant",
            "--root",
            root,
            "--worker-budget",
            "1",
            "--fastq-retention",
            "original",
        ],
        None,
    );
    let next = db
        .generation_head(OutputGroup::Preprocess, "RUN1")
        .unwrap()
        .unwrap();
    assert_ne!(next.generation_id, first.generation_id);
    let current = paths.with_generation_heads(&db).unwrap();
    let trimmed = current
        .preprocess_run_dir("RUN1", "kallistors")
        .join("trimmed.fastq");
    assert!(!trimmed.exists());
    assert!(
        db.verify_generation(OutputGroup::Preprocess, "RUN1")
            .unwrap()
    );
    assert!(db.verify_generation(OutputGroup::Quant, "RUN1").unwrap());
    assert!(
        db.retained_inputs("RUN1")
            .unwrap()
            .iter()
            .any(|record| record.artifact.path == trimmed.display().to_string())
    );
    for (path, bytes) in &original {
        assert_eq!(fs::read(path).unwrap(), *bytes);
    }
    assert!(
        !db.list_artifacts_for_run(Some("RUN1"))
            .unwrap()
            .iter()
            .any(|record| Path::new(&record.path).starts_with(&first.payload_path))
    );
    run_ok(&["quant", "--root", root], None);
    assert_eq!(
        db.generation_head(OutputGroup::Preprocess, "RUN1")
            .unwrap()
            .unwrap(),
        next
    );
    let report = current
        .preprocess_run_dir("RUN1", "kallistors")
        .join("fasterp.json");
    fs::write(&report, "corrupted").unwrap();
    assert!(
        !db.verify_generation(OutputGroup::Preprocess, "RUN1")
            .unwrap()
    );
    run_ok(&["quant", "--root", root, "--worker-budget", "1"], None);
    assert_ne!(
        db.generation_head(OutputGroup::Preprocess, "RUN1")
            .unwrap()
            .unwrap(),
        next
    );
    assert_eq!(
        fs::read_to_string(report).unwrap(),
        "corrupted",
        "repair must publish a new generation"
    );
    assert!(
        db.verify_generation(OutputGroup::Preprocess, "RUN1")
            .unwrap()
    );
    for (path, bytes) in &original {
        assert_eq!(fs::read(path).unwrap(), *bytes);
    }
}

#[test]
fn generation_retention_preserves_reports_and_does_not_mask_report_corruption() {
    use rnaa_core::generations::OutputGroup;
    let temp = TempDir::new().unwrap();
    let root = temp.path().to_str().unwrap();
    run_ok(&["init", "--root", root], None);
    let (paths, db, _) = setup_project(temp.path());
    let raw = replace_raw(&paths, &db, &good_read().repeat(3));
    run_ok(
        &[
            "quant",
            "--root",
            root,
            "--preprocess",
            "--fastq-retention",
            "none",
            "--worker-budget",
            "1",
        ],
        None,
    );
    let preprocess = db
        .generation_head(OutputGroup::Preprocess, "RUN1")
        .unwrap()
        .unwrap();
    let quant = db
        .generation_head(OutputGroup::Quant, "RUN1")
        .unwrap()
        .unwrap();
    let current = paths.with_generation_heads(&db).unwrap();
    let report = current
        .preprocess_run_dir("RUN1", "kallistors")
        .join("fasterp.json");
    assert!(!raw.exists());
    assert!(
        !current
            .preprocess_run_dir("RUN1", "kallistors")
            .join("trimmed.fastq")
            .exists()
    );
    assert!(report.is_file());
    assert!(
        db.verify_generation(OutputGroup::Preprocess, "RUN1")
            .unwrap()
    );
    assert!(db.verify_generation(OutputGroup::Quant, "RUN1").unwrap());
    run_ok(&["quant", "--root", root], None);
    assert_eq!(
        db.generation_head(OutputGroup::Preprocess, "RUN1")
            .unwrap()
            .unwrap(),
        preprocess
    );
    assert_eq!(
        db.generation_head(OutputGroup::Quant, "RUN1")
            .unwrap()
            .unwrap(),
        quant
    );
    run_ok(&["qc", "reevaluate", "--root", root], None);
    let before = db.get_preprocess_qc("RUN1").unwrap().unwrap();
    let mut lease = rnaa_core::jobs::JobLease::try_acquire(
        &db,
        rnaa_core::jobs::JobStage::Preprocess,
        Some("RUN1"),
        &[RunState::QuantDone],
    )
    .unwrap()
    .unwrap();
    let result = run_cmd(&["qc", "reevaluate", "--root", root], None);
    assert!(result.status.success());
    assert!(String::from_utf8_lossy(&result.stdout).contains("qc_busy_runs\t1"));
    assert_eq!(
        db.get_run("RUN1").unwrap().unwrap().state,
        RunState::PreprocessRunning
    );
    assert_eq!(
        db.get_preprocess_qc("RUN1").unwrap().unwrap().updated_at,
        before.updated_at
    );
    lease
        .database()
        .set_run_state("RUN1", RunState::QuantDone, None)
        .unwrap();
    lease
        .finish(rnaa_core::jobs::JobOutcome::Succeeded, None)
        .unwrap();
    drop(lease);
    let mut analysis = rnaa_core::jobs::JobLease::try_acquire(
        &db,
        rnaa_core::jobs::JobStage::Normalize,
        None,
        &[],
    )
    .unwrap()
    .unwrap();
    let result = run_cmd(&["qc", "reevaluate", "--root", root], None);
    assert!(!result.status.success());
    assert_eq!(
        db.get_preprocess_qc("RUN1").unwrap().unwrap().updated_at,
        before.updated_at
    );
    analysis
        .finish(rnaa_core::jobs::JobOutcome::Failed, Some("test finished"))
        .unwrap();
    drop(analysis);
    fs::write(&report, "damaged").unwrap();
    let result = run_cmd(&["qc", "reevaluate", "--root", root], None);
    assert!(!result.status.success());
    assert_eq!(
        db.get_preprocess_qc("RUN1").unwrap().unwrap().updated_at,
        before.updated_at
    );
    let result = run_cmd(&["quant", "--root", root], None);
    assert!(!result.status.success());
    assert_eq!(
        db.get_run("RUN1").unwrap().unwrap().state,
        RunState::QuantDone
    );
    assert_eq!(
        db.generation_head(OutputGroup::Quant, "RUN1")
            .unwrap()
            .unwrap(),
        quant
    );
}

#[test]
fn downloaded_and_preprocessed_generations_remain_verified_after_all_fastqs_are_pruned() {
    use rnaa_core::{RemoteFile, RemoteFileKind, generations::OutputGroup};
    use std::{
        io::{BufRead, BufReader},
        net::TcpListener,
        thread,
    };
    let temp = TempDir::new().unwrap();
    let root = temp.path().to_str().unwrap();
    run_ok(&["init", "--root", root], None);
    let (paths, db, _) = setup_project(temp.path());
    let listener = TcpListener::bind("127.0.0.1:0").unwrap();
    let url = format!("http://{}/download.fastq", listener.local_addr().unwrap());
    let body = good_read().repeat(3);
    let mut run = db.get_run("RUN1").unwrap().unwrap();
    run.remote_files = vec![RemoteFile {
        url,
        basename: "download.fastq".into(),
        kind: RemoteFileKind::Fastq,
        bytes: Some(body.len() as u64),
        md5: None,
    }];
    db.upsert_run(&run).unwrap();
    db.set_run_state("RUN1", RunState::Resolved, None).unwrap();
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    config.download.retries = 0;
    config.save(&paths.config_path).unwrap();
    let server = thread::spawn(move || {
        let (mut stream, _) = listener.accept().unwrap();
        stream
            .set_read_timeout(Some(std::time::Duration::from_secs(5)))
            .unwrap();
        let mut reader = BufReader::new(&mut stream);
        loop {
            let mut line = String::new();
            assert!(reader.read_line(&mut line).unwrap() > 0);
            if line == "\r\n" {
                break;
            }
        }
        write!(stream,"HTTP/1.1 200 OK\r\nContent-Length: {}\r\nETag: \"reads-v1\"\r\nConnection: close\r\n\r\n",body.len()).unwrap();
        stream.write_all(body.as_bytes()).unwrap();
    });
    run_ok(&["download", "--root", root, "--concurrency", "1"], None);
    server.join().unwrap();
    let download = db
        .generation_head(OutputGroup::Download, "RUN1")
        .unwrap()
        .unwrap();
    let downloaded = paths.with_generation_heads(&db).unwrap();
    let raw = downloaded.raw_run_dir("RUN1").join("download.fastq");
    assert!(raw.is_file());
    run_ok(
        &[
            "quant",
            "--root",
            root,
            "--preprocess",
            "--fastq-retention",
            "none",
            "--worker-budget",
            "1",
        ],
        None,
    );
    assert!(!raw.exists());
    for group in [
        OutputGroup::Download,
        OutputGroup::Preprocess,
        OutputGroup::Quant,
    ] {
        assert!(db.verify_generation(group, "RUN1").unwrap());
    }
    assert!(downloaded.manifest_path("download", "RUN1").is_file());
    let quant = db
        .generation_head(OutputGroup::Quant, "RUN1")
        .unwrap()
        .unwrap();
    // The HTTP server is gone: retention evidence must prevent a false redownload.
    run_ok(&["download", "--root", root, "--concurrency", "1"], None);
    run_ok(&["quant", "--root", root], None);
    assert_eq!(
        db.get_run("RUN1").unwrap().unwrap().state,
        RunState::QuantDone
    );
    assert_eq!(
        db.generation_head(OutputGroup::Download, "RUN1")
            .unwrap()
            .unwrap(),
        download
    );
    assert_eq!(
        db.generation_head(OutputGroup::Quant, "RUN1")
            .unwrap()
            .unwrap(),
        quant
    );
    assert_eq!(
        db.list_job_attempts(100)
            .unwrap()
            .iter()
            .filter(|attempt| attempt.stage == "download")
            .count(),
        1
    );
}
