//! Whole-command recovery after SIGKILL, with real lease expiry and a live peer.
#[path = "support/commands.rs"]
mod commands;
#[path = "support/recovery_fixture.rs"]
mod fixture;
use fixture::{Source, head, setup};
use rnaa_core::{
    ArtifactKind, ArtifactRecord, Database, ProjectConfig, RunState,
    generations::OutputGroup,
    jobs::{JobLease, JobOutcome},
    resources::ResourcePool,
    util::{compute_sha256, now_rfc3339},
};
use rnaa_stages::download::ReqwestDownloader;
use std::{
    fs,
    path::Path,
    process::{Child, Command, Stdio},
    sync::atomic::Ordering,
    thread,
    time::{Duration, Instant, SystemTime, UNIX_EPOCH},
};

struct Worker(Child);
impl Worker {
    fn spawn(root: &Path, name: &str, args: &[&str]) -> Self {
        Self(
            Command::new(env!("CARGO_BIN_EXE_rnaa"))
                .arg("--root")
                .arg(root)
                .args(args)
                .stdout(Stdio::null())
                .stderr(fs::File::create(root.join(format!("{name}.stderr"))).unwrap())
                .spawn()
                .unwrap(),
        )
    }
}
impl Drop for Worker {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}
fn now_ms() -> i64 {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap()
        .as_millis()
        .try_into()
        .unwrap()
}
fn get_count(source: &Source) -> usize {
    source
        .request_lines
        .lock()
        .unwrap()
        .iter()
        .filter(|line| line.starts_with("GET "))
        .count()
}
fn fits(db: &Database) -> usize {
    db.list_events(200)
        .unwrap()
        .iter()
        .filter(|event| {
            event.run_accession.as_deref() == Some("RUN1")
                && event.message == "quantification started"
        })
        .count()
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Retry {
    Succeed,
    FailTransfer,
    Cancel,
}
fn kill_and_recover(report_only: bool, retry: Retry) {
    let source = Source::new();
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let (paths, db) = setup(root, Some(&source), "none");
    let counts = head(&db, OutputGroup::Quant);
    let processed = head(&db, OutputGroup::Preprocess);
    let report = processed
        .paths(&paths)
        .unwrap()
        .preprocess_run_dir("RUN1", "kallistors")
        .join("fasterp.json");
    let seal = counts.payload_path.parent().unwrap().join("seal.json");
    let sealed = fs::read(&seal).unwrap();
    let abundance = counts
        .paths(&paths)
        .unwrap()
        .quant_run_dir("RUN1", "kallistors")
        .join("abundance.tsv");
    let original_counts = fs::read(&abundance).unwrap();
    let original_fits = fits(&db);
    if report_only {
        fs::write(&report, "damaged report").unwrap();
    }
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    let pool_root = root.join("pool");
    config.resources.pool_root = pool_root.display().to_string();
    config.resources.memory_mb = 512;
    config.resources.cpu_threads = 1;
    config.resources.disk_headroom_mb = 0;
    config.resources.wait_seconds = 20;
    config.save(&paths.config_path).unwrap();
    db.set_project_config(&config).unwrap();
    let pool = ResourcePool::open(&pool_root).unwrap();

    // This real owner remains alive throughout expiry/recovery of RUN1. It has
    // no old counts, so quant must neither download it nor wait for its completion.
    let mut peer = db.get_run("RUN1").unwrap().unwrap();
    peer.run_accession = "RUN2".into();
    peer.sample_accession = Some("BIO2".into());
    peer.remote_files.clear();
    peer.state = RunState::Resolved;
    db.upsert_run(&peer).unwrap();
    let mut live = JobLease::try_acquire(&db, "download", Some("RUN2"), &[RunState::Resolved])
        .unwrap()
        .unwrap();

    source.pause_body.store(true, Ordering::SeqCst);
    let args = if report_only {
        vec!["quant"]
    } else {
        vec!["quant", "--single-fragment-length", "180"]
    };
    let mut first = Worker::spawn(root, "killed", &args);
    let run = db.get_run("RUN1").unwrap().unwrap();
    let digest = ReqwestDownloader
        .source_request_digest(&run, config.download.prefer)
        .unwrap();
    let part = paths
        .for_download_transfer("RUN1", &digest)
        .raw_run_dir("RUN1")
        .join("RUN1.fastq")
        .join("RUN1.fastq")
        .with_added_extension("part");
    let checkpoint = part.with_added_extension("rnaa-resume.json");
    let start = Instant::now();
    loop {
        if source.body_prefixes.load(Ordering::SeqCst) > 0
            && fs::metadata(&part).is_ok_and(|metadata| metadata.len() > 0)
            && checkpoint.exists()
        {
            break;
        }
        assert!(
            start.elapsed() < Duration::from_secs(20),
            "no partial download"
        );
        assert!(first.0.try_wait().unwrap().is_none());
        thread::sleep(Duration::from_millis(10));
    }
    first.0.kill().unwrap();
    first.0.wait().unwrap();
    source.pause_body.store(false, Ordering::SeqCst);
    let attempt = db
        .list_job_attempts(30)
        .unwrap()
        .into_iter()
        .find(|job| job.stage == "download" && job.run_accession.as_deref() == Some("RUN1"))
        .unwrap();
    assert_eq!(attempt.state, "RUNNING");
    assert!(attempt.lease_expires_ms > now_ms());
    let saved: serde_json::Value = serde_json::from_slice(&fs::read(&checkpoint).unwrap()).unwrap();
    // Scheduling can checkpoint this small prefix before the kill. Either way
    // it is incomplete; the standalone HTTP test covers an 8 MiB durable prefix.
    let partial_bytes = fs::metadata(&part).unwrap().len();
    assert!(saved["committed_bytes"].as_u64().unwrap() <= partial_bytes);
    assert!(partial_bytes < fixture::reads().len() as u64);
    assert!(pool.snapshot().unwrap().reservations.is_empty());
    assert_eq!(head(&db, OutputGroup::Quant), counts);
    assert_eq!(fs::read(&seal).unwrap(), sealed);
    assert_eq!(fs::read(&abundance).unwrap(), original_counts);

    if retry == Retry::FailTransfer {
        source.failed.store(true, Ordering::SeqCst);
    } else if retry == Retry::Cancel {
        assert!(db.cancel_job(&attempt.attempt_id).unwrap());
    }
    let with_ready_peer = !report_only && retry == Retry::Succeed;
    if with_ready_peer {
        let mut ready = db.get_run("RUN1").unwrap().unwrap();
        ready.run_accession = "RUN3".into();
        ready.sample_accession = Some("BIO3".into());
        ready.remote_files.clear();
        ready.state = RunState::Verified;
        db.upsert_run(&ready).unwrap();
        let raw = paths.raw_run_dir("RUN3").join("RUN3.fastq");
        fs::create_dir_all(raw.parent().unwrap()).unwrap();
        fs::write(&raw, fixture::reads()).unwrap();
        db.record_artifact(&ArtifactRecord {
            project_id: db.project_id().into(),
            run_accession: Some("RUN3".into()),
            kind: ArtifactKind::FastqSingle,
            path: raw.display().to_string(),
            blob_id: None,
            shared_path: None,
            checksum_type: "sha256".into(),
            checksum: compute_sha256(&raw).unwrap(),
            bytes: fixture::reads().len() as u64,
            created_at: now_rfc3339(),
        })
        .unwrap();
    }
    let mut ready_peer_completed_before_expiry = !with_ready_peer;
    let gets = get_count(&source);
    // No repeated fragment argument: the first command's validated policy is
    // durable even though its recovery producer was killed.
    let mut restarted = Worker::spawn(root, "restarted", &["quant"]);
    let deadline = Instant::now() + Duration::from_secs(80);
    let status = loop {
        if let Some(status) = restarted.0.try_wait().unwrap() {
            break status;
        }
        assert!(
            Instant::now() < deadline,
            "restarted quant did not terminate"
        );
        if with_ready_peer
            && db.get_run("RUN3").unwrap().unwrap().state == RunState::QuantDone
            && now_ms() < attempt.lease_expires_ms
        {
            ready_peer_completed_before_expiry = true;
        }
        let current_gets = get_count(&source);
        if now_ms() < attempt.lease_expires_ms {
            assert_eq!(current_gets, gets, "unexpired lease was stolen");
        }
        live.database().check_job().unwrap();
        thread::sleep(Duration::from_millis(20));
    };
    assert!(
        ready_peer_completed_before_expiry,
        "dependency waiting stalled ready work"
    );
    assert_eq!(
        db.get_run("RUN2").unwrap().unwrap().state,
        RunState::Downloading
    );
    live.database().check_job().unwrap();
    assert_eq!(fs::read(&seal).unwrap(), sealed);
    assert_eq!(fs::read(&abundance).unwrap(), original_counts);
    assert!(pool.snapshot().unwrap().reservations.is_empty());
    if retry != Retry::Succeed {
        assert!(
            !status.success(),
            "failed/cancelled recovery reported success"
        );
        assert_eq!(head(&db, OutputGroup::Quant), counts);
        assert_eq!(head(&db, OutputGroup::Preprocess), processed);
        assert!(db.verify_generation_head(&counts).unwrap());
        assert_eq!(fits(&db), original_fits);
        let jobs = db.list_job_attempts(30).unwrap();
        let old = jobs
            .iter()
            .find(|job| job.attempt_id == attempt.attempt_id)
            .unwrap();
        assert_eq!(
            old.state,
            if retry == Retry::Cancel {
                "CANCELLED"
            } else {
                "INTERRUPTED"
            }
        );
        assert_eq!(
            get_count(&source),
            gets + if retry == Retry::FailTransfer {
                config.download.retries as usize + 1
            } else {
                0
            }
        );
        assert!(
            !jobs
                .iter()
                .any(|job| job.run_accession.as_deref() == Some("RUN1") && job.state == "RUNNING")
        );
        assert_eq!(
            jobs.iter()
                .filter(|job| {
                    job.run_accession.as_deref() == Some("RUN1")
                        && job.stage == "download"
                        && job.fencing_token > attempt.fencing_token
                })
                .count(),
            usize::from(retry == Retry::FailTransfer)
        );
        live.finish(JobOutcome::Failed, Some("fixture complete"))
            .unwrap();
        return;
    }
    assert!(
        status.success(),
        "{}\n{:#?}",
        fs::read_to_string(root.join("restarted.stderr")).unwrap(),
        db.list_job_attempts(30).unwrap(),
    );
    let attempts = db.list_job_attempts(30).unwrap();
    assert_eq!(
        attempts
            .iter()
            .find(|job| job.attempt_id == attempt.attempt_id)
            .unwrap()
            .state,
        "INTERRUPTED"
    );
    let replacement = attempts
        .iter()
        .find(|job| {
            job.stage == "download"
                && job.run_accession.as_deref() == Some("RUN1")
                && job.attempt_id != attempt.attempt_id
        })
        .unwrap();
    assert!(replacement.heartbeat_ms >= attempt.lease_expires_ms);
    assert_eq!(get_count(&source), gets + 1);
    assert_eq!(
        db.get_run("RUN1").unwrap().unwrap().state,
        RunState::QuantDone
    );
    assert_eq!(
        db.get_run("RUN2").unwrap().unwrap().state,
        RunState::Downloading
    );
    live.database().check_job().unwrap();
    assert!(db.verify_generation_head(&counts).unwrap());
    assert_eq!(fs::read(&seal).unwrap(), sealed);
    assert_eq!(fs::read(&abundance).unwrap(), original_counts);
    assert!(
        db.eligibility("RUN1")
            .unwrap()
            .unwrap()
            .descriptor
            .eligible()
    );
    let history = db
        .committed_generation_history(OutputGroup::Quant, "RUN1")
        .unwrap();
    if report_only {
        assert_eq!(head(&db, OutputGroup::Quant), counts);
        assert_eq!(history.len(), 1);
        assert_eq!(fits(&db), original_fits);
        assert_ne!(head(&db, OutputGroup::Preprocess), processed);
        assert_eq!(fs::read_to_string(report).unwrap(), "damaged report");
    } else {
        assert_ne!(head(&db, OutputGroup::Quant), counts);
        assert_eq!(history.len(), 2);
        assert_eq!(fits(&db), original_fits + 1);
    }
    let info = head(&db, OutputGroup::Quant)
        .paths(&paths)
        .unwrap()
        .quant_run_dir("RUN1", "kallistors")
        .join("run_info.json");
    let info: serde_json::Value = serde_json::from_slice(&fs::read(info).unwrap()).unwrap();
    assert_eq!(info["n_processed"], 32);
    assert!(db.verify_generation(OutputGroup::Quant, "RUN1").unwrap());
    assert!(pool.snapshot().unwrap().reservations.is_empty());
    live.finish(JobOutcome::Failed, Some("fixture complete"))
        .unwrap();
}

#[test]
fn killed_count_input_recovery_restarts_in_one_command_without_stealing_live_peer() {
    kill_and_recover(false, Retry::Succeed);
}
#[test]
fn killed_qc_input_recovery_restarts_without_refitting_valid_counts() {
    kill_and_recover(true, Retry::Succeed);
}

#[test]
fn restarted_recovery_stops_after_transfer_failure_and_preserves_prior_counts() {
    kill_and_recover(false, Retry::FailTransfer);
}
#[test]
fn restarted_recovery_does_not_retry_a_cancelled_producer() {
    kill_and_recover(false, Retry::Cancel);
}
