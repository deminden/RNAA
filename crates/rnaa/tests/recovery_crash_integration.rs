//! Whole-command recovery after SIGKILL, with controlled lease expiry and a live peer.
use crate::support::catalog::{committed_history, eligibility, run_state};
use crate::support::commands::root_command;
use crate::support::project::save_config;
use crate::support::recovery_fixture as fixture;
use crate::support::worker::ObservedWorker;
use crate::support::worker::assert_no_reservations;
use fixture::head;
use rnaa_ingest::download;
use rnaa_storage::{
    Database, ProjectConfig, RunState,
    generations::OutputGroup,
    jobs::{JobLease, JobOutcome},
    resources::ResourcePool,
};
use std::{
    fs,
    sync::atomic::Ordering,
    time::{Duration, SystemTime, UNIX_EPOCH},
};

fn now_ms() -> i64 {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap()
        .as_millis()
        .try_into()
        .unwrap()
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
    let (temp, source, paths, db) = fixture::remote_project("none");
    let root = temp.path();
    let counts = head(&db, OutputGroup::Quant);
    let processed = head(&db, OutputGroup::Preprocess);
    let report = processed.preprocess_dir().join("fasterp.json");
    let seal = counts.payload_path.parent().unwrap().join("seal.json");
    let sealed = fs::read(&seal).unwrap();
    let abundance = counts
        .paths(&paths)
        .unwrap()
        .quant_run_dir("RUN1")
        .join("abundance.h5");
    let original_counts = fs::read(&abundance).unwrap();
    let original_fits = fits(&db);
    if report_only {
        crate::support::shared_analysis::make_writable(&report);
        fs::write(&report, "damaged report").unwrap();
    }
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    let pool_root = root.join("pool");
    config.resources = crate::support::worker::test_resources(&pool_root, 1, 512, 20);
    let original_backoff = std::mem::replace(&mut config.download.backoff_seconds, vec![30]);
    save_config(&paths, &db, &config);
    let pool = ResourcePool::open(&pool_root).unwrap();

    // This real owner remains alive throughout expiry/recovery of RUN1. It has
    // no old counts, so quant must neither download it nor wait for its completion.
    let mut peer = db.get_run("RUN1").unwrap().unwrap();
    peer.run_accession = "RUN2".into();
    peer.sample_accession = Some("BIO2".into());
    peer.remote_files.clear();
    peer.state = RunState::Resolved;
    db.upsert_run(&peer).unwrap();
    let mut live = JobLease::try_acquire(
        &db,
        rnaa_storage::jobs::JobStage::Download,
        Some("RUN2"),
        &[RunState::Resolved],
    )
    .unwrap()
    .unwrap();

    let args = if report_only {
        vec!["quant"]
    } else {
        vec!["quant", "--single-fragment-length", "180"]
    };
    source.truncate_next_body();
    let mut first = ObservedWorker::start(
        root,
        "killed",
        root_command(root).args(&args),
        &[&["HTTP transfer retry:", &source.url]],
    );
    first.wait(Duration::from_secs(15), "saving the partial HTTP body");
    first.process.terminate();
    config.download.backoff_seconds = original_backoff;
    save_config(&paths, &db, &config);
    let run = db.get_run("RUN1").unwrap().unwrap();
    let digest = download::source_request_digest(&run, config.download.prefer).unwrap();
    let part = paths
        .download_transfer_dir("RUN1", &digest)
        .join("raw")
        .join("RUN1.fastq")
        .join("RUN1.fastq")
        .with_added_extension("part");
    let checkpoint = part.with_added_extension("rnaa-resume.json");
    let attempt = db
        .list_job_attempts(30)
        .unwrap()
        .into_iter()
        .find(|job| {
            job.stage.as_str() == "download" && job.run_accession.as_deref() == Some("RUN1")
        })
        .unwrap();
    assert_eq!(attempt.state, "RUNNING");
    assert_eq!(attempt.lease_expires_ms - attempt.heartbeat_ms, 45_000);
    assert!(attempt.lease_expires_ms > now_ms());
    let saved: serde_json::Value = crate::support::tables::read_json(&checkpoint);
    let partial_bytes = fs::metadata(&part).unwrap().len();
    assert_eq!(saved["committed_bytes"].as_u64().unwrap(), partial_bytes);
    assert_eq!(partial_bytes, fixture::reads().len() as u64 / 2);
    assert_no_reservations(&pool);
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
        crate::support::quant::record_raw(&db, "RUN3", &raw);
    }
    let gets = source.get_count();
    // The CLI must see the original owner before the test advances its lease.
    let mut restarted =
        fixture::spawn_recovery(root, "restarted", &args, Some(&attempt.attempt_id));
    if with_ready_peer {
        rnaa_runtime::test_wait::until(
            Duration::from_secs(25),
            "independent ready run finishing before the old lease expires",
            || {
                restarted
                    .process
                    .assert_running("dependency wait ended before the independent run");
                run_state(&db, "RUN3") == RunState::QuantDone
            },
        );
    }
    assert!(now_ms() < attempt.lease_expires_ms);
    assert_eq!(source.get_count(), gets, "unexpired lease was stolen");
    live.database().check_job().unwrap();
    crate::support::catalog::recover_dead_attempt(&db, &attempt.attempt_id);

    let status = restarted.finish(Duration::from_secs(25));
    assert_eq!(run_state(&db, "RUN2"), RunState::Downloading);
    live.database().check_job().unwrap();
    assert_eq!(fs::read(&seal).unwrap(), sealed);
    assert_eq!(fs::read(&abundance).unwrap(), original_counts);
    assert_no_reservations(&pool);
    if retry != Retry::Succeed {
        assert!(
            !status.success(),
            "failed/cancelled recovery reported success\n{}\n{:#?}",
            restarted.diagnostics(),
            db.list_job_attempts(30).unwrap(),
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
            source.get_count(),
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
                        && job.stage.as_str() == "download"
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
        restarted.diagnostics(),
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
            job.stage.as_str() == "download"
                && job.run_accession.as_deref() == Some("RUN1")
                && job.attempt_id != attempt.attempt_id
        })
        .unwrap();
    assert!(replacement.fencing_token > attempt.fencing_token);
    let events = db.list_events(200).unwrap();
    let event_id = |message, id| {
        events
            .iter()
            .find(|event| event.message == message && event.context["attempt_id"] == id)
            .unwrap()
            .id
    };
    assert!(
        event_id("expired worker recovered", attempt.attempt_id.as_str())
            < event_id("job claimed", replacement.attempt_id.as_str())
    );
    assert_eq!(source.get_count(), gets + 1);
    assert_eq!(run_state(&db, "RUN1"), RunState::QuantDone);
    assert_eq!(run_state(&db, "RUN2"), RunState::Downloading);
    live.database().check_job().unwrap();
    assert!(db.verify_generation_head(&counts).unwrap());
    assert_eq!(fs::read(&seal).unwrap(), sealed);
    assert_eq!(fs::read(&abundance).unwrap(), original_counts);
    assert!(eligibility(&db, "RUN1").descriptor.eligible());
    let history = committed_history(&db, OutputGroup::Quant, "RUN1");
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
        .quant_run_dir("RUN1")
        .join("run_info.json");
    let info: serde_json::Value = crate::support::tables::read_json(info);
    assert_eq!(info["n_processed"], 32);
    assert!(db.verify_generation(OutputGroup::Quant, "RUN1").unwrap());
    assert_no_reservations(&pool);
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
