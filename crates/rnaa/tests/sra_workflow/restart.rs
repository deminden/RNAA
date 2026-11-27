//! Actual command ownership, cancellation and continuation at lease expiry.
use super::worker::{finish, follow, follow_while_ready_work_finishes, quote, spawn, wait};
use super::*;
use crate::support::catalog::run_state;
use std::{
    fs::OpenOptions, io::Write, os::unix::fs::OpenOptionsExt, path::PathBuf, process::Command,
    time::Duration,
};

struct NativeDecodeGate {
    marker: PathBuf,
    fifo: PathBuf,
    retry: PathBuf,
}

impl NativeDecodeGate {
    fn install(f: &Fixture) -> Self {
        f.configure(|config| {
            config.extract.timeout_seconds = 90;
            config.resources.cpu_threads = 4;
            config.resources.wait_seconds = 10;
        });
        let gate = Self {
            marker: f.root().join("native-started"),
            fifo: f.root().join("resume-native"),
            retry: f.root().join("allow-native-retry"),
        };
        assert!(
            Command::new("mkfifo")
                .arg(&gate.fifo)
                .status()
                .unwrap()
                .success(),
            "could not create extraction fixture FIFO"
        );
        let tool = fs::read_to_string(f.tool()).unwrap();
        let original = r#"dump) for last do :; done; /bin/cat "$last";;"#;
        assert!(tool.contains(original));
        let script = tool.replace(
            original,
            &format!(
                r#"dump) for last do :; done
                if [ -e {} ]; then
                    /bin/cat "$last"
                else
                    /usr/bin/head -n 4 "$last"
                    printf started > {}
                    IFS= read -r resume < {} || exit 1
                    /usr/bin/tail -n +5 "$last"
                fi;;"#,
                quote(&gate.retry),
                quote(&gate.marker),
                quote(&gate.fifo),
            ),
        );
        fs::write(f.tool(), script).unwrap();
        gate
    }

    fn wait_started(&self) {
        wait(|| self.marker.exists(), 30);
    }

    fn allow_retry(&self) {
        fs::write(&self.retry, b"allow complete retry").unwrap();
    }

    fn resume(&self) {
        let mut writer = None;
        wait(
            || match OpenOptions::new()
                .write(true)
                .custom_flags(libc::O_NONBLOCK)
                .open(&self.fifo)
            {
                Ok(file) => {
                    writer = Some(file);
                    true
                }
                Err(error) if error.raw_os_error() == Some(libc::ENXIO) => false,
                Err(error) => panic!("could not release extraction fixture: {error}"),
            },
            5,
        );
        writer.unwrap().write_all(b"finish input\n").unwrap();
    }
}

#[test]
fn killed_extraction_resumes_at_lease_expiry_while_an_independent_run_finishes() {
    let f = Fixture::new(false);
    let gate = NativeDecodeGate::install(&f);
    let mut first = spawn(&f, "first-owner", &[]);
    gate.wait_started();
    let attempt = f.db.latest_run_job("RUN1").unwrap().unwrap();
    assert_eq!(attempt.stage.as_str(), "extract");
    assert_eq!(attempt.lease_expires_ms - attempt.heartbeat_ms, 45000);
    first.process.terminate();
    let pool = rnaa_storage::resources::ResourcePool::open(Path::new(
        &ProjectConfig::load(&f.paths.config_path)
            .unwrap()
            .resources
            .pool_root,
    ))
    .unwrap();
    wait(|| pool.snapshot().unwrap().reservations.is_empty(), 5);
    gate.allow_retry();
    let mut second = follow_while_ready_work_finishes(&f, "restarted-owner", &attempt);
    assert_eq!(f.attempts(JobStage::Extract).len(), 1);
    assert!(
        f.db.generation_head(OutputGroup::Extract, "RUN1")
            .unwrap()
            .is_none()
    );
    crate::support::catalog::recover_dead_attempt(&f.db, &attempt.attempt_id);
    finish(&mut second, true);
    let attempts = f.attempts(JobStage::Extract);
    assert_eq!(attempts.len(), 2);
    assert_eq!(attempts[0].state, "SUCCEEDED");
    assert_eq!(attempts[1].state, "INTERRUPTED");
    assert_eq!(run_state(&f.db, "RUN1"), RunState::QuantDone);
    assert!(
        f.db.verify_generation_head(&f.head(OutputGroup::Quant))
            .unwrap()
    );
    let mut report =
        f.db.unpublished_generation_gc(rnaa_storage::generations::GenerationGcOptions {
            apply: false,
            purge_expired: false,
            trash_days: 7,
        })
        .unwrap();
    wait(
        || {
            if report.busy {
                report = f
                    .db
                    .unpublished_generation_gc(rnaa_storage::generations::GenerationGcOptions {
                        apply: false,
                        purge_expired: false,
                        trash_days: 7,
                    })
                    .unwrap();
            }
            !report.busy
        },
        3,
    );
    assert!(report.errors.is_empty(), "{:?}", report.errors);
    assert_eq!(report.entries.len(), 1);
    assert_eq!(report.entries[0].state, "ABANDONED");
}

#[test]
fn another_command_does_not_retry_a_live_extraction_that_is_cancelled() {
    let f = Fixture::new(false);
    let gate = NativeDecodeGate::install(&f);
    let mut first = spawn(&f, "cancelled-owner", &[]);
    gate.wait_started();
    let attempt = f.db.latest_run_job("RUN1").unwrap().unwrap();
    let mut second = follow(&f, "observer", &attempt.attempt_id);
    assert!(f.db.cancel_job(&attempt.attempt_id).unwrap());
    finish(&mut first, false);
    finish(&mut second, false);
    assert_eq!(f.attempts(JobStage::Extract).len(), 1);
    assert_eq!(
        f.db.latest_run_job("RUN1").unwrap().unwrap().state,
        "CANCELLED"
    );
    assert!(
        f.db.generation_head(OutputGroup::Extract, "RUN1")
            .unwrap()
            .is_none()
    );
    assert!(
        f.db.generation_head(OutputGroup::Quant, "RUN1")
            .unwrap()
            .is_none()
    );
}

#[test]
fn source_layout_or_executable_policy_changes_during_decoding_cannot_publish_stale_reads() {
    for change_layout in [false, true] {
        let f = Fixture::new(false);
        f.quant();
        let counts = f.head(OutputGroup::Quant);
        let extraction = f.head(OutputGroup::Extract);
        let gate = NativeDecodeGate::install(&f);
        let mut worker = spawn(&f, "changed-source", &[]);
        gate.wait_started();
        f.change_source_policy(change_layout);
        gate.resume();
        finish(&mut worker, false);
        assert_eq!(f.head(OutputGroup::Quant), counts);
        assert_eq!(f.head(OutputGroup::Extract), extraction);
        assert!(f.db.verify_generation_head(&counts).unwrap());
    }
}

#[test]
fn three_processes_wait_without_retained_metadata_then_share_one_extraction_envelope() {
    use rnaa_storage::resources::{ExecutionResources, ReservationOwner, ResourceRequest};
    let shared = tempfile::tempdir().unwrap();
    let pool_path = shared.path().join("pool");
    let fixtures: Vec<_> = (0..3).map(|_| Fixture::new(false)).collect();
    for f in &fixtures {
        f.configure(|config| {
            config.resources.pool_root = pool_path.display().to_string();
            config.resources.wait_seconds = 60;
        });
        success(f.root(), &["refs", "prepare"]);
    }
    let config = ProjectConfig::load(&fixtures[0].paths.config_path).unwrap();
    let resources = ExecutionResources::open(
        &config.resources,
        ReservationOwner::new(shared.path(), "test-gate", "controlled-contention", None),
    )
    .unwrap();
    // Leave enough CPU for every inspection/cache miss, but prevent fresh
    // three-CPU execution. All three commands must reach the same bundle wait.
    let gate = resources
        .reserve(
            "hold",
            ResourceRequest::compute(1, 0),
            &rnaa_storage::Fence::never(),
        )
        .unwrap();
    let mut workers: Vec<_> = fixtures
        .iter()
        .map(|f| {
            spawn(
                f,
                "contention",
                &["waiting for shared resource bundle", "extract.execution"],
            )
        })
        .collect();
    for (worker, f) in workers.iter().zip(&fixtures) {
        worker.wait(Duration::from_secs(30), "extraction bundle admission");
        assert_eq!(run_state(&f.db, "RUN1"), RunState::ExtractRunning);
    }
    let waiting = resources.pool().snapshot().unwrap();
    assert_eq!(
        waiting.reservations.len(),
        1,
        "waiting commands retained claims: {waiting:?}"
    );
    assert_eq!(waiting.memory_bytes, 0);
    drop(gate);
    for worker in &mut workers {
        finish(worker, true);
    }
    for f in &fixtures {
        assert_eq!(run_state(&f.db, "RUN1"), RunState::QuantDone);
        assert!(
            f.db.verify_generation_head(&f.head(OutputGroup::Extract))
                .unwrap()
        );
        assert!(
            f.db.verify_generation_head(&f.head(OutputGroup::Quant))
                .unwrap()
        );
        assert_eq!(f.attempts(JobStage::Extract).len(), 1);
    }
    wait(
        || resources.pool().snapshot().unwrap().reservations.is_empty(),
        5,
    );
}
