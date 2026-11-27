//! Shared CLI process ownership and controlled SRA waits.
use super::*;
use crate::support::worker::ObservedWorker;
use std::time::Duration;

pub(super) fn spawn(f: &Fixture, label: &str, fragments: &[&str]) -> ObservedWorker {
    ObservedWorker::start(
        f.root(),
        label,
        commands::root_command(f.root())
            .arg("quant")
            .env("RUST_LOG", "info,rnaa::ingest::scheduler::sources=debug"),
        &[fragments],
    )
}

pub(super) fn follow(f: &Fixture, label: &str, attempt_id: &str) -> ObservedWorker {
    let worker = spawn(
        f,
        label,
        &["waiting for existing extraction owner", attempt_id],
    );
    worker.wait(Duration::from_secs(30), "observing the extraction owner");
    worker
}

pub(super) fn follow_while_ready_work_finishes(
    f: &Fixture,
    label: &str,
    attempt: &JobAttempt,
) -> ObservedWorker {
    f.add_ready_fastq();
    let mut worker = follow(f, label, &attempt.attempt_id);
    wait(|| run_state(&f.db, "READY") == RunState::QuantDone, 30);
    assert!(worker.process.0.try_wait().unwrap().is_none());
    worker
}

#[track_caller]
pub(super) fn finish(worker: &mut ObservedWorker, ok: bool) {
    worker.assert_status(Duration::from_secs(100), ok);
}

pub(super) fn wait(ready: impl FnMut() -> bool, seconds: u64) {
    rnaa_runtime::test_wait::until(
        Duration::from_secs(seconds),
        "controlled SRA boundary",
        ready,
    );
}

pub(super) fn quote(path: &Path) -> String {
    format!("'{}'", path.display().to_string().replace('\'', "'\\''"))
}
