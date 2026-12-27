//! Actual command ownership, cancellation and continuation at lease expiry.
use super::worker::{finish, follow, follow_while_ready_work_finishes, spawn, wait};
use super::*;
use crate::support::{catalog::run_state, worker::ObservedWorker};
use rnaa_storage::resources::{
    ExecutionResources, ReservationOwner, ResourceRequest, ResourceReservation,
};
use std::time::Duration;

/// Leave memory that is enough for every check but not for decoding.
fn hold_memory(
    pool: &rnaa_storage::resources::ResourceConfig,
) -> (ExecutionResources, ResourceReservation) {
    let owner = ReservationOwner::new("/", "test-gate", "controlled-contention", None);
    let resources = ExecutionResources::open(pool, owner).unwrap();
    let request = ResourceRequest::compute(0, resources.limits().memory_bytes - (100 << 20));
    let held = resources
        .reserve("hold", request, &rnaa_storage::Fence::never())
        .unwrap();
    (resources, held)
}

fn spawn_waiting(f: &Fixture, label: &str) -> ObservedWorker {
    let waiting = &["waiting for shared resource bundle", "extract.execution"];
    spawn(f, label, waiting)
}

/// A command that owns the extraction and waits for memory.
fn waiting_owner(f: &Fixture, label: &str) -> (ObservedWorker, JobAttempt, ResourceReservation) {
    f.configure(|config| config.resources.wait_seconds = 60);
    success(f.root(), &["refs", "prepare"]);
    let config = ProjectConfig::load(&f.paths.config_path).unwrap();
    let (_, held) = hold_memory(&config.resources);
    let worker = spawn_waiting(f, label);
    worker.wait(Duration::from_secs(30), "extraction bundle admission");
    let attempt = f.db.latest_run_job("RUN1").unwrap().unwrap();
    assert_eq!(attempt.stage.as_str(), "extract");
    (worker, attempt, held)
}

#[test]
fn killed_extraction_resumes_at_lease_expiry_while_an_independent_run_finishes() {
    let f = Fixture::new(false);
    let (mut first, attempt, held) = waiting_owner(&f, "first-owner");
    assert_eq!(attempt.lease_expires_ms - attempt.heartbeat_ms, 45000);
    first.process.terminate();
    drop(held);
    let pool = rnaa_storage::resources::ResourcePool::open(Path::new(
        &ProjectConfig::load(&f.paths.config_path)
            .unwrap()
            .resources
            .pool_root,
    ))
    .unwrap();
    wait(|| pool.snapshot().unwrap().reservations.is_empty(), 5);
    let mut second = follow_while_ready_work_finishes(&f, "restarted-owner", &attempt);
    assert_eq!(f.attempts(JobStage::Extract).len(), 1);
    assert_no_generation(&f.db, OutputGroup::Extract, "RUN1");
    crate::support::catalog::recover_dead_attempt(&f.db, &attempt.attempt_id);
    finish(&mut second, true);
    let attempts = f.attempts(JobStage::Extract);
    assert_eq!(attempts.len(), 2);
    assert_eq!(attempts[0].state, "SUCCEEDED");
    assert_eq!(attempts[1].state, "INTERRUPTED");
    assert_eq!(run_state(&f.db, "RUN1"), RunState::QuantDone);
    assert_verified_heads(&f.db, &[&f.head(OutputGroup::Quant)]);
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
    assert!(report.entries.is_empty());
}

#[test]
fn another_command_does_not_retry_a_live_extraction_that_is_cancelled() {
    let f = Fixture::new(false);
    let (mut first, attempt, _held) = waiting_owner(&f, "cancelled-owner");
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
fn source_layout_or_policy_changes_during_extraction_cannot_publish_stale_reads() {
    for change_layout in [false, true] {
        let f = Fixture::new_with_config(false, |config| {
            config.quant.fastq_retention = FastqRetention::None;
        });
        let [counts, extraction] = f.quantify_and_read_heads();
        // Another model needs the pruned reads again.
        f.configure(|config| config.quant.single_fragment_length = 180.0);
        let (mut worker, _, held) = waiting_owner(&f, "changed-source");
        f.change_source_policy(change_layout);
        drop(held);
        finish(&mut worker, false);
        f.assert_quant_sources(&counts, &extraction);
        assert!(f.db.verify_generation_head(&counts).unwrap());
    }
}

#[test]
fn three_processes_wait_without_retained_metadata_then_share_one_extraction_envelope() {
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
    let (resources, gate) = hold_memory(&config.resources);
    let mut workers: Vec<_> = fixtures
        .iter()
        .map(|f| spawn_waiting(f, "contention"))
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
    assert_eq!(waiting.cpu_threads, 0);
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
