//! Metadata source selection follows the same real owner/lease contract as decoding.
use super::*;
use super::{
    aliases::{alias, small_budget},
    worker::{Worker, wait},
};
use rnaa_core::resources::{
    ExecutionResources, ReservationOwner, ResourceRequest, ResourceReservation,
};

fn fixture() -> Fixture {
    let f = Fixture::new(false);
    f.configure(|config| config.quant.fastq_retention = FastqRetention::None);
    f.quant();
    alias(&f, false);
    small_budget(&f);
    f.configure(|config| config.resources.wait_seconds = 60);
    f
}

fn hold_metadata(f: &Fixture) -> ResourceReservation {
    let config = ProjectConfig::load(&f.paths.config_path).unwrap();
    let resources = ExecutionResources::open(
        &config.resources,
        ReservationOwner {
            project_root: f.root().into(),
            attempt_id: "source-selection-boundary".into(),
            stage: "test-metadata-gate".into(),
            run_accession: None,
        },
    )
    .unwrap();
    // Scalar/source inspection can fit in the remaining 512 MiB; the complete
    // publication metadata envelope cannot. No archive decoding is involved.
    resources
        .reserve(
            "hold",
            ResourceRequest {
                memory_bytes: 1536 * 1024 * 1024,
                ..Default::default()
            },
            &|| Ok(()),
        )
        .unwrap()
}

fn wait_owner(f: &Fixture) -> rnaa_core::jobs::JobAttempt {
    wait(
        || {
            f.db.latest_run_job("RUN1")
                .unwrap()
                .is_some_and(|job| job.stage == "extract_source" && job.state == "RUNNING")
        },
        30,
    );
    f.db.latest_run_job("RUN1").unwrap().unwrap()
}

fn wait_metadata(worker: &Worker) {
    wait(
        || {
            fs::read_to_string(&worker.trace)
                .unwrap_or_default()
                .lines()
                .any(|line| {
                    line.contains("waiting for shared resource capacity")
                        && line.contains("extract_source")
                })
        },
        30,
    );
}

#[test]
fn a_cancelled_source_selection_is_not_retried_by_its_owner_or_an_observing_command() {
    let f = fixture();
    let count = f.head(OutputGroup::Quant);
    let extract = f.head(OutputGroup::Extract);
    let hold = hold_metadata(&f);
    let mut first = Worker::spawn(&f, "source-owner");
    let attempt = wait_owner(&f);
    wait_metadata(&first);
    let mut second = Worker::spawn(&f, "source-follower");
    wait(
        || {
            f.db.list_events(100).unwrap().iter().any(|event| {
                event.message == "waiting for existing extraction owner"
                    && event.context["attempt_id"] == attempt.attempt_id
            })
        },
        30,
    );
    assert!(f.db.cancel_job(&attempt.attempt_id).unwrap());
    drop(hold);
    first.finish(false);
    second.finish(false);
    assert_eq!(f.head(OutputGroup::Quant), count);
    assert_eq!(f.head(OutputGroup::Extract), extract);
    let jobs = f.db.list_job_attempts(100).unwrap();
    assert_eq!(
        jobs.iter()
            .filter(|job| job.stage == "extract_source")
            .count(),
        1
    );
    assert_eq!(jobs.iter().filter(|job| job.stage == "extract").count(), 1);
    assert_eq!(
        f.db.job_attempt(&attempt.attempt_id)
            .unwrap()
            .unwrap()
            .state,
        "CANCELLED"
    );
    assert!(
        f.db.generation_input_binding(OutputGroup::Extract, "RUN1")
            .unwrap()
            .is_none()
    );
}

#[test]
fn a_killed_source_selector_recovers_after_the_real_lease_while_ready_work_completes() {
    let f = fixture();
    let count = f.head(OutputGroup::Quant);
    let extract = f.head(OutputGroup::Extract);
    let hold = hold_metadata(&f);
    let mut first = Worker::spawn(&f, "killed-source-owner");
    let attempt = wait_owner(&f);
    wait_metadata(&first);
    assert_eq!(attempt.lease_expires_ms - attempt.heartbeat_ms, 45000);
    first.child.kill().unwrap();
    first.child.wait().unwrap();
    drop(hold);
    f.add_ready_fastq();
    let mut restarted = Worker::spawn(&f, "restarted-source-owner");
    wait(
        || f.db.get_run("READY").unwrap().unwrap().state == RunState::QuantDone,
        30,
    );
    assert!(restarted.child.try_wait().unwrap().is_none());
    assert_eq!(
        f.db.job_attempt(&attempt.attempt_id)
            .unwrap()
            .unwrap()
            .state,
        "RUNNING"
    );
    assert!(
        f.db.generation_input_binding(OutputGroup::Extract, "RUN1")
            .unwrap()
            .is_none()
    );
    restarted.finish(true);
    assert_eq!(f.head(OutputGroup::Quant), count);
    assert_eq!(f.head(OutputGroup::Extract), extract);
    assert_eq!(
        f.db.job_attempt(&attempt.attempt_id)
            .unwrap()
            .unwrap()
            .state,
        "INTERRUPTED"
    );
    let jobs = f.db.list_job_attempts(100).unwrap();
    assert_eq!(
        jobs.iter()
            .filter(|job| job.stage == "extract_source")
            .count(),
        2
    );
    assert_eq!(jobs.iter().filter(|job| job.stage == "extract").count(), 1);
    assert!(
        f.db.generation_input_binding(OutputGroup::Extract, "RUN1")
            .unwrap()
            .is_some()
    );
    assert!(f.db.verify_generation_head(&count).unwrap());
}

#[test]
fn source_selection_rechecks_layout_and_tool_policy_after_waiting_for_metadata() {
    for change_layout in [false, true] {
        let f = fixture();
        let count = f.head(OutputGroup::Quant);
        let extract = f.head(OutputGroup::Extract);
        let hold = hold_metadata(&f);
        let mut worker = Worker::spawn(&f, "changed-source-policy");
        let attempt = wait_owner(&f);
        wait_metadata(&worker);
        if change_layout {
            let mut run = f.db.get_run("RUN1").unwrap().unwrap();
            run.library_layout = LibraryLayout::Paired;
            f.db.upsert_run(&run).unwrap();
        } else {
            f.configure(|config| {
                config.extract.executable = f.root().join("changed-tool").display().to_string()
            });
        }
        drop(hold);
        worker.finish(false);
        assert_eq!(f.head(OutputGroup::Quant), count);
        assert_eq!(f.head(OutputGroup::Extract), extract);
        assert_eq!(
            f.db.job_attempt(&attempt.attempt_id)
                .unwrap()
                .unwrap()
                .state,
            "FAILED"
        );
        assert!(
            f.db.generation_input_binding(OutputGroup::Extract, "RUN1")
                .unwrap()
                .is_none()
        );
        assert!(f.db.verify_generation_head(&count).unwrap());
    }
}
