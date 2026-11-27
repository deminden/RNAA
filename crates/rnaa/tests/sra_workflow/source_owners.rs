//! Metadata source selection follows the same real owner/lease contract as decoding.
use super::*;
use super::{
    aliases::{alias, small_budget},
    worker::{finish, follow, follow_while_ready_work_finishes, spawn},
};
use crate::support::worker::ObservedWorker;
use rnaa_storage::resources::{
    ExecutionResources, ReservationOwner, ResourceRequest, ResourceReservation,
};
use std::time::Duration;

fn fixture() -> Fixture {
    let f = Fixture::new(false);
    f.configure(|config| config.quant.fastq_retention = FastqRetention::None);
    f.quant();
    alias(&f, false);
    f.configure(small_budget);
    f.configure(|config| config.resources.wait_seconds = 60);
    f
}

fn hold_metadata(f: &Fixture) -> ResourceReservation {
    let config = ProjectConfig::load(&f.paths.config_path).unwrap();
    let resources = ExecutionResources::open(
        &config.resources,
        ReservationOwner::new(
            f.root(),
            "test-metadata-gate",
            "source-selection-boundary",
            None,
        ),
    )
    .unwrap();
    let metadata =
        f.db.extraction_metadata_plan("RUN1", None)
            .unwrap()
            .with_additional_metadata(64 * 1024)
            .unwrap()
            .with_config_file(&f.paths.config_path)
            .unwrap();
    // Grow a field the owned selection actually reads, after the initial
    // source observation. The new requirement must wait for the grant.
    let catalog = rusqlite::Connection::open(&f.paths.db_path).unwrap();
    catalog
        .execute_batch(
            "CREATE TRIGGER grow_source_metadata AFTER INSERT ON job_attempts
        WHEN NEW.stage='extract_source' AND NEW.run_accession='RUN1'
        BEGIN
            UPDATE runs SET instrument_model=hex(zeroblob(131072))
            WHERE project_id=NEW.project_id AND run_accession=NEW.run_accession
              AND instrument_model IS NULL;
        END;",
        )
        .unwrap();
    let remaining = metadata.memory_bytes + 1024 * 1024;
    resources
        .reserve(
            "hold",
            ResourceRequest::compute(0, resources.limits().memory_bytes - remaining),
            &rnaa_storage::Fence::never(),
        )
        .unwrap()
}

fn start_owner(f: &Fixture, label: &str) -> (ObservedWorker, JobAttempt) {
    let worker = spawn(
        f,
        label,
        &["waiting for shared resource capacity", "extract_source"],
    );
    worker.wait(Duration::from_secs(30), "archive source metadata admission");
    let attempt = f.db.latest_run_job("RUN1").unwrap().unwrap();
    assert_eq!(attempt.stage.as_str(), "extract_source");
    assert_eq!(attempt.state, "RUNNING");
    // The owned waiter already holds the larger request. Restore the fixture
    // metadata so a second command can reach the existing owner.
    let catalog = rusqlite::Connection::open(&f.paths.db_path).unwrap();
    assert_eq!(
        catalog
            .execute(
                "UPDATE runs SET instrument_model=NULL
                 WHERE run_accession='RUN1' AND length(instrument_model)=262144",
                []
            )
            .unwrap(),
        1
    );
    (worker, attempt)
}

fn selected_heads(f: &Fixture) -> [GenerationHead; 2] {
    [f.head(OutputGroup::Quant), f.head(OutputGroup::Extract)]
}

fn assert_selection(
    f: &Fixture,
    before: &[GenerationHead; 2],
    attempt: &JobAttempt,
    state: &str,
    bound: bool,
) {
    assert_eq!(&selected_heads(f), before);
    assert_eq!(
        f.db.job_attempt(&attempt.attempt_id)
            .unwrap()
            .unwrap()
            .state,
        state
    );
    assert_eq!(
        f.db.generation_input_binding(OutputGroup::Extract, "RUN1")
            .unwrap()
            .is_some(),
        bound
    );
}

#[test]
fn a_cancelled_source_selection_is_not_retried_by_its_owner_or_an_observing_command() {
    let f = fixture();
    let before = selected_heads(&f);
    let hold = hold_metadata(&f);
    let (mut first, attempt) = start_owner(&f, "source-owner");
    let mut second = follow(&f, "source-follower", &attempt.attempt_id);
    assert!(f.db.cancel_job(&attempt.attempt_id).unwrap());
    drop(hold);
    finish(&mut first, false);
    finish(&mut second, false);
    assert_selection(&f, &before, &attempt, "CANCELLED", false);
    assert_eq!(f.attempts(JobStage::ExtractSource).len(), 1);
    assert_eq!(f.attempts(JobStage::Extract).len(), 1);
}

#[test]
fn a_killed_source_selector_recovers_at_lease_expiry_while_ready_work_completes() {
    let f = fixture();
    let before = selected_heads(&f);
    let hold = hold_metadata(&f);
    let (mut first, attempt) = start_owner(&f, "killed-source-owner");
    assert_eq!(attempt.lease_expires_ms - attempt.heartbeat_ms, 45000);
    first.process.terminate();
    drop(hold);
    let mut restarted = follow_while_ready_work_finishes(&f, "restarted-source-owner", &attempt);
    assert_selection(&f, &before, &attempt, "RUNNING", false);
    crate::support::catalog::recover_dead_attempt(&f.db, &attempt.attempt_id);
    finish(&mut restarted, true);
    assert!(f.db.verify_generation_head(&before[0]).unwrap());
    assert_selection(&f, &before, &attempt, "INTERRUPTED", true);
    assert_eq!(f.attempts(JobStage::ExtractSource).len(), 2);
    assert_eq!(f.attempts(JobStage::Extract).len(), 1);
}

#[test]
fn source_selection_rechecks_layout_and_tool_policy_after_waiting_for_metadata() {
    for change_layout in [false, true] {
        let f = fixture();
        let before = selected_heads(&f);
        let hold = hold_metadata(&f);
        let (mut worker, attempt) = start_owner(&f, "changed-source-policy");
        f.change_source_policy(change_layout);
        drop(hold);
        finish(&mut worker, false);
        assert!(f.db.verify_generation_head(&before[0]).unwrap());
        assert_selection(&f, &before, &attempt, "FAILED", false);
    }
}
