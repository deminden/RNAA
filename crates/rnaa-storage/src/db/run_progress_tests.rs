use super::*;
use crate::{
    RunState,
    jobs::{JobLease, JobOutcome},
    test_support::run_record,
};
use std::fs;

#[test]
fn a_project_open_waits_for_maintenance() -> Result<()> {
    use std::{sync::mpsc, time::Duration};
    let (root, db) = crate::test_support::temp_project()?;
    let path = db.path();
    let before = fs::read(path)?;
    let lock = crate::generations::pins::maintenance_lock_path(path)?.unwrap();
    let (ready, reached) = mpsc::channel();
    std::thread::scope(|scope| -> Result<()> {
        let root = root.path();
        let worker = scope.spawn(move || {
            rnaa_runtime::test_wait::observe("project maintenance lock", ready);
            Database::open(root)
        });
        let waiting = reached.recv_timeout(Duration::from_secs(10));
        let observed = fs::read(path);
        drop(lock);
        waiting?;
        assert_eq!(observed?, before);
        assert_eq!(worker.join().unwrap()?.project_id(), db.project_id());
        Ok(())
    })?;
    Ok(())
}

#[test]
fn current_catalog_can_open_while_cohort_analysis_is_live() -> Result<()> {
    let (root, db) = crate::test_support::temp_project()?;
    let mut lease = JobLease::try_acquire(&db, crate::jobs::JobStage::Corr, None, &[])?.unwrap();
    assert_eq!(Database::open(root.path())?.project_id(), db.project_id());
    lease.finish(JobOutcome::Succeeded, None)?;
    Ok(())
}

#[test]
fn run_progress_rejects_states_outside_the_ingest_workflow() -> Result<()> {
    let (_root, db) = crate::test_support::temp_project()?;
    let original = run_record(&db, "RUN1", RunState::QuantDone);
    db.upsert_run(&original)?;
    let conn = Connection::open(db.path())?;
    for state in [
        "NEW",
        "DOWNLOADED",
        "VERIFY_FAILED",
        "CLEANED",
        "DE_RUNNING",
        "DE_DONE",
        "DE_FAILED",
        "CORR_RUNNING",
        "CORR_DONE",
        "CORR_FAILED",
        "UNKNOWN",
    ] {
        assert!(state.parse::<RunState>().is_err());
        for sql in [
            "UPDATE runs SET state=?1, last_error='analysis error' WHERE run_accession='RUN1'",
            "INSERT INTO runs(project_id, study_accession, run_accession, library_layout,
                              remote_files_json, state, updated_at)
             SELECT project_id, study_accession, 'NEW', library_layout, remote_files_json, ?1, updated_at
             FROM runs WHERE run_accession='RUN1'",
        ] {
            let error = conn.execute(sql, [state]).unwrap_err();
            assert!(matches!(error, rusqlite::Error::SqliteFailure(failure, _)
                if failure.extended_code.get() == rusqlite::ffi::SQLITE_CONSTRAINT_CHECK));
        }
    }
    assert_eq!(
        serde_json::to_value(db.get_run_for_ingest("RUN1")?.unwrap())?,
        serde_json::to_value(original)?
    );
    assert!(db.get_run_for_ingest("NEW")?.is_none());
    Ok(())
}
