use super::*;
use anyhow::Context;
use rnaa_storage::jobs::{JobLease, JobOutcome};
use std::{sync::mpsc, thread};

#[test]
fn a_temporary_observer_cannot_make_reconciliation_silently_skip_a_run() -> Result<()> {
    let root = tempfile::tempdir()?;
    let config = ProjectConfig::default();
    let db = Database::create(root.path(), &config)?;
    let (entered, ready) = mpsc::channel();
    let (release, held) = mpsc::channel();
    let observer_db = db.clone();
    let observer = thread::spawn(move || -> Result<()> {
        observer_db
            .with_idle_run("RUN1", |_| {
                entered.send(())?;
                held.recv_timeout(Duration::from_secs(5))?;
                Ok(())
            })?
            .context("observer did not acquire run exclusion")
    });
    ready.recv_timeout(Duration::from_secs(5))?;
    let mut probes = 0;
    let mut reconciled = 0;
    let result = retry(&db, &config, Some("RUN1"), || {
        probes += 1;
        let result = db.with_idle_run("RUN1", |_| {
            reconciled += 1;
            Ok(42)
        })?;
        if probes == 1 {
            assert!(result.is_none());
            release.send(())?;
        }
        Ok(result)
    });
    observer.join().expect("observer thread")?;
    assert_eq!(result?, Some(42));
    assert!(probes >= 2);
    assert_eq!(reconciled, 1);
    Ok(())
}

#[test]
fn a_live_durable_owner_is_deferred_without_reconciliation_or_cancellation() -> Result<()> {
    let root = tempfile::tempdir()?;
    let config = ProjectConfig::default();
    let db = Database::create(root.path(), &config)?;
    let mut owner = JobLease::try_acquire(&db, rnaa_storage::jobs::JobStage::Export, None, &[])?
        .context("owner")?;
    let result = retry(&db, &config, None, || {
        db.with_idle_analysis(|_| -> Result<()> {
            panic!("reconciliation entered a live producer's resource")
        })
    })?;
    assert!(result.is_none());
    let current = db.latest_analysis_job()?.context("latest analysis owner")?;
    assert_eq!(current.attempt_id, owner.attempt_id());
    assert_eq!(current.state, "RUNNING");
    assert!(!current.cancel_requested);
    owner.finish(JobOutcome::Succeeded, None)?;
    Ok(())
}
