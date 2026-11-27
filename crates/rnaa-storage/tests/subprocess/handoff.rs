//! Reproduce the inherited-lock interval without sharing any other test's FDs.
use anyhow::{Context, Result};
use rnaa_storage::{
    Database, Fence, ManifestArtifact, ProjectConfig,
    error::{Condition, condition},
    shared_store::SharedStore,
};
use std::fs;

#[path = "../common/fork_handoff.rs"]
mod fork_handoff;

const WORKER_FLAG: &str = "RNAA_BLOB_FORK_HANDOFF_WORKER";

#[test]
fn inherited_blob_pin_is_busy_after_parent_drop_until_the_child_execs() -> Result<()> {
    fork_handoff::run_isolated(
        "subprocess::handoff::isolated_blob_handoff_worker",
        WORKER_FLAG,
    )
}

#[test]
fn isolated_blob_handoff_worker() -> Result<()> {
    if std::env::var_os(WORKER_FLAG).is_none() {
        return Ok(());
    }
    let root = tempfile::tempdir()?;
    let store = SharedStore::open(&root.path().join("store"))?;
    let project = root.path().join("project");
    fs::create_dir(&project)?;
    let db = Database::create(&project, &ProjectConfig::default())?;
    let path = root.path().join("payload");
    fs::write(&path, b"immutable blob")?;
    let witness = ManifestArtifact::snapshot("FIXTURE", &path)?;
    let hash = &witness.checksum;
    let publication = store.prepare(&db, &witness, &Fence::never())?;
    let payload = publication.record().storage_path.clone();
    drop(publication);
    let pin = store.pin(hash, "fork handoff")?;
    fork_handoff::while_child_holds_pin(pin, || {
        let error = store
            .restore(hash)
            .err()
            .context("inherited blob lock was reclaimed before exec")?;
        assert_eq!(condition(&error), Some(Condition::ResourceRefused));
        Ok(())
    })?;
    store.restore(hash)?;
    assert_eq!(fs::read(payload)?, b"immutable blob");
    Ok(())
}
