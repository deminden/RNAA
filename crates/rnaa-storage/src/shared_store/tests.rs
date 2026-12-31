use super::*;
use crate::test_support::create_project as project;
use crate::{ArtifactKind, ArtifactRecord};
use rnaa_runtime::test_wait::{park_ready, spawn_logged};

impl SharedStore {
    pub(super) fn prepare_fixture(
        &self,
        db: &Database,
        path: &Path,
        hash: &str,
        bytes: u64,
    ) -> Result<BlobPublication> {
        let input = ManifestArtifact::from_sha256("FIXTURE", path, hash.into(), bytes);
        self.prepare(db, &input, &Fence::never())
    }
}

type Source = (PathBuf, String, u64);

fn source(root: &Path) -> Result<Source> {
    let path = root.join("abundance.h5");
    fs::write(&path, b"shared immutable test payload")?;
    Ok((
        path.clone(),
        file_checksum::<Sha256>(&path)?,
        file_size(&path)?,
    ))
}

fn blob_fixture() -> Result<(tempfile::TempDir, SharedStore, Database, Source)> {
    let root = tempfile::tempdir()?;
    let store = SharedStore::open(&root.path().join("store"))?;
    let db = project(&root.path().join("project"))?;
    let input = source(root.path())?;
    Ok((root, store, db, input))
}
fn link_artifact(db: &Database, publication: &BlobPublication) -> Result<()> {
    let blob = publication.record();
    db.record_artifact(&ArtifactRecord {
        project_id: db.project_id().into(),
        run_accession: None,
        kind: ArtifactKind::QuantAbundanceH5,
        path: publication.owner.artifact_path.clone(),
        blob_id: Some(blob.blob_id.clone()),
        shared_path: Some(blob.storage_path.clone()),
        checksum_type: "sha256".into(),
        checksum: blob.checksum.clone(),
        bytes: blob.bytes,
        created_at: now_rfc3339(),
    })
}
fn register(db: &Database, publication: &BlobPublication) -> Result<()> {
    link_artifact(db, publication)?;
    publication.finish()
}
fn options(apply: bool) -> GcOptions {
    GcOptions {
        apply,
        purge_expired: false,
        trash_days: 7,
    }
}

#[test]
fn two_projects_share_one_blob_and_one_removed_view_cannot_collect_the_other() -> Result<()> {
    let root = tempfile::tempdir()?;
    let store = SharedStore::open(&root.path().join("store"))?;
    let first = project(&root.path().join("one"))?;
    let second = project(&root.path().join("two"))?;
    let (path, hash, bytes) = source(root.path())?;
    let publication = store.prepare_fixture(&first, &path, &hash, bytes)?;
    register(&first, &publication)?;
    drop(publication);
    let publication = store.prepare_fixture(&second, &path, &hash, bytes)?;
    register(&second, &publication)?;
    drop(publication);
    first.delete_artifact(path.to_str().unwrap())?;
    let report = store.gc(options(true))?;
    assert!(report.errors.is_empty(), "{:?}", report.errors);
    assert_eq!(report.entries[0].owners, 1);
    assert_eq!(report.entries[0].action, "held_owned");
    assert!(store.blob_path(&hash)?.exists());
    Ok(())
}
#[test]
fn orphan_handoff_dry_run_trash_restore_and_windowed_purge_are_consistent() -> Result<()> {
    let (_root, store, db, (path, hash, bytes)) = blob_fixture()?;
    drop(store.prepare_fixture(&db, &path, &hash, bytes)?);
    let before = serde_json::to_value(store.status()?)?;
    assert_eq!(store.gc(options(false))?.entries[0].action, "trash");
    assert_eq!(serde_json::to_value(store.status()?)?, before);
    let report = store.gc(options(true))?;
    assert!(report.errors.is_empty(), "{:?}", report.errors);
    assert_eq!(report.entries[0].state, "TRASHED");
    assert!(!store.blob_path(&hash)?.exists());
    let mut purge = options(true);
    purge.purge_expired = true;
    assert_eq!(store.gc(purge)?.entries[0].action, "held_trash_window");
    store.restore(&hash)?;
    assert!(store.blob_path(&hash)?.exists());
    store.gc(options(true))?;
    purge.trash_days = 0;
    assert_eq!(store.gc(purge)?.entries[0].action, "held_trash_window");
    store
        .connection()?
        .execute("UPDATE blobs SET purge_after_ms=0 WHERE sha256=?1", [&hash])?;
    assert_eq!(store.gc(purge)?.entries[0].state, "DELETED");
    assert!(!store.trash_path(&hash)?.exists());
    assert!(store.restore(&hash).is_err());
    Ok(())
}
#[test]
fn live_writer_and_reader_pins_prevent_collection_and_stale_rows_reconcile() -> Result<()> {
    let (_root, store, db, (path, hash, bytes)) = blob_fixture()?;
    let publication = store.prepare_fixture(&db, &path, &hash, bytes)?;
    assert_eq!(store.gc(options(true))?.entries[0].action, "held_busy");
    assert!(store.pin(&hash, "reader").is_err());
    drop(publication);
    // A program that another test starts holds the closed lock file until it runs.
    let reader = (0..100)
        .find_map(|_| {
            let pin = store.pin(&hash, "reader");
            if pin.is_err() {
                std::thread::park_timeout(std::time::Duration::from_millis(50));
            }
            pin.ok()
        })
        .context("the blob stays locked")?;
    assert_eq!(store.status()?[0].reader_pins, 1);
    assert_eq!(store.gc(options(true))?.entries[0].action, "held_busy");
    drop(reader);
    store.connection()?.execute(
        "INSERT INTO pins(pin_id,sha256,owner,created_at) VALUES ('stale',?1,'crashed','now')",
        [&hash],
    )?;
    assert_eq!(store.gc(options(true))?.entries[0].action, "trash");
    assert_eq!(store.status()?[0].reader_pins, 0);
    Ok(())
}
#[test]
fn interrupted_move_and_restore_intents_resume_without_overwriting_either_copy() -> Result<()> {
    let (_root, store, db, (path, hash, bytes)) = blob_fixture()?;
    drop(store.prepare_fixture(&db, &path, &hash, bytes)?);
    store.connection()?.execute(
        "UPDATE blobs SET state='TRASHING',trashed_at_ms=1,purge_after_ms=9223372036854775807 WHERE sha256=?1",
        [&hash],
    )?;
    store.move_file(&store.blob_path(&hash)?, &store.trash_path(&hash)?)?;
    assert_eq!(
        store.gc(options(false))?.entries[0].action,
        "resume_pending"
    );
    assert_eq!(store.gc(options(true))?.entries[0].state, "TRASHED");
    store.connection()?.execute(
        "UPDATE blobs SET state='RESTORING' WHERE sha256=?1",
        [&hash],
    )?;
    let lock = store
        .lock(&hash, false)?
        .context("fixture blob lock missing")?;
    let queried = std::sync::atomic::AtomicBool::new(false);
    let probe = || {
        if queried.swap(true, std::sync::atomic::Ordering::Relaxed) {
            return Err(crate::error::Condition::Cancelled.with_message("fixture cancelled"));
        }
        Ok(())
    };
    let fence = Fence::with_interval(&probe, std::time::Duration::from_secs(3600));
    fence.poll()?;
    let error = store
        .recover_blob_state(&store.connection()?, &hash, &fence)
        .unwrap_err();
    assert_eq!(
        crate::error::condition(&error),
        Some(crate::error::Condition::Cancelled)
    );
    assert!(store.trash_path(&hash)?.is_file());
    assert!(!store.blob_path(&hash)?.exists());
    assert_eq!(store.status()?[0].state, "RESTORING");
    drop(lock);

    store.move_file(&store.trash_path(&hash)?, &store.blob_path(&hash)?)?;
    store.restore(&hash)?;
    assert_eq!(store.status()?[0].state, "LIVE");
    Ok(())
}

#[test]
fn previously_unindexed_bytes_prevent_collection_and_destructive_recovery() -> Result<()> {
    for state in ["TRASHING", "DELETING"] {
        let (_root, store, db, (source, hash, bytes)) = blob_fixture()?;
        let live = store.blob_path(&hash)?;
        fs::create_dir_all(live.parent().unwrap())?;
        fs::copy(&source, &live)?;
        drop(store.prepare_fixture(&db, &source, &hash, bytes)?);
        assert_eq!(store.gc(options(false))?.entries[0].action, "held_legacy");
        let payload = if state == "DELETING" {
            let trash = store.trash_path(&hash)?;
            store.move_file(&live, &trash)?;
            trash
        } else {
            live
        };
        store.connection()?.execute(
            "UPDATE blobs SET state=?1 WHERE sha256=?2",
            params![state, hash],
        )?;
        assert!(store.restore(&hash).is_err());
        let report = store.gc(GcOptions {
            purge_expired: true,
            ..options(true)
        })?;
        assert!(report.errors.is_empty());
        assert_eq!(report.entries[0].action, "held_legacy");
        assert_eq!(report.entries[0].state, state);
        assert_eq!(fs::read(payload)?, fs::read(source)?);
    }
    Ok(())
}
#[test]
fn missing_project_and_legacy_payloads_stay_protected() -> Result<()> {
    let (root, store, db, (path, hash, bytes)) = blob_fixture()?;
    let target = store.blob_path(&hash)?;
    store.checked_path(target.parent().unwrap().strip_prefix(store.root())?, true)?;
    fs::copy(&path, &target)?;
    drop(store.prepare_fixture(&db, &path, &hash, bytes)?);
    let report = store.gc(options(true))?;
    assert_eq!(report.entries[0].action, "held_legacy");
    // A second, newly cataloged blob has an owner whose project cannot be read.
    fs::write(&path, b"another payload")?;
    let hash = file_checksum::<Sha256>(&path)?;
    let bytes = file_size(&path)?;
    drop(store.prepare_fixture(&db, &path, &hash, bytes)?);
    fs::rename(db.path(), root.path().join("unavailable.sqlite3"))?;
    let report = store.gc(options(true))?;
    let entry = report
        .entries
        .iter()
        .find(|entry| entry.sha256 == hash)
        .unwrap();
    assert_eq!(entry.action, "held_owned");
    assert!(!entry.diagnostics.is_empty());
    assert!(store.blob_path(&hash)?.exists());
    Ok(())
}
#[test]
fn corrupt_payloads_are_not_reused_or_silently_collected() -> Result<()> {
    let (_root, store, db, (path, hash, bytes)) = blob_fixture()?;
    drop(store.prepare_fixture(&db, &path, &hash, bytes)?);
    let blob = store.blob_path(&hash)?;
    crate::generations::make_payload_writable(&blob)?;
    fs::write(blob, b"corrupt")?;
    assert!(store.prepare_fixture(&db, &path, &hash, bytes).is_err());
    assert!(store.pin(&hash, "reader").is_err());
    assert_eq!(store.gc(options(true))?.entries[0].action, "held_error");
    assert!(store.blob_path(&hash)?.exists());
    Ok(())
}

#[test]
fn crash_worker() -> Result<()> {
    let Ok(root) = std::env::var("RNAA_SHARED_TEST_ROOT") else {
        return Ok(());
    };
    let root = Path::new(&root);
    let store = SharedStore::open(&root.join("store"))?;
    let db = Database::open(&root.join("project"))?;
    let (path, hash, bytes) = source(root)?;
    let phase = std::env::var("RNAA_SHARED_TEST_PHASE")?;
    let _writer;
    let _reader;
    if phase == "reader" {
        _reader = Some(store.pin(&hash, "crash-test")?);
        _writer = None;
    } else {
        let publication = store.prepare_fixture(&db, &path, &hash, bytes)?;
        if phase == "committed" {
            link_artifact(&db, &publication)?;
        }
        _writer = Some(publication);
        _reader = None;
    }
    park_ready(&phase)
}

#[test]
fn killed_writers_reconcile_both_sides_of_commit_and_killed_readers_release_exclusion() -> Result<()>
{
    for phase in ["uncommitted", "committed", "reader"] {
        let (root, store, db, (path, hash, bytes)) = blob_fixture()?;
        if phase == "reader" {
            drop(store.prepare_fixture(&db, &path, &hash, bytes)?);
        }
        let (mut child, reached) = spawn_logged(
            root.path(),
            "shared_store::tests::crash_worker",
            |command| {
                command
                    .env("RNAA_SHARED_TEST_ROOT", root.path())
                    .env("RNAA_SHARED_TEST_PHASE", phase);
            },
        )?;
        assert_eq!(reached, phase);
        assert_eq!(store.gc(options(true))?.entries[0].action, "held_busy");
        child.terminate()?;
        let report = store.gc(options(true))?;
        assert!(report.errors.is_empty(), "{:?}", report.errors);
        if phase == "committed" {
            assert_eq!(report.entries[0].action, "held_owned");
            assert_eq!(store.status()?[0].prepared_owners, 0);
            assert!(store.blob_path(&hash)?.exists());
        } else {
            assert_eq!(report.entries[0].action, "trash");
        }
        assert_eq!(store.status()?[0].reader_pins, 0);
    }
    Ok(())
}

#[cfg(unix)]
#[test]
fn catalog_and_payload_symlinks_cannot_redirect_store_operations() -> Result<()> {
    use std::os::unix::fs::symlink;
    let root = tempfile::tempdir()?;
    let external = root.path().join("external");
    fs::write(&external, b"untouched")?;
    let catalog_root = root.path().join("catalog-link");
    fs::create_dir(&catalog_root)?;
    symlink(&external, catalog_root.join("catalog.sqlite3"))?;
    assert!(SharedStore::open(&catalog_root).is_err());
    let store = SharedStore::open(&root.path().join("store"))?;
    let db = project(&root.path().join("project"))?;
    let (path, hash, bytes) = source(root.path())?;
    let target = store.blob_path(&hash)?;
    store.checked_path(target.parent().unwrap().strip_prefix(store.root())?, true)?;
    symlink(&external, &target)?;
    assert!(store.prepare_fixture(&db, &path, &hash, bytes).is_err());
    assert_eq!(fs::read(external)?, b"untouched");
    Ok(())
}

#[test]
fn simultaneous_store_initialization_and_publications_preserve_every_owner() -> Result<()> {
    let root = tempfile::tempdir()?;
    let barrier = std::sync::Arc::new(std::sync::Barrier::new(8));
    std::thread::scope(|scope| -> Result<()> {
        let mut workers = Vec::new();
        for index in 0..8 {
            let barrier = barrier.clone();
            let path = root.path().to_path_buf();
            workers.push(scope.spawn(move || -> Result<()> {
                let project_root = path.join(format!("project-{index}"));
                let db = project(&project_root)?;
                let (source, hash, bytes) = source(&project_root)?;
                barrier.wait();
                let store = SharedStore::open(&path.join("store"))?;
                let publication = store.prepare_fixture(&db, &source, &hash, bytes)?;
                register(&db, &publication)
            }));
        }
        for worker in workers {
            worker.join().unwrap()?;
        }
        Ok(())
    })?;
    let store = SharedStore::open(&root.path().join("store"))?;
    assert_eq!(store.status()?.len(), 1);
    assert_eq!(store.status()?[0].owners, 8);
    assert_eq!(store.status()?[0].prepared_owners, 0);
    Ok(())
}

#[test]
fn catalog_initialization_exclusion_covers_connection_and_journal_mode() -> Result<()> {
    let root = tempfile::tempdir()?;
    let store = SharedStore {
        root: fs::canonicalize(root.path())?,
    };
    store.checked_path(Path::new(".locks"), true)?;
    let lock = store.initialization_lock()?;
    let (ready, waiting) = std::sync::mpsc::channel();
    let opened = std::thread::scope(|scope| {
        let path = root.path();
        let worker = scope.spawn(move || {
            rnaa_runtime::test_wait::observe("shared catalog initialization lock", ready);
            SharedStore::open(path)
        });
        let reached = waiting.recv_timeout(Duration::from_secs(10));
        let before_open = !path.join("catalog.sqlite3").exists();
        drop(lock);
        reached?;
        assert!(before_open, "opening must wait before touching SQLite");
        worker.join().unwrap()
    })?;
    assert!(opened.status()?.is_empty());
    Ok(())
}
