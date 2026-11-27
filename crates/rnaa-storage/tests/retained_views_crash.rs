//! Process death qualification runs alone in this integration binary: a forked
//! child must not briefly inherit an unrelated in-process test's live locks.
#![cfg(unix)]
#[path = "retained_views/support.rs"]
mod support;
use rnaa_runtime::test_wait::{park_ready, spawn_logged};
use std::time::Duration;
use support::*;

const TEST: &str = concat!(
    "retained_views_crash::",
    "killed_migration_resumes_each_durable_handoff_without_changing_science"
);

fn observe(
    db: &Database,
    store: &Path,
    target: &Path,
    original_inode: u64,
) -> Result<Option<&'static str>> {
    let project = Connection::open_with_flags(db.path(), OpenFlags::SQLITE_OPEN_READ_ONLY)?;
    let row: Option<(String, String)> = project
        .query_row(
            "SELECT descriptor_json,state FROM generation_shared_views WHERE artifact_path=?1",
            [target.display().to_string()],
            |r| Ok((r.get(0)?, r.get(1)?)),
        )
        .optional()?;
    let Some((descriptor, state)) = row else {
        return Ok(None);
    };
    let descriptor: serde_json::Value = serde_json::from_str(&descriptor)?;
    let hash = descriptor["file"]["checksum"].as_str().unwrap();
    let global = store.join("catalog.sqlite3");
    if !global.exists() {
        return Ok(Some("intent"));
    }
    let conn = Connection::open_with_flags(global, OpenFlags::SQLITE_OPEN_READ_ONLY)?;
    let owner: Option<String> = conn
        .query_row(
            "SELECT state FROM owners WHERE artifact_path=?1",
            [target.display().to_string()],
            |r| r.get(0),
        )
        .optional()?;
    let Some(owner) = owner else {
        return Ok(Some("intent"));
    };
    if owner == "COMMITTED" {
        return Ok(Some("owner_finalized"));
    }
    if state == "COMMITTED" {
        return Ok(Some("association_committed"));
    }
    if target.metadata()?.ino() != original_inode {
        return Ok(Some("view_replaced"));
    }
    let blob = blob_path(store, hash);
    if blob.exists() {
        return Ok(Some("blob_created"));
    }
    // Require the durable owner and actual partial bytes, not an anonymous
    // temporary name or merely the reservation before the first byte.
    let copy:Option<(String,i64,Option<String>,Option<String>)>=conn.query_row(
        "SELECT state,bytes,directory_identity_json,file_identity_json FROM blob_copies WHERE sha256=?1",
        [hash],|r|Ok((r.get(0)?,r.get(1)?,r.get(2)?,r.get(3)?))).optional()?;
    if let Some((copy_state, bytes, Some(directory), Some(file))) = copy {
        let bytes = u64::try_from(bytes)?;
        let directory: serde_json::Value = serde_json::from_str(&directory)?;
        let file: serde_json::Value = serde_json::from_str(&file)?;
        let staging = blob.parent().unwrap().join(format!(".copy-{hash}"));
        let prefix = staging.join("values.part");
        if copy_state == "WRITING"
            && bytes == descriptor["file"]["bytes"].as_u64().unwrap()
            && let (Ok(parent), Ok(part)) = (staging.symlink_metadata(), prefix.symlink_metadata())
            && parent.is_dir()
            && part.is_file()
            && part.len() > 0
            && part.len() < bytes
            && directory["device"] == parent.dev()
            && directory["inode"] == parent.ino()
            && file["device"] == part.dev()
            && file["inode"] == part.ino()
            && part.nlink() == 1
        {
            return Ok(Some("copy_in_progress"));
        }
    }
    Ok(Some("owner_prepared"))
}

use rusqlite::OptionalExtension;
#[test]
fn killed_migration_resumes_each_durable_handoff_without_changing_science() -> Result<()> {
    if let Some(root) = std::env::var_os("RNAA_RETAINED_CRASH_ROOT") {
        let root = PathBuf::from(root);
        let phase = std::env::var("RNAA_RETAINED_CRASH_PHASE")?;
        let target = PathBuf::from(std::env::var_os("RNAA_RETAINED_CRASH_TARGET").unwrap());
        let inode = target.metadata()?.ino();
        let db = Database::open(&root)?;
        let store = root.join("global");
        let config = resources(&root);
        let probe = || {
            if observe(&db, &store, &target, inode)? == Some(phase.as_str()) {
                return park_ready(&phase);
            }
            Ok(())
        };
        let fence = Fence::with_interval(&probe, Duration::ZERO);
        db.migrate_retained_views(&store, &[], true, &config, &fence)?;
        anyhow::bail!(
            "migration completed without observing the requested durable handoff: {phase}"
        );
    }
    for phase in [
        "intent",
        "owner_prepared",
        "copy_in_progress",
        "blob_created",
        "view_replaced",
        "association_committed",
        "owner_finalized",
    ] {
        let (root, db) = temporary_project()?;
        let head = if phase == "copy_in_progress" {
            publish_numerical(&db, OutputGroup::Corr, &vec![0xa5; 24 * 1024 * 1024])?
        } else {
            publish(&db, OutputGroup::Corr)?
        };
        let original = frozen(&db)?;
        let heads = db.generation_heads()?;
        let target = head.payload_path.join("corr/edges_topk.tsv");
        let (mut child, reached) = spawn_logged(root.path(), TEST, |command| {
            command
                .env("RNAA_RETAINED_CRASH_ROOT", root.path())
                .env("RNAA_RETAINED_CRASH_PHASE", phase)
                .env("RNAA_RETAINED_CRASH_TARGET", &target);
        })?;
        assert_eq!(reached, phase);
        child.terminate()?;
        assert_eq!(frozen(&db)?, original, "{phase}");
        assert_eq!(db.generation_heads()?, heads);
        assert!(db.verify_generation_head(&head)?, "{phase}");
        let store = root.path().join("global");
        let partial: Option<(String, serde_json::Value)> = if phase == "copy_in_progress" {
            let conn = Connection::open_with_flags(
                store.join("catalog.sqlite3"),
                OpenFlags::SQLITE_OPEN_READ_ONLY,
            )?;
            let (sha, json): (String, String) = conn.query_row(
                "SELECT sha256,file_identity_json FROM blob_copies WHERE state='WRITING'",
                [],
                |r| Ok((r.get(0)?, r.get(1)?)),
            )?;
            Some((sha, serde_json::from_str(&json)?))
        } else {
            None
        };
        let resumed = migrate(&db, &store, &[], true)?;
        assert_eq!(resumed.report().entries.len(), 2, "{phase}");
        drop(resumed);
        if let Some((sha, id)) = partial {
            let metadata = blob_path(&store, &sha).symlink_metadata()?;
            assert_eq!(id["device"], metadata.dev(), "{phase}");
            assert_eq!(
                id["inode"],
                metadata.ino(),
                "{phase}: resume must reuse its authenticated partial inode"
            );
            assert_eq!(metadata.nlink(), 1);
            let conn = Connection::open_with_flags(
                store.join("catalog.sqlite3"),
                OpenFlags::SQLITE_OPEN_READ_ONLY,
            )?;
            assert_eq!(
                conn.query_row("SELECT COUNT(*) FROM blob_copies", [], |r| r
                    .get::<_, i64>(0))?,
                0
            );
        }
        assert_eq!(frozen(&db)?, original, "{phase}");
        assert_eq!(db.generation_heads()?, heads);
        assert!(db.verify_generation_head(&head)?, "{phase}");
        assert_eq!(
            associations(&db)?
                .iter()
                .filter(|r| r.3 == "COMMITTED")
                .count(),
            2
        );
        let status = SharedStore::open(&store)?.status()?;
        assert_eq!(status.len(), 1);
        assert_eq!((status[0].owners, status[0].prepared_owners), (2, 0));
        let gc = SharedStore::open(&store)?.gc(PURGE_BLOBS)?;
        assert!(gc.errors.is_empty());
        assert!(gc.entries.iter().all(|e| e.action == "held_owned"));
        for path in [target, head.payload_path.join("corr/selected_matrix.h5")] {
            assert!(path.metadata()?.permissions().readonly());
            assert_eq!(path.metadata()?.nlink(), 1);
        }
    }
    Ok(())
}
