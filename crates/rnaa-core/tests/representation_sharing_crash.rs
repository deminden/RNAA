//! Exercise actual process death in a standalone binary, including both catalogs
//! and the native copy protocol, without inheriting unrelated tests' locks.
#![cfg(unix)]
use crate::storage_support;
use crate::support;
use anyhow::{Context, Result, bail};
use rnaa_core::{
    Database, ProjectConfig,
    generations::OutputGroup,
    resources::{ExecutionResources, ReservationOwner, ResourceConfig},
    shared_store::{GcOptions, SharedStore},
};
use rusqlite::{Connection, OptionalExtension};
use std::{
    fs,
    os::unix::{fs::MetadataExt, process::ExitStatusExt},
    path::{Path, PathBuf},
    process::{Child, Command, Stdio},
    time::{Duration, Instant},
};
use storage_support::*;
use support::*;
const TEST: &str = "killed_sharing_resumes_the_same_owned_copy_and_both_catalogs";
const SIZE: usize = 1024 * 1024 + 17;
fn config(root: &Path) -> ResourceConfig {
    ResourceConfig {
        pool_root: root.join("pool").display().to_string(),
        cpu_threads: 2,
        memory_mb: 1024,
        disk_headroom_mb: 0,
        wait_seconds: 2,
    }
}
fn reached(db: &Database, store: &SharedStore, blob: &Path, phase: &str) -> Result<bool> {
    let state: Option<String> = Connection::open(db.path())?
        .query_row(
            "SELECT state FROM generation_shared_representations",
            [],
            |r| r.get(0),
        )
        .optional()?;
    let global = Connection::open(store.root().join("catalog.sqlite3"))?;
    let owner: Option<String> = global
        .query_row("SELECT state FROM owners", [], |r| r.get(0))
        .optional()?;
    let copy: Option<String> = global
        .query_row("SELECT state FROM blob_copies", [], |r| r.get(0))
        .optional()?;
    let part = blob
        .parent()
        .unwrap()
        .join(format!(
            ".copy-{}",
            blob.file_name().unwrap().to_str().unwrap()
        ))
        .join("values.part");
    let length = part.metadata().ok().map(|m| m.len());
    Ok(match phase {
        "project-intent" => state.as_deref() == Some("PREPARED") && owner.is_none(),
        "global-intent" => {
            owner.as_deref() == Some("PREPARED") && copy.as_deref() == Some("PREPARED")
        }
        "owned-empty" => copy.as_deref() == Some("WRITING") && length == Some(0),
        "copy-prefix" => {
            copy.as_deref() == Some("WRITING") && length.is_some_and(|n| n > 0 && n < SIZE as u64)
        }
        "two-names" => copy.as_deref() == Some("WRITING") && blob.is_file() && part.is_file(),
        "installed" => copy.as_deref() == Some("INSTALLED"),
        "project-commit" => {
            state.as_deref() == Some("COMMITTED") && owner.as_deref() == Some("PREPARED")
        }
        "global-commit" => {
            state.as_deref() == Some("COMMITTED") && owner.as_deref() == Some("COMMITTED")
        }
        _ => bail!("unknown sharing crash phase"),
    })
}
struct Worker(Child);
impl Drop for Worker {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}
#[test]
fn killed_sharing_resumes_the_same_owned_copy_and_both_catalogs() -> Result<()> {
    if let Some(root) = std::env::var_os("RNAA_SHARING_CRASH_ROOT") {
        let root = PathBuf::from(root);
        let phase = std::env::var("RNAA_SHARING_CRASH_PHASE")?;
        let db = Database::open(&root)?;
        let conn = Connection::open(db.path())?;
        let (operation, json): (String, String) = conn.query_row(
            "SELECT operation_id,descriptor_json FROM generation_representations",
            [],
            |r| Ok((r.get(0)?, r.get(1)?)),
        )?;
        let descriptor: serde_json::Value = serde_json::from_str(&json)?;
        let sha = descriptor["conversion"]["derived"]["checksum"]
            .as_str()
            .context("derived checksum missing")?;
        let store = SharedStore::open(&root.join("shared"))?;
        let blob = store
            .root()
            .join("blobs/sha256")
            .join(&sha[..2])
            .join(&sha[2..4])
            .join(sha);
        db.share_representation(&operation, store.root(), &config(&root), &|| {
            if reached(&db, &store, &blob, &phase)? {
                let marker = root.join("handoff.json");
                fs::write(
                    &marker,
                    serde_json::to_vec(
                        &serde_json::json!({"test":TEST,"phase":phase,"pid":std::process::id()}),
                    )?,
                )?;
                fs::File::open(marker)?.sync_all()?;
                loop {
                    std::thread::park();
                }
            }
            Ok(())
        })?;
        bail!("child completed without observing requested sharing handoff");
    }
    for phase in [
        "project-intent",
        "global-intent",
        "owned-empty",
        "copy-prefix",
        "two-names",
        "installed",
        "project-commit",
        "global-commit",
    ] {
        let root = tempfile::tempdir()?;
        let db = Database::create(root.path(), &ProjectConfig::default())?;
        let head = publish(&db)?;
        let original = frozen_science(&db, &head.generation_id)?;
        let receipt = fixture_candidate(&db, &head, &vec![b'x'; SIZE])?;
        let resources = resources(root.path())?;
        let s = admitted(&db, &resources, &head, receipt.derived.bytes)?;
        let source = s.source(
            &head.generation_id,
            Path::new(&receipt.source.path),
            &|| Ok(()),
        )?;
        let local = publish_fixture(
            &source,
            &receipt,
            codec_request(),
            receipt.derived.bytes,
            &|| Ok(()),
        )?;
        assert!(operation(head.payload_path.parent().unwrap())?.is_some());
        drop(source);
        drop(s);
        let store = SharedStore::open(&root.path().join("shared"))?;
        let sha = &local.conversion().derived.checksum;
        let blob = store
            .root()
            .join("blobs/sha256")
            .join(&sha[..2])
            .join(&sha[2..4])
            .join(sha);
        let part = blob
            .parent()
            .unwrap()
            .join(format!(".copy-{sha}"))
            .join("values.part");
        let mut child = Worker(
            Command::new(std::env::current_exe()?)
                .args([
                    "--exact",
                    &format!("representation_sharing_crash::{TEST}"),
                    "--nocapture",
                ])
                .env("RNAA_SHARING_CRASH_ROOT", root.path())
                .env("RNAA_SHARING_CRASH_PHASE", phase)
                .stdout(Stdio::null())
                .stderr(Stdio::inherit())
                .spawn()?,
        );
        let marker = root.path().join("handoff.json");
        let deadline = Instant::now() + Duration::from_secs(30);
        while !marker.exists() {
            if let Some(status) = child.0.try_wait()? {
                bail!("sharing child exited before {phase}: {status}");
            }
            if Instant::now() > deadline {
                bail!("sharing child did not reach {phase} within30s");
            }
            std::thread::sleep(Duration::from_millis(10));
        }
        let marker: serde_json::Value = serde_json::from_slice(&fs::read(marker)?)?;
        assert_eq!(marker["test"], TEST);
        assert_eq!(marker["phase"], phase);
        assert_eq!(marker["pid"], child.0.id());
        assert!(reached(&db, &store, &blob, phase)?);
        let existing = blob
            .metadata()
            .or_else(|_| part.metadata())
            .ok()
            .map(|m| (m.dev(), m.ino()));
        child.0.kill()?;
        let status = child.0.wait()?;
        assert_eq!(status.signal(), Some(9));
        let pool = ExecutionResources::open(
            &config(root.path()),
            ReservationOwner {
                project_root: fs::canonicalize(root.path())?,
                attempt_id: "crash-observer".into(),
                stage: "sharing-crash".into(),
                run_accession: None,
            },
        )?;
        assert_eq!(pool.pool().snapshot()?.memory_bytes, 0);
        let gc = store.gc(GcOptions {
            apply: true,
            purge_expired: true,
            trash_days: 0,
        })?;
        if !gc.entries.is_empty() {
            assert!(
                gc.entries
                    .iter()
                    .all(|e| matches!(e.action.as_str(), "held_copy" | "held_owned")),
                "{phase}: {:?}",
                gc.entries
            );
        }
        let shared = db.share_representation(
            local.operation_id(),
            store.root(),
            &config(root.path()),
            &|| Ok(()),
        )?;
        assert_eq!(
            shared
                .report()
                .representation
                .as_ref()
                .unwrap()
                .operation_id(),
            local.operation_id()
        );
        assert_eq!(fs::read(&blob)?, vec![b'x'; SIZE]);
        if let Some(id) = existing {
            assert_eq!(
                (blob.metadata()?.dev(), blob.metadata()?.ino()),
                id,
                "{phase}"
            );
        }
        assert!(!part.exists());
        assert_eq!(
            Connection::open(store.root().join("catalog.sqlite3"))?.query_row(
                "SELECT state FROM owners",
                [],
                |r| r.get::<_, String>(0)
            )?,
            "COMMITTED"
        );
        assert_eq!(
            Connection::open(db.path())?.query_row(
                "SELECT state FROM generation_shared_representations",
                [],
                |r| r.get::<_, String>(0)
            )?,
            "COMMITTED"
        );
        drop(shared);
        assert_eq!(pool.pool().snapshot()?.memory_bytes, 0);
        assert_eq!(frozen_science(&db, &head.generation_id)?, original);
        assert_eq!(
            db.generation_head(OutputGroup::De, db.project_id())?
                .as_ref(),
            Some(&head)
        );
        assert!(db.verify_generation_head(&head)?);
        let s = session(&db, &resources)?;
        let source = s.source(
            &head.generation_id,
            Path::new(&receipt.source.path),
            &|| Ok(()),
        )?;
        source
            .published(local.operation_id(), &|| Ok(()))?
            .context("local view disappeared after global recovery")?
            .verify(&|| Ok(()))?;
    }
    Ok(())
}
