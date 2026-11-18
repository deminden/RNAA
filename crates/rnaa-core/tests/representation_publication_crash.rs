//! Actual process-death checks run alone to avoid inheriting another test's locks.
#![cfg(unix)]
use crate::storage_support;
use crate::support;
use anyhow::{Context, Result, bail};
use rnaa_core::{Database, ProjectConfig, generations::OutputGroup};
use std::{
    fs,
    os::unix::{fs::MetadataExt, process::ExitStatusExt},
    path::{Path, PathBuf},
    process::{Command, Stdio},
    time::{Duration, Instant},
};
use storage_support::*;
use support::*;
const TEST: &str = "killed_publication_recovers_owned_prefixes_and_atomic_installation";
const SIZE: usize = 1024 * 1024 + 17;
fn reached(
    db: &Database,
    head: &rnaa_core::generations::GenerationHead,
    phase: &str,
) -> Result<bool> {
    let state: Option<String> = rusqlite::Connection::open(db.path())?
        .query_row(
            "SELECT state FROM generation_representations LIMIT 1",
            [],
            |r| r.get(0),
        )
        .optional()?;
    let Some(state) = state else {
        return Ok(false);
    };
    let op = operation(head.payload_path.parent().unwrap())?;
    let part = op.as_ref().map(|p| p.join("values.part"));
    let final_file = op.as_ref().map(|p| p.join("values.h5"));
    let length = part
        .as_ref()
        .and_then(|p| p.metadata().ok())
        .map(|m| m.len());
    let installed = final_file.as_ref().is_some_and(|p| p.exists());
    Ok(match phase {
        "intent" => state == "PREPARED" && op.is_none(),
        "owned_empty" => state == "WRITING" && length == Some(0),
        "copy_prefix" => state == "WRITING" && length.is_some_and(|n| n > 0 && n < SIZE as u64),
        "two_names" => state == "WRITING" && length == Some(SIZE as u64) && installed,
        "installed" => state == "WRITING" && length.is_none() && installed,
        "committed" => state == "COMMITTED" && installed,
        _ => bail!("unknown crash-test phase"),
    })
}
use rusqlite::OptionalExtension;
#[test]
fn killed_publication_recovers_owned_prefixes_and_atomic_installation() -> Result<()> {
    if let Some(root) = std::env::var_os("RNAA_REPRESENTATION_CRASH_ROOT") {
        let root = PathBuf::from(root);
        let phase = std::env::var("RNAA_REPRESENTATION_CRASH_PHASE")?;
        let db = Database::open(&root)?;
        let head = db
            .generation_head(OutputGroup::De, db.project_id())?
            .context("crash fixture head missing")?;
        let receipt = fixture_candidate(&db, &head, &vec![b'x'; SIZE])?;
        let resources = resources(&root)?;
        let s = admitted(&db, &resources, &head, receipt.derived.bytes)?;
        let source = s.source(
            &head.generation_id,
            Path::new(&receipt.source.path),
            &|| Ok(()),
        )?;
        publish_fixture(
            &source,
            &receipt,
            codec_request(),
            receipt.derived.bytes,
            &|| {
                if reached(&db, &head, &phase)? {
                    let marker = root.join("handoff.json");
                    fs::write(
                        &marker,
                        serde_json::to_vec(
                            &serde_json::json!({"test":TEST,"phase":phase,"pid":std::process::id()}),
                        )?,
                    )?;
                    fs::File::open(&marker)?.sync_all()?;
                    loop {
                        std::thread::park();
                    }
                }
                Ok(())
            },
        )?;
        bail!("child completed without reaching its requested publication handoff");
    }
    for phase in [
        "intent",
        "owned_empty",
        "copy_prefix",
        "two_names",
        "installed",
        "committed",
    ] {
        let root = tempfile::tempdir()?;
        let db = Database::create(root.path(), &ProjectConfig::default())?;
        let head = publish(&db)?;
        let original = frozen_science(&db, &head.generation_id)?;
        let receipt = fixture_candidate(&db, &head, &vec![b'x'; SIZE])?;
        let mut child = Command::new(std::env::current_exe()?)
            .args([
                "--exact",
                &format!("representation_publication_crash::{TEST}"),
                "--nocapture",
            ])
            .env("RNAA_REPRESENTATION_CRASH_ROOT", root.path())
            .env("RNAA_REPRESENTATION_CRASH_PHASE", phase)
            .stdout(Stdio::null())
            .stderr(Stdio::inherit())
            .spawn()?;
        let marker = root.path().join("handoff.json");
        let deadline = Instant::now() + Duration::from_secs(30);
        while !marker.exists() {
            if let Some(status) = child.try_wait()? {
                bail!("publication child exited before {phase}: {status}");
            }
            if Instant::now() > deadline {
                child.kill()?;
                child.wait()?;
                bail!("publication child did not reach {phase} within its test deadline");
            }
            std::thread::sleep(Duration::from_millis(10));
        }
        let marker_value: serde_json::Value = serde_json::from_slice(&fs::read(marker)?)?;
        assert_eq!(marker_value["phase"], phase);
        assert_eq!(marker_value["pid"], child.id());
        let existing = operation(head.payload_path.parent().unwrap())?;
        let inode = existing
            .as_ref()
            .and_then(|d| {
                d.join("values.h5")
                    .metadata()
                    .or_else(|_| d.join("values.part").metadata())
                    .ok()
            })
            .map(|m| m.ino());
        child.kill()?;
        let status = child.wait()?;
        assert_eq!(status.signal(), Some(9));
        assert_eq!(frozen_science(&db, &head.generation_id)?, original);
        assert_eq!(
            db.generation_head(OutputGroup::De, db.project_id())?
                .as_ref(),
            Some(&head)
        );
        assert!(db.verify_generation_head(&head)?);
        let resources = resources(root.path())?;
        let s = admitted(&db, &resources, &head, receipt.derived.bytes)?;
        let source = s.source(
            &head.generation_id,
            Path::new(&receipt.source.path),
            &|| Ok(()),
        )?;
        let published = publish_fixture(
            &source,
            &receipt,
            codec_request(),
            receipt.derived.bytes,
            &|| Ok(()),
        )?;
        assert_eq!(
            fs::read(&published.conversion().derived.path)?,
            vec![b'x'; SIZE]
        );
        if let Some(inode) = inode {
            assert_eq!(
                Path::new(&published.conversion().derived.path)
                    .metadata()?
                    .ino(),
                inode
            );
        }
        drop(source);
        drop(s);
        assert_eq!(resources.pool().snapshot()?.cpu_threads, 0);
        let s = support::session(&db, &resources)?;
        let source = s.source(
            &head.generation_id,
            Path::new(&receipt.source.path),
            &|| Ok(()),
        )?;
        source
            .published(published.operation_id(), &|| Ok(()))?
            .context("recovered publication missing")?
            .verify(&|| Ok(()))?;
        let count: i64 = rusqlite::Connection::open(db.path())?.query_row(
            "SELECT COUNT(*) FROM generation_representations",
            [],
            |r| r.get(0),
        )?;
        assert_eq!(count, 1);
        assert_eq!(frozen_science(&db, &head.generation_id)?, original);
    }
    Ok(())
}
