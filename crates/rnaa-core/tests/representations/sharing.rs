//! Protocol fixtures exercise real ownership and recovery, without claiming HDF5
//! semantics. Codec and scientific qualification remain separate.
use super::{storage_support::*, support::*};
use anyhow::{Context, Result, bail};
use rnaa_core::{
    Database, ProjectConfig,
    generations::{GenerationGcOptions, GenerationHead, representations::PublishedRepresentation},
    resources::{ExecutionResources, ReservationOwner, ResourceConfig},
    shared_store::{GcOptions, SharedStore},
};
use rusqlite::{Connection, OptionalExtension};
use std::{
    fs,
    path::{Path, PathBuf},
};

fn blob_path(store: &SharedStore, sha: &str) -> PathBuf {
    store
        .root()
        .join("blobs/sha256")
        .join(&sha[..2])
        .join(&sha[2..4])
        .join(sha)
}

fn config(root: &Path) -> ResourceConfig {
    ResourceConfig {
        pool_root: root.join("pool").display().to_string(),
        cpu_threads: 2,
        memory_mb: 1024,
        disk_headroom_mb: 0,
        wait_seconds: 2,
    }
}
fn local(db: &Database, bytes: &[u8]) -> Result<(GenerationHead, PublishedRepresentation)> {
    let head = publish(db)?;
    let receipt = fixture_candidate(db, &head, bytes)?;
    let resources = resources(db.path().parent().unwrap())?;
    let s = admitted(db, &resources, &head, receipt.derived.bytes)?;
    let source = s.source(
        &head.generation_id,
        Path::new(&receipt.source.path),
        &|| Ok(()),
    )?;
    let representation = publish_fixture(
        &source,
        &receipt,
        codec_request(),
        receipt.derived.bytes,
        &|| Ok(()),
    )?;
    Ok((head, representation))
}
fn collect() -> GcOptions {
    GcOptions {
        apply: true,
        purge_expired: true,
        trash_days: 0,
    }
}
fn project_state(db: &Database) -> Result<Option<String>> {
    Ok(Connection::open(db.path())?
        .query_row(
            "SELECT state FROM generation_shared_representations",
            [],
            |r| r.get(0),
        )
        .optional()?)
}
fn owner_state(store: &SharedStore) -> Result<Option<String>> {
    Ok(Connection::open(store.root().join("catalog.sqlite3"))?
        .query_row("SELECT state FROM owners", [], |r| r.get(0))
        .optional()?)
}
fn pool(root: &Path) -> Result<ExecutionResources> {
    ExecutionResources::open(
        &config(root),
        ReservationOwner {
            project_root: fs::canonicalize(root)?,
            attempt_id: "sharing-observer".into(),
            stage: "sharing-test".into(),
            run_accession: None,
        },
    )
}

#[test]
fn sharing_is_idempotent_preserves_science_and_retains_only_report_memory() -> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let (head, local) = local(&db, b"Controlled sharing fixture, no scientific semantics")?;
    let original = frozen_science(&db, &head.generation_id)?;
    let physical = Path::new(&local.conversion().derived.path);
    let before = fs::metadata(physical)?;
    let config = config(root.path());
    let target = root.path().join("shared");
    let first = db.share_representation(local.operation_id(), &target, &config, &|| Ok(()))?;
    assert!(!first.report().busy);
    let shared = first
        .report()
        .representation
        .as_ref()
        .context("sharing result absent")?;
    assert_eq!(shared.physical(), &local.conversion().derived);
    assert_eq!(shared.generation_id(), head.generation_id);
    assert_eq!(shared.shared_root(), fs::canonicalize(&target)?);
    let store = SharedStore::open(&target)?;
    let global = blob_path(&store, &shared.physical().checksum);
    assert_eq!(fs::read(&global)?, fs::read(physical)?);
    assert!(fs::metadata(&global)?.permissions().readonly());
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        assert_eq!(
            (before.dev(), before.ino()),
            (fs::metadata(physical)?.dev(), fs::metadata(physical)?.ino())
        );
        assert_ne!(
            (before.dev(), before.ino()),
            (fs::metadata(&global)?.dev(), fs::metadata(&global)?.ino())
        );
        assert_eq!(fs::metadata(&global)?.nlink(), 1);
    }
    let observer = pool(root.path())?;
    let usage = observer.pool().snapshot()?;
    assert_eq!(usage.cpu_threads, 0, "returned report retains CPU");
    assert!(
        usage.memory_bytes > 0,
        "returned report has no memory allowance"
    );
    assert!(
        usage
            .reservations
            .iter()
            .all(|r| r.requested.disks.is_empty())
    );
    let owner: (String, String) = Connection::open(target.join("catalog.sqlite3"))?.query_row(
        "SELECT authority,authority_sha256 FROM owners",
        [],
        |r| Ok((r.get(0)?, r.get(1)?)),
    )?;
    assert_eq!(owner.0, "REPRESENTATION");
    assert_eq!(owner.1.len(), 64);
    assert_eq!(project_state(&db)?.as_deref(), Some("COMMITTED"));
    assert_eq!(owner_state(&store)?.as_deref(), Some("COMMITTED"));
    let again = db.share_representation(local.operation_id(), &target, &config, &|| Ok(()))?;
    assert_eq!(again.report().representation.as_ref(), Some(shared));
    assert_eq!(store.gc(collect())?.entries[0].action, "held_owned");
    assert!(
        db.share_representation(
            local.operation_id(),
            &root.path().join("another-store"),
            &config,
            &|| Ok(())
        )
        .is_err()
    );
    assert_eq!(frozen_science(&db, &head.generation_id)?, original);
    assert_eq!(
        local
            .source()
            .producer_tool_versions()
            .get("rsdeseq2")
            .map(String::as_str),
        Some("0.4.0")
    );
    assert!(local.conversion().source.matches_file()?);
    drop(again);
    drop(first);
    assert_eq!(observer.pool().snapshot()?.memory_bytes, 0);
    Ok(())
}

#[test]
fn cancellation_at_real_handoffs_retains_owners_and_retry_finishes_same_operation() -> Result<()> {
    for phase in ["intent", "global-copy", "global-ready", "project-commit"] {
        let root = tempfile::tempdir()?;
        let db = Database::create(root.path(), &ProjectConfig::default())?;
        let (head, local) = local(&db, b"Controlled cancellation fixture")?;
        let original = frozen_science(&db, &head.generation_id)?;
        let store = SharedStore::open(&root.path().join("shared"))?;
        let blob = blob_path(&store, &local.conversion().derived.checksum);
        let result = db.share_representation(
            local.operation_id(),
            store.root(),
            &config(root.path()),
            &|| {
                let state = project_state(&db)?;
                let interrupted = match phase {
                    "intent" => state.as_deref() == Some("PREPARED"),
                    "global-copy" => state.as_deref() == Some("PREPARED") && blob.is_file(),
                    "global-ready" => {
                        state.as_deref() == Some("PREPARED")
                            && blob.is_file()
                            && Connection::open(store.root().join("catalog.sqlite3"))?.query_row(
                                "SELECT COUNT(*) FROM blob_copies",
                                [],
                                |r| r.get::<_, i64>(0),
                            )? == 0
                    }
                    "project-commit" => state.as_deref() == Some("COMMITTED"),
                    _ => unreachable!(),
                };
                if interrupted {
                    bail!("controlled sharing cancellation at {phase}");
                }
                Ok(())
            },
        );
        assert!(
            format!("{:#}", result.err().context("sharing did not interrupt")?)
                .contains("controlled sharing cancellation"),
            "{phase}"
        );
        assert_eq!(
            pool(root.path())?.pool().snapshot()?.memory_bytes,
            0,
            "{phase}"
        );
        assert_eq!(
            project_state(&db)?.as_deref(),
            Some(if phase == "project-commit" {
                "COMMITTED"
            } else {
                "PREPARED"
            })
        );
        if phase == "intent" {
            assert!(owner_state(&store)?.is_none());
            assert!(!blob.exists());
        } else {
            assert_eq!(owner_state(&store)?.as_deref(), Some("PREPARED"));
            let report = store.gc(collect())?;
            assert_eq!(
                report.entries[0].action,
                if phase == "global-copy" {
                    "held_copy"
                } else {
                    "held_owned"
                }
            );
            assert_eq!(
                owner_state(&store)?.as_deref(),
                Some(if phase == "project-commit" {
                    "COMMITTED"
                } else {
                    "PREPARED"
                })
            );
            assert!(blob.exists());
        }
        let resumed = db.share_representation(
            local.operation_id(),
            store.root(),
            &config(root.path()),
            &|| Ok(()),
        )?;
        assert_eq!(
            resumed
                .report()
                .representation
                .as_ref()
                .unwrap()
                .operation_id(),
            local.operation_id()
        );
        assert_eq!(owner_state(&store)?.as_deref(), Some("COMMITTED"));
        assert_eq!(project_state(&db)?.as_deref(), Some("COMMITTED"));
        assert_eq!(frozen_science(&db, &head.generation_id)?, original);
    }
    Ok(())
}

#[test]
fn shared_ownership_is_released_only_after_verified_generation_purge() -> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let (head, local) = local(&db, b"Controlled derived retirement fixture")?;
    let target = root.path().join("shared");
    drop(
        db.share_representation(local.operation_id(), &target, &config(root.path()), &|| {
            Ok(())
        })?,
    );
    let store = SharedStore::open(&target)?;
    let blob = blob_path(&store, &local.conversion().derived.checksum);
    publish(&db)?;
    let options = GenerationGcOptions {
        apply: true,
        purge_expired: false,
        trash_days: 0,
    };
    let report = db.generation_gc(options)?;
    assert!(report.errors.is_empty(), "{:?}", report.errors);
    assert!(!Path::new(&local.conversion().derived.path).exists());
    assert_eq!(store.gc(collect())?.entries[0].action, "held_owned");
    db.generation_restore(&head.generation_id)?;
    assert!(local.conversion().derived.matches_file()?);
    assert_eq!(store.gc(collect())?.entries[0].action, "held_owned");
    assert!(db.generation_gc(options)?.errors.is_empty());
    assert!(
        db.generation_gc(GenerationGcOptions {
            purge_expired: true,
            ..options
        })?
        .errors
        .is_empty()
    );
    assert!(!head.payload_path.parent().unwrap().exists());
    let report = store.gc(collect())?;
    assert!(report.errors.is_empty(), "{:?}", report.errors);
    assert_eq!(report.entries[0].owners, 0);
    assert_eq!(report.entries[0].action, "trash");
    assert!(!blob.exists());
    Ok(())
}

#[path = "sharing/admission.rs"]
mod admission;
#[path = "sharing/authority.rs"]
mod authority;
