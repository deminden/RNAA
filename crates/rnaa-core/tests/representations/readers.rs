//! Actual read exclusion/ownership protocols with clearly labelled storage bytes.
//! Canonical HDF5 semantics and production export are tested in stages/CLI suites.
use super::local_fixture::local;
use super::{storage_support::*, support::*};
use anyhow::{Context, Result};
use rnaa_core::{
    Database, ProjectConfig,
    generations::{
        GenerationGcOptions, GenerationHead,
        representations::{
            PublishedRepresentation, RepresentationReadOutcome, RepresentationReadSession,
        },
    },
    resources::{ExecutionResources, ResourceConfig, ResourceRequest},
    shared_store::{GcOptions, SharedStore},
};
use rusqlite::Connection;
use std::{fs, path::Path, sync::Arc};
struct Fixture {
    root: tempfile::TempDir,
    db: Database,
    head: GenerationHead,
    local: PublishedRepresentation,
    store: SharedStore,
    resources: ExecutionResources,
}
fn fixture() -> Result<Fixture> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let (head, local) = local(
        &db,
        b"Controlled reader protocol fixture, not scientific HDF5",
    )?;
    let config = ResourceConfig {
        pool_root: root.path().join("pool").display().to_string(),
        cpu_threads: 2,
        memory_mb: 1024,
        disk_headroom_mb: 0,
        wait_seconds: 1,
    };
    let store = SharedStore::open(&root.path().join("shared"))?;
    drop(db.share_representation(local.operation_id(), store.root(), &config, &|| Ok(()))?);
    let resources = resources(root.path())?;
    Ok(Fixture {
        root,
        db,
        head,
        local,
        store,
        resources,
    })
}
fn reader(f: &Fixture, mut extra: ResourceRequest) -> Result<RepresentationReadSession> {
    let metadata =
        f.db.representation_read_metadata_plan()?
            .context("fixture representation metadata missing")?;
    extra.disks.push(rnaa_core::resources::DiskRequest {
        path: f.root.path().into(),
        bytes: 64 * 1024,
    });
    let work = Arc::new(
        f.resources
            .reserve("reader", metadata.with_work(extra)?, &|| Ok(()))?,
    );
    f.db.representation_read_session(metadata, work, &|| Ok(()))?
        .context("unexpected project reader contention")
}
fn choose(f: &Fixture) -> Result<rnaa_core::generations::representations::RepresentationReadPlan> {
    reader(f, ResourceRequest::default())?
        .plan_selection(&f.head.generation_id, &f.local.conversion().source, &|| {
            Ok(())
        })?
        .context("durable conversion was not selected")
}
fn gc() -> GcOptions {
    GcOptions {
        apply: true,
        purge_expired: true,
        trash_days: 0,
    }
}

#[test]
fn shared_readers_keep_logical_identity_and_real_project_and_blob_exclusion() -> Result<()> {
    let f = fixture()?;
    let original = frozen_science(&f.db, &f.head.generation_id)?;
    let plan = choose(&f)?;
    assert_eq!(plan.original(), &f.local.conversion().source);
    assert_ne!(plan.original().path, plan.physical().path);
    assert!(Path::new(&plan.physical().path).extension().is_none());
    let one = reader(&f, plan.pin_request())?;
    let two = reader(&f, plan.pin_request())?;
    let RepresentationReadOutcome::Ready(first) = one.select_plan(&plan, &|| Ok(()))? else {
        anyhow::bail!("first reader not ready")
    };
    let RepresentationReadOutcome::Ready(second) = two.select_plan(&plan, &|| Ok(()))? else {
        anyhow::bail!("second reader not ready")
    };
    assert_eq!(first.original(), &f.local.conversion().source);
    assert_eq!(
        one.plan_selection_for_path(Path::new(&plan.original().path), &|| Ok(()))?,
        Some(plan.clone())
    );
    assert_eq!(first.physical(), second.physical());
    assert_eq!(
        fs::read(&first.physical().path)?,
        fs::read(&f.local.conversion().derived.path)?
    );
    assert!(
        f.db.generation_gc(GenerationGcOptions {
            apply: true,
            purge_expired: true,
            trash_days: 0
        })?
        .busy
    );
    assert_eq!(f.store.gc(gc())?.entries[0].action, "held_busy");
    drop(first);
    drop(one);
    assert_eq!(f.store.gc(gc())?.entries[0].action, "held_busy");
    second.verify(&|| Ok(()))?;
    drop(second);
    drop(two);
    assert_eq!(f.store.gc(gc())?.entries[0].action, "held_owned");
    assert_eq!(frozen_science(&f.db, &f.head.generation_id)?, original);
    assert_eq!(f.resources.pool().snapshot()?.memory_bytes, 0);
    Ok(())
}

#[test]
fn path_lookup_cannot_hide_a_damaged_association_by_changing_its_source_column() -> Result<()> {
    let f = fixture()?;
    let plan = choose(&f)?;
    let conn = Connection::open(f.db.path())?;
    conn.execute(
        "UPDATE generation_representations SET source_path=source_path || '.renamed'",
        [],
    )?;
    let read = reader(&f, ResourceRequest::default())?;
    let error = read
        .plan_selection_for_path(Path::new(&plan.original().path), &|| Ok(()))
        .unwrap_err();
    assert!(format!("{error:#}").contains("catalog key differs from its descriptor"));
    assert!(plan.original().matches_file()?);
    Ok(())
}

#[test]
fn path_lookup_cannot_hide_a_damaged_association_by_changing_its_generation_column() -> Result<()> {
    let f = fixture()?;
    let plan = choose(&f)?;
    let other = super::support::publish(&f.db)?;
    Connection::open(f.db.path())?.execute(
        "UPDATE generation_representations SET generation_id=?1",
        [&other.generation_id],
    )?;
    let read = reader(&f, ResourceRequest::default())?;
    let error = read
        .plan_selection_for_path(Path::new(&plan.original().path), &|| Ok(()))
        .unwrap_err();
    assert!(format!("{error:#}").contains("catalog key differs from its descriptor"));
    assert_eq!(
        Connection::open(f.db.path())?.query_row(
            "SELECT generation_id FROM generation_representations",
            [],
            |r| r.get::<_, String>(0)
        )?,
        other.generation_id
    );
    assert!(plan.original().matches_file()?);
    drop(read);
    assert!(f.resources.pool().snapshot()?.reservations.is_empty());
    Ok(())
}

#[test]
fn a_catalog_removed_after_reader_admission_cannot_become_original_fallback() -> Result<()> {
    let f = fixture()?;
    let plan = choose(&f)?;
    let conn = Connection::open(f.db.path())?;
    conn.execute("DELETE FROM generation_shared_representations", [])?;
    let read = reader(&f, ResourceRequest::default())?;
    conn.execute_batch("DROP TABLE generation_representations")?;
    let error = read
        .plan_selection_for_path(Path::new(&plan.original().path), &|| Ok(()))
        .unwrap_err();
    assert!(format!("{error:#}").contains("catalog and migration authority differ"));
    assert!(plan.original().matches_file()?);
    Ok(())
}

#[test]
fn busy_blob_returns_without_waiting_or_creating_a_reader_record() -> Result<()> {
    let f = fixture()?;
    let plan = choose(&f)?;
    let hash = &plan.physical().checksum;
    let lock = fs::OpenOptions::new()
        .read(true)
        .write(true)
        .open(f.store.root().join(".locks").join(format!("{hash}.lock")))?;
    lock.try_lock()?;
    let read = reader(&f, plan.pin_request())?;
    let started = std::time::Instant::now();
    let RepresentationReadOutcome::Busy(wait) = read.select_plan(&plan, &|| Ok(()))? else {
        anyhow::bail!("contending writer did not produce a nonblocking wait")
    };
    assert!(started.elapsed() < std::time::Duration::from_secs(2));
    drop(read);
    assert_eq!(f.resources.pool().snapshot()?.cpu_threads, 0);
    let waiting = f
        .resources
        .reserve("reader-wait", wait.request(), &|| Ok(()))?;
    assert_eq!(f.resources.pool().snapshot()?.cpu_threads, 0);
    assert!(!wait.available(&|| Ok(()))?);
    // Wait state itself holds neither project exclusion nor a full CPU claim.
    drop(super::support::session(&f.db, &f.resources)?);
    assert_eq!(
        Connection::open(f.store.root().join("catalog.sqlite3"))?.query_row(
            "SELECT COUNT(*) FROM pins",
            [],
            |r| r.get::<_, i64>(0)
        )?,
        0
    );
    drop(lock);
    assert!(wait.available(&|| Ok(()))?);
    drop(waiting);
    let read = reader(&f, plan.pin_request())?;
    assert!(matches!(
        read.select_plan(&plan, &|| Ok(()))?,
        RepresentationReadOutcome::Ready(_)
    ));
    Ok(())
}

#[test]
fn damaged_global_authority_cannot_fall_back_to_matching_healthy_local_data() -> Result<()> {
    for mode in [
        "missing-owner",
        "mistagged-owner",
        "wrong-owner-digest",
        "future-catalog",
        "missing-catalog",
        "missing-lock",
        "global-bytes",
    ] {
        let f = fixture()?;
        let plan = choose(&f)?;
        let path = Path::new(&plan.physical().path);
        let catalog = f.store.root().join("catalog.sqlite3");
        let conn = Connection::open(&catalog)?;
        match mode {
            "missing-owner" => {
                conn.execute("DELETE FROM owners", [])?;
            }
            "mistagged-owner" => {
                conn.execute(
                    "UPDATE owners SET authority='ARTIFACT',authority_sha256=NULL",
                    [],
                )?;
            }
            "wrong-owner-digest" => {
                conn.execute("UPDATE owners SET authority_sha256=?1", ["f".repeat(64)])?;
            }
            "future-catalog" => conn.pragma_update(None, "user_version", 6)?,
            "missing-catalog" => {
                drop(conn);
                fs::rename(&catalog, f.root.path().join("saved-catalog.sqlite3"))?;
            }
            "missing-lock" => fs::remove_file(
                f.store
                    .root()
                    .join(".locks")
                    .join(format!("{}.lock", plan.physical().checksum)),
            )?,
            "global-bytes" => {
                #[cfg(unix)]
                {
                    use std::os::unix::fs::PermissionsExt;
                    fs::set_permissions(path, fs::Permissions::from_mode(0o600))?;
                }
                let mut bytes = fs::read(path)?;
                bytes[0] ^= 1;
                fs::write(path, bytes)?;
                let mut permissions = fs::metadata(path)?.permissions();
                permissions.set_readonly(true);
                fs::set_permissions(path, permissions)?;
            }
            _ => unreachable!(),
        }
        let before = fs::read(path)?;
        let read = reader(&f, plan.pin_request())?;
        assert!(read.select_plan(&plan, &|| Ok(())).is_err(), "{mode}");
        assert_eq!(fs::read(path)?, before, "{mode}");
        assert!(f.local.conversion().derived.matches_file()?, "{mode}");
        assert!(f.local.conversion().source.matches_file()?, "{mode}");
        if mode == "missing-catalog" {
            assert!(!catalog.exists());
        }
        if mode == "missing-lock" {
            assert!(
                !f.store
                    .root()
                    .join(".locks")
                    .join(format!("{}.lock", plan.physical().checksum))
                    .exists()
            );
        }
    }
    Ok(())
}

#[test]
fn read_only_pin_accepts_project_committed_handoff_without_finalizing_owner() -> Result<()> {
    let f = fixture()?;
    let plan = choose(&f)?;
    let conn = Connection::open(f.store.root().join("catalog.sqlite3"))?;
    conn.execute("UPDATE owners SET state='PREPARED'", [])?;
    let read = reader(&f, plan.pin_request())?;
    let RepresentationReadOutcome::Ready(view) = read.select_plan(&plan, &|| Ok(()))? else {
        anyhow::bail!("durable project handoff could not be read")
    };
    view.verify(&|| Ok(()))?;
    assert_eq!(
        conn.query_row("SELECT state FROM owners", [], |r| r.get::<_, String>(0))?,
        "PREPARED"
    );
    drop(view);
    drop(read);
    assert_eq!(f.store.gc(gc())?.entries[0].action, "held_owned");
    assert_eq!(
        conn.query_row("SELECT state FROM owners", [], |r| r.get::<_, String>(0))?,
        "COMMITTED"
    );
    Ok(())
}
