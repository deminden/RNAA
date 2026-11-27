use super::support::*;
use rnaa_storage::{
    error::{Condition, condition},
    generations::GenerationStorePin,
    resources::{ExecutionResources, ReservationOwner, ResourcePool, ResourceRequest},
};
use std::{
    sync::{
        Mutex,
        atomic::{AtomicBool, AtomicUsize, Ordering::Relaxed},
    },
    time::Duration,
};

fn competitor(config: &ResourceConfig, root: &Path) -> Result<ExecutionResources> {
    ExecutionResources::open(
        config,
        ReservationOwner::new(
            fs::canonicalize(root)?,
            "competitor",
            uuid::Uuid::new_v4().to_string(),
            None,
        ),
    )
}
fn cpu() -> ResourceRequest {
    ResourceRequest::compute(1, 4096)
}

#[test]
fn inspection_capacity_failure_and_cancellation_leave_science_and_storage_untouched() -> Result<()>
{
    let (root, db) = temporary_project()?;
    publish(&db, OutputGroup::De)?;
    let original = frozen(&db)?;
    let store = root.path().join("global");
    let mut config = resources(root.path());
    config.memory_mb = 1;
    let error = db
        .migrate_retained_views(&store, &[], true, &config, &Fence::never())
        .err()
        .expect("metadata cannot fit in 1 MiB");
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    assert!(associations(&db)?.is_empty());
    assert!(!store.exists());
    config.memory_mb = 512;
    let other = competitor(&config, root.path())?;
    let blocker = other.reserve("block", cpu(), &rnaa_storage::Fence::never())?;
    let calls = AtomicUsize::new(0);
    let probe = || {
        let checked = calls.fetch_add(1, Relaxed) + 1;
        let usage = other.pool().snapshot()?;
        assert_eq!(
            usage.reservations.len(),
            1,
            "waiting migration retained a partial allowance"
        );
        assert_eq!(usage.cpu_threads, 1);
        let pin = GenerationStorePin::acquire(db.path(), &Fence::never())?;
        drop(pin);
        if checked >= 4 {
            return Err(Condition::Cancelled.into());
        }
        Ok(())
    };
    let fence = Fence::with_interval(&probe, Duration::ZERO);
    let error = db
        .migrate_retained_views(&store, &[], true, &config, &fence)
        .err()
        .expect("cancellation must be returned");
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    assert!(calls.load(Relaxed) >= 4);
    assert!(!store.exists());
    assert!(associations(&db)?.is_empty());
    assert_eq!(frozen(&db)?, original);
    drop(blocker);
    assert!(other.pool().snapshot()?.reservations.is_empty());
    Ok(())
}

#[test]
fn waiting_execution_rejects_changed_payload_catalog_and_config_before_publication() -> Result<()> {
    for change in ["payload", "catalog", "config", "cancel"] {
        let (root, db) = temporary_project()?;
        let head = publish(&db, OutputGroup::De)?;
        let original = frozen(&db)?;
        let store = root.path().join("global");
        let config = resources(root.path());
        let other = competitor(&config, root.path())?;
        let pool = ResourcePool::open(Path::new(&config.pool_root))?;
        let config_path = root.path().join("rnaa.toml");
        ProjectConfig::default().save(&config_path)?;
        let prior_config = fs::read(&config_path)?;
        let seen_inspect = AtomicBool::new(false);
        let blocker = Mutex::new(None);
        let waits = AtomicUsize::new(0);
        let changed = AtomicBool::new(false);
        let probe = || {
            let usage = pool.snapshot()?;
            if usage
                .reservations
                .iter()
                .any(|r| r.owner.stage == "retained_views.inspect")
            {
                seen_inspect.store(true, Relaxed);
            } else if seen_inspect.load(Relaxed)
                && !changed.load(Relaxed)
                && !usage
                    .reservations
                    .iter()
                    .any(|r| r.owner.stage == "retained_views.execute")
            {
                let mut blocker = blocker.lock().unwrap();
                if blocker.is_none() {
                    *blocker =
                        Some(other.reserve("block", cpu(), &rnaa_storage::Fence::never())?);
                }
                let checked = waits.fetch_add(1, Relaxed) + 1;
                assert_eq!(
                    pool.snapshot()?.reservations.len(),
                    1,
                    "migration retained inspection state during execution wait"
                );
                let pin = GenerationStorePin::acquire(db.path(), &Fence::never())?;
                drop(pin);
                if checked == 2 {
                    changed.store(true, Relaxed);
                    match change {
                        "payload" => {
                            let path = head.payload_path.join("de/private.tsv");
                            let permissions = fs::metadata(&path)?.permissions();
                            let mut bytes = fs::read(&path)?;
                            bytes[0] ^= 1;
                            fs::set_permissions(
                                &path,
                                fs::Permissions::from_mode(permissions.mode() | 0o200),
                            )?;
                            fs::write(&path, bytes)?;
                            fs::set_permissions(&path, permissions)?;
                        }
                        "catalog" => {
                            // Same length and decoded file identities, different
                            // raw original registry authority.
                            let conn = Connection::open(db.path())?;
                            conn.execute("UPDATE artifact_generations SET artifacts_json=replace(artifacts_json,'+00:00','-00:00') WHERE generation_id=?1",[&head.generation_id])?;
                        }
                        "config" => {
                            let mut bytes = prior_config.clone();
                            let i = bytes.iter().position(|b| *b == b'\n').unwrap();
                            bytes[i] = b' ';
                            fs::write(&config_path, bytes)?;
                        }
                        "cancel" => return Err(Condition::Cancelled.into()),
                        _ => unreachable!(),
                    }
                    blocker.take();
                }
            }
            Ok(())
        };
        let fence = Fence::with_interval(&probe, Duration::ZERO);
        let error = db
            .migrate_retained_views(&store, &[], true, &config, &fence)
            .err()
            .expect("changed authority or cancellation must stop publication");
        assert!(
            seen_inspect.load(Relaxed) && changed.load(Relaxed) && waits.load(Relaxed) >= 2,
            "{change}: {error:#}"
        );
        assert!(!store.exists(), "{change}: {error:#}");
        let expected = if change == "cancel" {
            Condition::Cancelled
        } else {
            Condition::InputChanged
        };
        assert_eq!(condition(&error), Some(expected), "{change}: {error:#}");
        assert!(associations(&db)?.is_empty());
        if change != "catalog" {
            assert_eq!(frozen(&db)?, original);
        }
        if change != "config" {
            assert_eq!(fs::read(&config_path)?, prior_config);
        }
        drop(blocker);
        assert!(pool.snapshot()?.reservations.is_empty());
    }
    Ok(())
}

#[test]
fn a_live_reader_or_worker_excludes_retained_migration() -> Result<()> {
    let (root, db) = temporary_project()?;
    publish(&db, OutputGroup::De)?;
    let config = resources(root.path());
    let store = root.path().join("global");
    let pin = GenerationStorePin::acquire(db.path(), &Fence::never())?;
    let blocked = db.migrate_retained_views(&store, &[], true, &config, &Fence::never())?;
    assert!(blocked.report().busy);
    drop(blocked);
    drop(pin);
    let mut worker =
        JobLease::try_acquire(&db, rnaa_storage::jobs::JobStage::Deseq2, None, &[])?.unwrap();
    let blocked = db.migrate_retained_views(&store, &[], true, &config, &Fence::never())?;
    assert!(blocked.report().busy);
    assert!(
        worker
            .database()
            .migrate_retained_views(&store, &[], true, &config, &Fence::never())
            .is_err()
    );
    drop(blocked);
    worker.finish(JobOutcome::Succeeded, None)?;
    assert!(!store.exists());
    assert!(associations(&db)?.is_empty());
    Ok(())
}
