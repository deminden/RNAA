use super::support::*;
use rnaa_core::{
    generations::GenerationStorePin,
    resources::{ExecutionResources, ReservationOwner, ResourcePool, ResourceRequest},
};
use std::cell::{Cell, RefCell};

fn competitor(config: &ResourceConfig, root: &Path) -> Result<ExecutionResources> {
    ExecutionResources::open(
        config,
        ReservationOwner {
            project_root: fs::canonicalize(root)?,
            attempt_id: uuid::Uuid::new_v4().to_string(),
            stage: "competitor".into(),
            run_accession: None,
        },
    )
}
fn cpu() -> ResourceRequest {
    ResourceRequest {
        cpu_threads: 1,
        memory_bytes: 4096,
        disks: vec![],
    }
}

#[test]
fn inspection_capacity_failure_and_cancellation_leave_science_and_storage_untouched() -> Result<()>
{
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    publish(&db, OutputGroup::De)?;
    let original = frozen(&db)?;
    let store = root.path().join("global");
    let mut config = resources(root.path());
    config.memory_mb = 1;
    let error = db
        .migrate_retained_views(&store, &[], true, &config, &|| Ok(()))
        .err()
        .expect("metadata cannot fit in 1 MiB");
    assert!(format!("{error:#}").contains("exceeds its own CPU or memory capacity"));
    assert!(associations(&db)?.is_empty());
    assert!(!store.exists());
    config.memory_mb = 512;
    let other = competitor(&config, root.path())?;
    let blocker = other.reserve("block", cpu(), &|| Ok(()))?;
    let calls = Cell::new(0);
    let error = db
        .migrate_retained_views(&store, &[], true, &config, &|| {
            calls.set(calls.get() + 1);
            let usage = other.pool().snapshot()?;
            assert_eq!(
                usage.reservations.len(),
                1,
                "waiting migration retained a partial allowance"
            );
            assert_eq!(usage.cpu_threads, 1);
            let pin =
                GenerationStorePin::acquire(db.path(), "check waiting maintenance is unlocked")?;
            drop(pin);
            if calls.get() >= 4 {
                anyhow::bail!("cancelled while waiting for inspection");
            }
            Ok(())
        })
        .err()
        .expect("cancellation must be returned");
    assert!(format!("{error:#}").contains("cancelled while waiting for inspection"));
    assert!(calls.get() >= 4);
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
        let root = tempfile::tempdir()?;
        let db = Database::create(root.path(), &ProjectConfig::default())?;
        let head = publish(&db, OutputGroup::De)?;
        let original = frozen(&db)?;
        let store = root.path().join("global");
        let config = resources(root.path());
        let other = competitor(&config, root.path())?;
        let pool = ResourcePool::open(Path::new(&config.pool_root))?;
        let config_path = root.path().join("rnaa.toml");
        ProjectConfig::default().save(&config_path)?;
        let prior_config = fs::read(&config_path)?;
        let seen_inspect = Cell::new(false);
        let blocker = RefCell::new(None);
        let waits = Cell::new(0);
        let changed = Cell::new(false);
        let error=db.migrate_retained_views(&store,&[],true,&config,&||{
            let usage=pool.snapshot()?;
            if usage.reservations.iter().any(|r|r.owner.stage=="retained_views.inspect") {
                seen_inspect.set(true);
            } else if seen_inspect.get() && !changed.get()
                && !usage.reservations.iter().any(|r|r.owner.stage=="retained_views.execute") {
                if blocker.borrow().is_none() {
                    *blocker.borrow_mut()=Some(other.reserve("block",cpu(),&||Ok(()))?);
                }
                waits.set(waits.get()+1);
                assert_eq!(pool.snapshot()?.reservations.len(),1,"migration retained inspection state during execution wait");
                let pin=GenerationStorePin::acquire(db.path(),"execution wait must release maintenance lock")?;
                drop(pin);
                if waits.get()==2 {
                    changed.set(true);
                    match change {
                        "payload"=>{
                            let path=head.payload_path.join("de/private.tsv");
                            let mut bytes=fs::read(&path)?; bytes[0]^=1; fs::write(path,bytes)?;
                        },
                        "catalog"=>{
                            // Same length and decoded file identities, different
                            // raw original registry authority.
                            let conn=Connection::open(db.path())?;
                            conn.execute("UPDATE artifact_generations SET artifacts_json=replace(artifacts_json,'+00:00','-00:00') WHERE generation_id=?1",[&head.generation_id])?;
                        },
                        "config"=>{
                            let mut bytes=prior_config.clone();
                            let i=bytes.iter().position(|b|*b==b'\n').unwrap(); bytes[i]=b' ';
                            fs::write(&config_path,bytes)?;
                        },
                        "cancel"=>anyhow::bail!("cancelled during execution admission"),
                        _=>unreachable!(),
                    }
                    blocker.borrow_mut().take();
                }
            }
            Ok(())
        }).err().expect("changed authority or cancellation must stop publication");
        assert!(
            seen_inspect.get() && changed.get() && waits.get() >= 2,
            "{change}: {error:#}"
        );
        assert!(!store.exists(), "{change}: {error:#}");
        let expected = match change {
            "payload" => "fails its original seal/lineage verification",
            "catalog" | "config" => "migration plan changed after admission",
            "cancel" => "cancelled during execution admission",
            _ => unreachable!(),
        };
        assert!(
            format!("{error:#}").contains(expected),
            "{change}: {error:#}"
        );
        assert!(associations(&db)?.is_empty());
        if change != "catalog" {
            assert_eq!(frozen(&db)?, original);
        }
        if change != "config" {
            assert_eq!(fs::read(&config_path)?, prior_config);
        }
        blocker.borrow_mut().take();
        assert!(pool.snapshot()?.reservations.is_empty());
    }
    Ok(())
}

#[test]
fn a_live_reader_or_worker_excludes_retained_migration() -> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    publish(&db, OutputGroup::De)?;
    let config = resources(root.path());
    let store = root.path().join("global");
    let pin = GenerationStorePin::acquire(db.path(), "live consumer")?;
    let blocked = db.migrate_retained_views(&store, &[], true, &config, &|| Ok(()))?;
    assert!(blocked.report().busy);
    drop(blocked);
    drop(pin);
    let mut worker =
        JobLease::try_acquire(&db, rnaa_core::jobs::JobStage::Deseq2, None, &[])?.unwrap();
    let blocked = db.migrate_retained_views(&store, &[], true, &config, &|| Ok(()))?;
    assert!(blocked.report().busy);
    assert!(
        worker
            .database()
            .migrate_retained_views(&store, &[], true, &config, &|| Ok(()))
            .is_err()
    );
    drop(blocked);
    worker.finish(JobOutcome::Succeeded, None)?;
    assert!(!store.exists());
    assert!(associations(&db)?.is_empty());
    Ok(())
}
