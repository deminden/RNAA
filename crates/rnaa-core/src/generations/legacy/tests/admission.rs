use super::*;
use crate::generations::GenerationHead;
use crate::resources::{
    Admission, ReservationOwner, ResourceConfig, ResourcePool, ResourceRequest,
};

fn policy(root: &Path) -> ResourceConfig {
    ResourceConfig {
        pool_root: root.join("pool").display().to_string(),
        cpu_threads: 1,
        memory_mb: 512,
        disk_headroom_mb: 0,
        wait_seconds: 1,
    }
}
fn fixture() -> Result<(tempfile::TempDir, Database, GenerationHead)> {
    let (root, db) = setup()?;
    let source = root.path().join("source");
    fs::write(&source, "source")?;
    let head = publish(
        &db,
        "counts",
        &[ManifestArtifact::snapshot("SOURCE", &source)?],
    )?;
    downgrade(&db, &head, true)?;
    Ok((root, db, head))
}

#[test]
fn admitted_preview_and_apply_preserve_seals_and_hold_only_report_memory() -> Result<()> {
    let (root, db, head) = fixture()?;
    let config = policy(root.path());
    let original = fs::read(head.payload_path.parent().unwrap().join("seal.json"))?;
    let preview = db.import_generation_lineage_with_resources(false, &config, &|| Ok(()))?;
    assert!(preview.report().complete);
    assert_eq!(preview.report().entries[0].action, "import");
    assert!(!root.path().join(".rnaa_support/lineage_imports").exists());
    let pool = ResourcePool::open(Path::new(&config.pool_root))?;
    let snapshot = pool.snapshot()?;
    assert_eq!(snapshot.cpu_threads, 0);
    assert_eq!(snapshot.pending_disk_bytes, 0);
    assert!(snapshot.memory_bytes > 0);
    assert!(
        db.import_generation_lineage(false)?.complete,
        "report must not retain maintenance exclusion"
    );
    drop(preview);
    assert!(pool.snapshot()?.reservations.is_empty());
    let applied = db.import_generation_lineage_with_resources(true, &config, &|| Ok(()))?;
    assert!(applied.report().complete);
    assert_eq!(applied.report().entries[0].action, "imported");
    assert!(db.generation_lineage(&head)?.recorded);
    assert_eq!(
        fs::read(head.payload_path.parent().unwrap().join("seal.json"))?,
        original
    );
    drop(applied);
    assert!(pool.snapshot()?.reservations.is_empty());
    Ok(())
}

#[test]
fn denied_capacity_and_cancelled_wait_leave_no_receipts_or_maintenance_lock() -> Result<()> {
    let (root, db, head) = fixture()?;
    let mut config = policy(root.path());
    config.memory_mb = 1;
    assert!(
        db.import_generation_lineage_with_resources(true, &config, &|| Ok(()))
            .is_err()
    );
    assert!(!root.path().join(".rnaa_support/lineage_imports").exists());
    config.memory_mb = 512;
    let pool = ResourcePool::open(Path::new(&config.pool_root))?;
    let held = match pool.try_reserve(
        config.limits()?,
        ReservationOwner {
            project_root: root.path().into(),
            attempt_id: "blocker".into(),
            stage: "test.memory".into(),
            run_accession: None,
        },
        ResourceRequest {
            memory_bytes: 512 * 1024 * 1024,
            ..Default::default()
        },
    )? {
        Admission::Granted(held) => held,
        Admission::Wait(_) => bail!("unexpected contention"),
    };
    let checks = std::cell::Cell::new(0);
    let error = db
        .import_generation_lineage_with_resources(true, &config, &|| {
            checks.set(checks.get() + 1);
            if checks.get() >= 3 {
                assert!(
                    db.import_generation_lineage(false)?.complete,
                    "waiting held maintenance lock"
                );
                assert_eq!(pool.snapshot()?.reservations.len(), 1);
                bail!("cancelled admission wait");
            }
            Ok(())
        })
        .err()
        .context("expected cancelled wait")?;
    assert!(format!("{error:#}").contains("cancelled admission wait"));
    assert!(!db.generation_lineage(&head)?.recorded);
    assert!(!root.path().join(".rnaa_support/lineage_imports").exists());
    drop(held);
    assert!(pool.snapshot()?.reservations.is_empty());
    Ok(())
}

#[test]
fn cancellation_before_receipt_publication_preserves_unimported_state() -> Result<()> {
    let (root, db, head) = fixture()?;
    let config = policy(root.path());
    let error = db
        .import_generation_lineage_with_resources(true, &config, &|| {
            if root.path().join(".rnaa_support/lineage_imports").exists() {
                bail!("cancelled receipt publication");
            }
            Ok(())
        })
        .err()
        .context("expected cancelled publication")?;
    assert!(format!("{error:#}").contains("cancelled receipt publication"));
    assert!(!db.generation_lineage(&head)?.recorded);
    assert!(
        ResourcePool::open(Path::new(&config.pool_root))?
            .snapshot()?
            .reservations
            .is_empty()
    );
    let applied = db.import_generation_lineage_with_resources(true, &config, &|| Ok(()))?;
    assert!(applied.report().complete);
    Ok(())
}

#[test]
fn receipt_writes_enforce_shared_disk_budget_and_cancel_inside_large_json() -> Result<()> {
    let (root, db, head) = fixture()?;
    assert!(db.import_generation_lineage(true)?.complete);
    let seal = db.committed_seal(&head.generation_id)?.unwrap();
    let mut imported = db.imported_lineage(&seal)?.unwrap();
    let target = root.path().join("limited.json");
    let mut remaining = 1;
    assert!(
        super::super::admission::write_receipt(&target, &imported, &mut remaining, &|| Ok(()))
            .is_err()
    );
    assert!(!target.exists());
    imported.evidence[0].json = "\"".repeat(2 * 1024 * 1024);
    let checks = std::cell::Cell::new(0);
    let mut remaining = 8 * 1024 * 1024;
    let error = super::super::admission::write_receipt(&target, &imported, &mut remaining, &|| {
        checks.set(checks.get() + 1);
        if checks.get() >= 2 {
            bail!("cancelled long receipt");
        }
        Ok(())
    })
    .unwrap_err();
    assert!(format!("{error:#}").contains("cancelled long receipt"));
    assert!(!target.exists());
    assert!(db.generation_lineage(&head)?.recorded);
    Ok(())
}

#[test]
fn catalog_growth_between_phases_rejects_the_old_plan_without_receipts() -> Result<()> {
    let (root, db, head) = fixture()?;
    let config = policy(root.path());
    let pool = ResourcePool::open(Path::new(&config.pool_root))?;
    let inspected = std::cell::Cell::new(false);
    let changed = std::cell::Cell::new(false);
    let error = db
        .import_generation_lineage_with_resources(true, &config, &|| {
            let snapshot = pool.snapshot()?;
            if snapshot
                .reservations
                .iter()
                .any(|reservation| reservation.owner.stage == "lineage_import.inspect")
            {
                inspected.set(true);
            } else if inspected.get() && !changed.get() {
                // A writer can legitimately publish after planning releases
                // maintenance exclusion and before execution obtains capacity.
                changed.set(true);
                publish(&db, "new counts", &[input(&head)?])?;
            }
            Ok(())
        })
        .err()
        .context("expected changed-catalog rejection")?;
    assert!(changed.get());
    assert!(format!("{error:#}").contains("catalog changed during admission"));
    assert!(!db.generation_lineage(&head)?.recorded);
    assert!(!root.path().join(".rnaa_support/lineage_imports").exists());
    assert!(pool.snapshot()?.reservations.is_empty());
    let retried = db.import_generation_lineage_with_resources(true, &config, &|| Ok(()))?;
    assert!(retried.report().complete);
    assert_eq!(retried.report().entries.len(), 2);
    Ok(())
}

#[test]
fn admitted_transaction_failure_rolls_back_all_imports_and_releases_capacity() -> Result<()> {
    let (root, db, first) = fixture()?;
    let second = publish(&db, "later counts", &[input(&first)?])?;
    downgrade(&db, &second, true)?;
    let config = policy(root.path());
    db.write(|connection| {
        connection.execute_batch("CREATE TRIGGER fail_admitted_import BEFORE INSERT ON generation_import_dependencies BEGIN SELECT RAISE(ABORT,'injected admission import failure'); END;")?;
        Ok(())
    })?;
    let error = db
        .import_generation_lineage_with_resources(true, &config, &|| Ok(()))
        .err()
        .context("expected transaction rollback")?;
    assert!(format!("{error:#}").contains("injected admission import failure"));
    assert!(!db.generation_lineage(&first)?.recorded);
    assert!(!db.generation_lineage(&second)?.recorded);
    assert!(
        ResourcePool::open(Path::new(&config.pool_root))?
            .snapshot()?
            .reservations
            .is_empty()
    );
    db.write(|connection| {
        connection.execute_batch("DROP TRIGGER fail_admitted_import;")?;
        Ok(())
    })?;
    let retried = db.import_generation_lineage_with_resources(true, &config, &|| Ok(()))?;
    assert!(retried.report().complete);
    assert!(db.generation_lineage(&first)?.recorded);
    assert!(db.generation_lineage(&second)?.recorded);
    Ok(())
}
