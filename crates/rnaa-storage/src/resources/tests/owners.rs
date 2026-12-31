//! Reservations of owners that ended, and promises of disk space.
use super::*;

#[test]
fn catalog_failures_roll_back_and_unknown_or_missing_owner_proof_is_held() -> Result<()> {
    let (root, pool) = temp_pool()?;
    {
        let catalog = pool.catalog()?;
        catalog.connection.execute_batch("CREATE TRIGGER reject_admission BEFORE INSERT ON reservations BEGIN SELECT RAISE(ABORT,'injected reservation failure'); END;")?;
    }
    assert!(
        pool.try_reserve(limits(2, 100), owner(root.path(), "failed"), request(1, 1))
            .is_err()
    );
    assert!(pool.snapshot()?.reservations.is_empty());
    {
        let catalog = pool.catalog()?;
        catalog
            .connection
            .execute_batch("DROP TRIGGER reject_admission")?;
    }
    let held = reserve(&pool, limits(2, 100), "held", request(1, 1))?;
    let id = held.snapshot().reservation_id.clone();
    fs::remove_file(pool.owner_path(&id)?)?;
    let error = pool.snapshot().err().unwrap();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    drop(held);
    // Explicit release can retire its own unchanged row even if the empty lock
    // pathname was removed. No other claim may infer that absence means death.
    assert!(pool.snapshot()?.reservations.is_empty());
    {
        let catalog = pool.catalog()?;
        catalog
            .connection
            .execute("UPDATE pool_schema SET version=2", [])?;
    }
    assert!(ResourcePool::open(root.path()).is_err());
    Ok(())
}

#[test]
fn claims_from_an_earlier_boot_never_block_the_pool() -> Result<()> {
    assert!(!platform::boot_session().is_empty());
    // A power loss can keep a record without its lock file or with another
    // file at that path. It can also keep both, or only the lock file.
    for lost in ["missing", "replaced", "intact"] {
        let (root, pool) = temp_pool()?;
        let held = reserve(&pool, limits(2, 100), "before", request(2, 100))?;
        let path = pool.owner_path(&held.snapshot().reservation_id)?;
        let mut descriptor = held.snapshot().clone();
        assert_eq!(descriptor.boot_session, platform::boot_session());
        descriptor.boot_session = "earlier".into();
        pool.catalog()?.connection.execute(
            "UPDATE reservations SET descriptor_json=?1",
            [serde_json::to_string(&descriptor)?],
        )?;
        // The restart closes the owner's lock without running its release.
        let mut held = std::mem::ManuallyDrop::new(held);
        drop(held.owner_file.take());
        if lost != "intact" {
            fs::remove_file(&path)?;
        }
        if lost == "replaced" {
            fs::write(&path, "another file")?;
        }
        let next = reserve(&pool, limits(2, 100), "after", request(2, 100))?;
        assert_eq!(pool.snapshot()?.reservations, [next.snapshot().clone()]);
        assert_eq!(path.exists(), lost == "replaced", "{lost}");
        drop((next, root));
    }
    Ok(())
}

#[test]
fn a_live_lock_outranks_a_different_boot_identity() -> Result<()> {
    let (root, pool) = temp_pool()?;
    let held = reserve(&pool, limits(1, 100), "live", request(1, 100))?;
    let mut descriptor = held.snapshot().clone();
    descriptor.boot_session = "another host".into();
    pool.catalog()?.connection.execute(
        "UPDATE reservations SET descriptor_json=?1",
        [serde_json::to_string(&descriptor)?],
    )?;
    waiting(
        pool.try_reserve(limits(1, 100), owner(root.path(), "other"), request(1, 100))?,
        "CPU",
    );
    Ok(())
}

#[test]
fn replacing_a_live_owner_lock_cannot_reclaim_its_capacity() -> Result<()> {
    let (root, pool) = temp_pool()?;
    let held = reserve(&pool, limits(1, 100), "live", request(1, 100))?;
    let path = pool.owner_path(&held.snapshot().reservation_id)?;
    fs::remove_file(&path)?;
    fs::write(&path, [])?;
    let error = pool.snapshot().err().unwrap();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    assert!(
        pool.try_reserve(limits(1, 100), owner(root.path(), "other"), request(1, 100))
            .is_err()
    );
    assert_eq!(held.snapshot().requested.memory_bytes, 100);
    drop(held);
    assert!(
        path.exists(),
        "release must leave a substituted owner file alone"
    );
    assert!(pool.snapshot()?.reservations.is_empty());
    Ok(())
}

#[test]
fn cancellation_after_admission_releases_the_newly_claimed_capacity() -> Result<()> {
    let (root, pool) = temp_pool()?;
    let probe = || {
        if !pool.snapshot()?.reservations.is_empty() {
            return Err(Condition::Cancelled.into());
        }
        Ok(())
    };
    let result = pool.reserve(
        limits(1, 100),
        owner(root.path(), "cancel"),
        request(1, 100),
        Duration::from_secs(1),
        &crate::Fence::with_interval(&probe, Duration::from_secs(3600)),
    );
    assert_eq!(
        condition(&result.err().unwrap()),
        Some(Condition::Cancelled)
    );
    assert!(pool.snapshot()?.reservations.is_empty());
    Ok(())
}

#[test]
fn disk_growth_is_reserved_before_writes_and_shrinking_releases_future_bytes() -> Result<()> {
    let (root, pool) = temp_pool()?;
    let disk = |bytes| ResourceRequest::on_disk(0, 1, root.path().into(), bytes);
    let mut held =
        granted(pool.try_reserve(limits(1, 100), owner(root.path(), "disk"), disk(60))?);
    assert_eq!(held.try_resize(disk(u64::MAX))?.unwrap().resource, "disk");
    assert_eq!(held.snapshot().requested.disk_bytes()?, 60);
    assert!(held.try_resize(disk(16))?.is_none());
    let other = granted(pool.reserve_with_probe(
        limits(1, 100),
        owner(root.path(), "other"),
        disk(32),
        &|_| Ok(100),
    )?);
    assert_eq!(pool.snapshot()?.pending_disk_bytes, 48);
    drop(other);
    drop(held);
    Ok(())
}

#[test]
fn growing_a_disk_promise_waits_for_space_and_then_names_what_is_missing() -> Result<()> {
    let (root, pool) = temp_pool()?;
    let limits = limits(2, 1024);
    let claim = |label, bytes, limits| {
        let request = ResourceRequest::on_disk(0, 1, root.path().into(), bytes);
        pool.reserve(
            limits,
            owner(root.path(), label),
            request,
            Duration::ZERO,
            &Fence::never(),
        )
    };
    let mut writer = claim("writer", 1, limits)?;
    // A peer whose headroom covers the whole disk leaves no space to promise.
    let peer = PoolLimits {
        disk_headroom_bytes: u64::MAX,
        ..limits
    };
    let request = ResourceRequest::compute(0, 1);
    let peer = pool.reserve(
        peer,
        owner(root.path(), "peer"),
        request,
        Duration::ZERO,
        &Fence::never(),
    )?;
    let larger = ResourceRequest::on_disk(0, 1, root.path().into(), 4096);
    let start = std::time::Instant::now();
    let wait = Duration::from_millis(300);
    let denied = writer
        .resize_when_disk_allows(larger.clone(), wait, &Fence::never())?
        .unwrap();
    assert_eq!(denied.resource, "disk");
    assert!(start.elapsed() >= wait);

    let peer = std::sync::Mutex::new(Some(peer));
    let release = || {
        if let Some(peer) = peer.lock().unwrap().take() {
            peer.release()?;
        }
        Ok(())
    };
    let fence = Fence::unthrottled(&release);
    let denied = writer.resize_when_disk_allows(larger, Duration::from_secs(20), &fence)?;
    assert!(denied.is_none());
    assert_eq!(writer.snapshot().requested.disk_bytes()?, 4096);
    Ok(())
}

#[test]
fn snapshots_preserve_files_without_catalog_ownership() -> Result<()> {
    let (_root, pool) = temp_pool()?;
    let held = reserve(&pool, limits(1, 100), "held", request(1, 10))?;
    let orphan = pool.owner_path(&uuid::Uuid::new_v4().to_string())?;
    let locked = fs::File::create(&orphan)?;
    locked.try_lock()?;
    let nonempty = pool.owner_path(&uuid::Uuid::new_v4().to_string())?;
    fs::write(&nonempty, b"retained diagnostics")?;
    let unknown = pool.root().join("owners/unknown");
    fs::write(&unknown, [])?;
    assert_eq!(pool.snapshot()?.reservations.len(), 1);
    drop(locked);
    assert!(orphan.is_file() && nonempty.is_file() && unknown.is_file());
    drop(held);
    Ok(())
}
