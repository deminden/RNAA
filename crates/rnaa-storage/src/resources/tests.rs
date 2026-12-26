use super::*;
use crate::Fence;
use crate::error::{Condition, condition};
use crate::test_support::temp_pool;
use anyhow::Result;
use rnaa_runtime::test_wait::{KillOnDrop, park_ready, spawn_logged, test_command};
use std::{
    fs,
    io::Read,
    path::Path,
    process::Stdio,
    sync::{
        Barrier,
        atomic::{AtomicBool, Ordering},
        mpsc,
    },
    time::{Duration, Instant},
};

fn limits(cpu: u64, memory: u64) -> PoolLimits {
    PoolLimits {
        cpu_threads: cpu,
        memory_bytes: memory,
        disk_headroom_bytes: 10,
    }
}
fn owner(root: &Path, label: &str) -> ReservationOwner {
    ReservationOwner::new(root, "quant", label, None)
}
fn request(cpu: u64, memory: u64) -> ResourceRequest {
    ResourceRequest::compute(cpu, memory)
}
pub(super) fn granted<T>(value: Admission<T>) -> T {
    match value {
        Admission::Granted(value) => value,
        Admission::Wait(wait) => panic!("unexpected admission wait: {wait:?}"),
    }
}
fn reserve(
    pool: &ResourcePool,
    limits: PoolLimits,
    label: &str,
    request: ResourceRequest,
) -> Result<ResourceReservation> {
    Ok(granted(pool.try_reserve(
        limits,
        owner(pool.root(), label),
        request,
    )?))
}

#[test]
fn memory_pressure_can_release_a_cache_outside_admission_locks() -> Result<()> {
    use std::sync::{Arc, Mutex};
    let (_root, pool) = temp_pool()?;
    let mib = 1024 * 1024;
    let limits = limits(1, mib);
    let new_cache = || reserve(&pool, limits, "cache", request(0, 3 * mib / 4));
    let cache = Arc::new(Mutex::new(Some(new_cache()?)));
    let resources = ExecutionResources::open(
        &ResourceConfig {
            pool_root: pool.root().display().to_string(),
            cpu_threads: 1,
            memory_mb: 1,
            disk_headroom_mb: 0,
            wait_seconds: 1,
        },
        owner(pool.root(), "preprocess"),
    )?
    .with_memory_pressure({
        let cache = Arc::clone(&cache);
        move || {
            let held = cache.lock().unwrap().take();
            Ok(held.is_some())
        }
    });
    let fence = &Fence::never();
    let mut work = resources.reserve("scan", request(1, mib / 8), fence)?;
    waiting(resources.try_reserve("peer", request(1, 0))?, "CPU");
    assert!(cache.lock().unwrap().is_some());
    assert!(work.try_resize(request(1, mib / 2))?.is_none());
    assert!(cache.lock().unwrap().is_none());
    drop(work);

    *cache.lock().unwrap() = Some(new_cache()?);
    let work = resources.reserve("engine", request(1, mib / 2), fence)?;
    assert!(cache.lock().unwrap().is_none());
    drop(work);
    assert!(pool.snapshot()?.reservations.is_empty());
    Ok(())
}

fn waiting(value: Admission, resource: &str) -> AdmissionWait {
    match value {
        Admission::Granted(_) => panic!("unexpected admission"),
        Admission::Wait(wait) => {
            assert_eq!(wait.resource, resource);
            wait
        }
    }
}

#[test]
fn a_second_reader_keeps_its_reservation_through_a_live_growth_handoff() -> Result<()> {
    use rnaa_runtime::test_wait::{observe, observe_while};

    let (_root, pool) = temp_pool()?;
    let limits = limits(2, 100);
    let mut first = reserve(&pool, limits, "first", request(1, 40))?;
    let mut second = reserve(&pool, limits, "second", request(1, 40))?;
    let second_id = second.snapshot().reservation_id.clone();
    let timeout = Duration::from_secs(3);
    let (first_waiting, first_ready) = mpsc::channel();
    let (pressed, handoff) = mpsc::channel();
    let (admitted, first_grew) = mpsc::channel();
    let (second_waiting, second_ready) = mpsc::channel();

    std::thread::scope(|scope| -> Result<()> {
        let earlier = scope.spawn(move || -> Result<()> {
            observe_while("waiting to grow live input memory", move || {
                first_waiting.send(()).unwrap();
                handoff
                    .recv_timeout(timeout)
                    .expect("second reader did not wait for handoff");
                false
            });
            assert!(
                first
                    .try_grow_memory(request(1, 70), timeout, &Fence::never(), 1)?
                    .is_none()
            );
            assert_eq!(first.snapshot().requested, request(1, 70));
            admitted.send(())?;
            second_ready.recv_timeout(timeout)?;
            Ok(())
        });
        first_ready.recv_timeout(timeout)?;
        // Returning this scratch lets the first reader grow. The second
        // request still exceeds the pool until the first reader finishes.
        assert!(second.try_resize(request(1, 25))?.is_none());
        let mut second_waiting = Some(second_waiting);
        observe_while("waiting for live memory growth handoff", move || {
            pressed.send(()).unwrap();
            first_grew
                .recv_timeout(timeout)
                .expect("first reader did not grow");
            observe(
                "waiting to grow live input memory",
                second_waiting.take().unwrap(),
            );
            false
        });
        let denied = second.try_grow_memory(request(1, 70), timeout, &Fence::never(), 1)?;
        earlier.join().unwrap()?;
        assert!(denied.is_none());
        assert_eq!(second.snapshot().requested, request(1, 70));
        assert_eq!(second.snapshot().reservation_id, second_id);
        Ok(())
    })
}

#[test]
fn cpu_memory_and_disk_are_admitted_atomically_across_pool_handles() -> Result<()> {
    let (root, pool) = temp_pool()?;
    let second = ResourcePool::open(root.path())?;
    let first = reserve(&pool, limits(4, 100), "first", request(2, 80))?;
    let wait = waiting(
        second.try_reserve(limits(4, 100), owner(root.path(), "memory"), request(1, 30))?,
        "memory",
    );
    assert_eq!(wait.available, 20);
    assert_eq!(pool.snapshot()?.reservations.len(), 1);
    let first_id = &first.snapshot().reservation_id;
    assert!(second.snapshot_if_competing(Some(first_id))?.is_none());
    let other =
        granted(second.try_reserve(limits(4, 100), owner(root.path(), "other"), request(2, 20))?);
    assert_eq!(
        second.snapshot_if_competing(Some(first_id))?,
        Some(pool.snapshot()?)
    );
    waiting(
        pool.try_reserve(limits(4, 100), owner(root.path(), "cpu"), request(1, 1))?,
        "CPU",
    );
    drop(other);
    drop(first);
    assert!(pool.snapshot()?.reservations.is_empty());
    assert!(second.snapshot_if_competing(None)?.is_none());
    assert!(fs::read_dir(pool.root().join("owners"))?.next().is_none());
    let disk =
        |bytes| ResourceRequest::on_disk(0, 1, root.path().join("not-created/output"), bytes);
    let held = granted(pool.reserve_with_probe(
        limits(4, 100),
        owner(root.path(), "disk-a"),
        disk(60),
        &|_| Ok(100),
    )?);
    let mut next = disk(40);
    next.disks[0].path = root.path().join("another/path");
    let wait = waiting(
        second.reserve_with_probe(limits(4, 100), owner(root.path(), "disk-b"), next, &|_| {
            Ok(100)
        })?,
        "disk",
    );
    assert_eq!(wait.available, 30);
    assert_eq!(pool.snapshot()?.pending_disk_bytes, 60);
    drop(held);
    assert!(super::available_disk_bytes(&root.path().join("future/data"))? > 0);
    Ok(())
}

#[test]
fn restrictive_live_limits_cannot_be_relaxed_by_another_project() -> Result<()> {
    let (root, pool) = temp_pool()?;
    let first = reserve(&pool, limits(2, 100), "small", request(1, 50))?;
    waiting(
        pool.try_reserve(limits(8, 1000), owner(root.path(), "large"), request(2, 50))?,
        "CPU",
    );
    let second = reserve(&pool, limits(8, 1000), "remaining", request(1, 50))?;
    assert_eq!(pool.snapshot()?.effective_limits, Some(limits(2, 100)));
    drop(first);
    drop(second);
    let large = reserve(&pool, limits(8, 1000), "large", request(8, 1000))?;
    assert_eq!(pool.snapshot()?.cpu_threads, 8);
    assert!(
        pool.try_reserve(
            limits(2, 100),
            owner(root.path(), "impossible"),
            request(3, 1)
        )
        .is_err()
    );
    drop(large);
    Ok(())
}

#[test]
fn zero_requested_dimensions_cannot_retroactively_reduce_capacity_below_live_usage() -> Result<()> {
    let (root, pool) = temp_pool()?;
    let held = reserve(&pool, limits(4, 100), "held", request(4, 80))?;
    waiting(
        pool.try_reserve(limits(2, 100), owner(root.path(), "no-cpu"), request(0, 1))?,
        "CPU",
    );
    drop(held);
    let held = reserve(&pool, limits(4, 100), "held", request(1, 80))?;
    waiting(
        pool.try_reserve(
            limits(4, 50),
            owner(root.path(), "no-memory"),
            request(1, 0),
        )?,
        "memory",
    );
    assert_eq!(pool.snapshot()?.effective_limits, Some(limits(4, 100)));
    drop(held);
    Ok(())
}

#[test]
fn resize_preserves_old_reservation_on_failure_and_releases_unused_capacity() -> Result<()> {
    let (_root, pool) = temp_pool()?;
    let mut a = reserve(&pool, limits(4, 100), "a", request(1, 70))?;
    let b = reserve(&pool, limits(4, 100), "b", request(1, 20))?;
    let original = a.snapshot().clone();
    assert_eq!(a.try_resize(request(2, 90))?.unwrap().resource, "memory");
    assert_eq!(a.snapshot(), &original);
    assert_eq!(pool.snapshot()?.memory_bytes, 90);
    assert!(a.try_resize(request(1, 20))?.is_none());
    let c = reserve(&pool, limits(4, 100), "c", request(2, 60))?;
    assert_eq!(pool.snapshot()?.memory_bytes, 100);
    c.release()?;
    b.release()?;
    a.release()?;
    assert!(pool.snapshot()?.reservations.is_empty());
    Ok(())
}

#[test]
fn competing_threads_cannot_overbook_memory_even_when_cpu_is_available() -> Result<()> {
    let (root, pool) = temp_pool()?;
    let barrier = Barrier::new(8);
    std::thread::scope(|scope| -> Result<()> {
        let (send, grants) = mpsc::channel();
        let workers = (0..8)
            .map(|worker| {
                let pool = &pool;
                let barrier = &barrier;
                let path = root.path();
                let send = send.clone();
                scope.spawn(move || -> Result<()> {
                    barrier.wait();
                    for iteration in 0..3 {
                        let held = pool.reserve(
                            limits(8, 128),
                            owner(path, &format!("{worker}-{iteration}")),
                            request(1, 64),
                            Duration::from_secs(10),
                            &crate::Fence::never(),
                        )?;
                        send.send(held)?;
                    }
                    Ok(())
                })
            })
            .collect::<Vec<_>>();
        drop(send);
        for _ in 0..12 {
            let first = grants.recv_timeout(Duration::from_secs(10))?;
            let second = grants.recv_timeout(Duration::from_secs(10))?;
            let snapshot = pool.snapshot()?;
            assert_eq!(snapshot.reservations.len(), 2);
            assert_eq!((snapshot.cpu_threads, snapshot.memory_bytes), (2, 128));
            drop((first, second));
        }
        for worker in workers {
            worker.join().unwrap()?;
        }
        Ok(())
    })?;
    assert!(pool.snapshot()?.reservations.is_empty());
    Ok(())
}

#[test]
fn waiting_checks_cancellation_and_timeout_without_publishing_a_reservation() -> Result<()> {
    let (root, pool) = temp_pool()?;
    let limits = limits(2, 100);
    let held = reserve(&pool, limits, "held", request(2, 1))?;
    for bundled in [false, true] {
        // Check the fence again after the refused request, even when the
        // timeout precludes another attempt.
        let checked = AtomicBool::new(false);
        let probe = || {
            if checked.swap(true, Ordering::Relaxed) {
                return Err(Condition::Cancelled.into());
            }
            Ok(())
        };
        let cancelled = Fence::with_interval(&probe, Duration::from_secs(3600));
        for (fence, expected) in [
            (&cancelled, Condition::Cancelled),
            (&Fence::never(), Condition::ResourceRefused),
        ] {
            let owner = owner(root.path(), "waiting");
            let request = request(1, 1);
            let result = if bundled {
                let claims = vec![ReservationClaim { owner, request }];
                pool.reserve_bundle_with_wait(limits, claims, Duration::ZERO, fence, |_| Ok(()))
                    .map(drop)
            } else {
                pool.reserve(limits, owner, request, Duration::ZERO, fence)
                    .map(drop)
            };
            let error = result.unwrap_err();
            assert_eq!(condition(&error), Some(expected), "{error:#}");
            assert_eq!(pool.snapshot()?.reservations, [held.snapshot().clone()]);
        }
    }
    Ok(())
}

#[test]
fn reservation_child() -> Result<()> {
    let Some(root) = std::env::var_os("RNAA_RESERVATION_TEST_ROOT") else {
        return Ok(());
    };
    let root = Path::new(&root);
    let pool = ResourcePool::open(root)?;
    if std::env::var_os("RNAA_RESERVATION_CONTENTION").is_some() {
        return reservation_contention_child(&pool, root);
    }
    let held = reserve(&pool, limits(2, 100), "child", request(2, 80))?;
    park_ready(&held.snapshot().reservation_id)
}

fn reservation_contention_child(pool: &ResourcePool, root: &Path) -> Result<()> {
    let label = std::process::id().to_string();
    let limits = limits(8, 128);
    let timeout = Duration::from_secs(15);
    let fence = crate::Fence::never();
    let _held = if std::env::var("RNAA_RESERVATION_BUNDLE").as_deref() == Ok("1") {
        let claims = vec![
            ReservationClaim {
                owner: owner(root, &label),
                request: request(0, 24),
            },
            ReservationClaim {
                owner: owner(root, &label),
                request: request(1, 40),
            },
        ];
        let BundleAdmission::Wait(wait) = pool.try_reserve_bundle(limits, claims.clone())? else {
            panic!("bundle admitted while its memory was blocked");
        };
        assert_eq!(wait.resource, "memory");
        rnaa_runtime::test_wait::announce_ready("denied")?;
        pool.reserve_bundle_with_wait(limits, claims, timeout, &fence, |_| Ok(()))?
    } else {
        let owner = owner(root, &label);
        let request = request(1, 64);
        waiting(
            pool.try_reserve(limits, owner.clone(), request.clone())?,
            "memory",
        );
        rnaa_runtime::test_wait::announce_ready("denied")?;
        vec![pool.reserve(limits, owner, request, timeout, &fence)?]
    };
    rnaa_runtime::test_wait::announce_ready("held")?;
    // The parent closes our control pipe after both owners in the wave hold capacity.
    assert_eq!(std::io::stdin().read(&mut [0])?, 0);
    Ok(())
}

#[test]
fn competing_processes_share_one_memory_budget_through_multiple_waves() -> Result<()> {
    process_contention(false)
}
#[test]
fn competing_bundled_processes_share_one_budget_without_partial_admission() -> Result<()> {
    process_contention(true)
}
fn process_contention(bundled: bool) -> Result<()> {
    let (root, pool) = temp_pool()?;
    let blocker = reserve(&pool, limits(8, 128), "blocker", request(0, 96))?;
    let mut workers = std::collections::BTreeMap::new();
    let (send, events) = mpsc::channel();
    for _ in 0..6 {
        let mut worker = KillOnDrop(
            test_command("resources::tests::reservation_child")?
                .env("RNAA_RESERVATION_TEST_ROOT", root.path())
                .env("RNAA_RESERVATION_CONTENTION", "1")
                .env("RNAA_RESERVATION_BUNDLE", if bundled { "1" } else { "0" })
                .stdin(Stdio::piped())
                .spawn()?,
        );
        let id = worker.0.id().to_string();
        let from = id.clone();
        let send = send.clone();
        rnaa_runtime::test_wait::watch_child_ready(&mut worker.0, move |message| {
            send.send((from.clone(), message)).is_ok()
        })?;
        workers.insert(id, worker);
    }
    drop(send);
    let mut denied = std::collections::BTreeSet::new();
    for _ in 0..6 {
        let (id, message) = events.recv_timeout(Duration::from_secs(10))?;
        assert_eq!(message?.as_deref(), Some("denied"), "worker {id}");
        assert!(denied.insert(id), "worker sent a duplicate denial");
    }
    let snapshot = pool.snapshot()?;
    assert_eq!(snapshot.reservations.len(), 1, "a denied claim was visible");
    assert_eq!(snapshot.memory_bytes, 96);
    blocker.release()?;

    let deadline = Instant::now() + Duration::from_secs(15);
    for _ in 0..3 {
        let mut wave = std::collections::BTreeSet::new();
        while wave.len() < 2 {
            let (id, message) =
                events.recv_timeout(deadline.saturating_duration_since(Instant::now()))?;
            if workers[&id].0.stdin.is_some() {
                assert_eq!(message?.as_deref(), Some("held"), "worker {id}");
                assert!(wave.insert(id), "worker announced its claim twice");
            }
        }
        let snapshot = pool.snapshot()?;
        assert_eq!((snapshot.cpu_threads, snapshot.memory_bytes), (2, 128));
        assert_eq!(snapshot.reservations.len(), if bundled { 4 } else { 2 });
        for id in wave {
            assert_eq!(
                snapshot
                    .reservations
                    .iter()
                    .filter(|row| row.owner.attempt_id == id)
                    .count(),
                if bundled { 2 } else { 1 },
                "worker {id} exposed incomplete claims"
            );
            drop(workers.get_mut(&id).unwrap().0.stdin.take());
        }
    }
    for worker in workers.values_mut() {
        assert!(worker.0.wait()?.success());
    }
    assert!(pool.snapshot()?.reservations.is_empty());
    Ok(())
}

#[test]
fn a_live_process_keeps_its_reservation_and_killing_it_allows_recovery() -> Result<()> {
    let (root, pool) = temp_pool()?;
    let (mut child, old) = spawn_logged(
        root.path(),
        "resources::tests::reservation_child",
        |command| {
            command.env("RNAA_RESERVATION_TEST_ROOT", root.path());
        },
    )?;
    assert!(
        !old.is_empty(),
        "reservation child published an empty identity"
    );
    for _ in 0..3 {
        waiting(
            pool.try_reserve(limits(2, 100), owner(root.path(), "waiting"), request(1, 1))?,
            "CPU",
        );
    }
    assert_eq!(pool.snapshot()?.reservations[0].reservation_id, old);
    child.terminate()?;
    let replacement = reserve(&pool, limits(2, 100), "replacement", request(2, 100))?;
    assert_ne!(replacement.snapshot().reservation_id, old);
    assert_eq!(pool.snapshot()?.reservations.len(), 1);
    assert!(!pool.owner_path(&old)?.exists());
    Ok(())
}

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

#[test]
fn release_keeps_capacity_while_a_cloned_kernel_owner_remains() -> Result<()> {
    let (root, pool) = temp_pool()?;
    let held = reserve(&pool, limits(1, 100), "handoff", request(1, 60))?;
    let inherited = held.child_keepalive()?;
    held.release()?;
    let snapshot = pool.snapshot()?;
    assert_eq!(snapshot.cpu_threads, 1);
    assert_eq!(snapshot.memory_bytes, 60);
    assert!(matches!(
        pool.try_reserve(limits(1, 100), owner(root.path(), "wait"), request(1, 1))?,
        Admission::Wait(_)
    ));
    drop(inherited);
    assert!(pool.snapshot()?.reservations.is_empty());
    Ok(())
}

#[test]
fn exported_owner_keeps_capacity_when_its_lock_path_is_missing_or_replaced() -> Result<()> {
    for replace in [false, true] {
        let (root, pool) = temp_pool()?;
        let held = reserve(&pool, limits(1, 100), "exported", request(1, 60))?;
        let inherited = held.child_keepalive()?;
        let path = pool.owner_path(&held.snapshot().reservation_id)?;
        let saved = root.path().join("saved-owner");
        fs::rename(&path, &saved)?;
        if replace {
            fs::write(&path, [])?;
        }
        drop(held);
        assert!(
            pool.snapshot().is_err(),
            "unknown ownership must not free exported capacity"
        );
        {
            let catalog = pool.catalog()?;
            let rows: i64 =
                catalog
                    .connection
                    .query_row("SELECT count(*) FROM reservations", [], |row| row.get(0))?;
            assert_eq!(rows, 1);
        }
        if replace {
            fs::remove_file(&path)?;
        }
        fs::rename(&saved, &path)?;
        assert_eq!(pool.snapshot()?.memory_bytes, 60);
        drop(inherited);
        assert!(pool.snapshot()?.reservations.is_empty());
    }
    Ok(())
}
