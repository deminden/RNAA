//! Actual contention retains only measured control, never native CPU/work.
use super::*;
use rnaa_storage::resources::ResourcePool;

fn observed_wait(db: &Database, group: OutputGroup, resource: &str) -> Result<bool> {
    let message = if group == OutputGroup::Refs {
        "reference publication waiting"
    } else {
        "input publication waiting"
    };
    Ok(db
        .list_events(10)?
        .iter()
        .any(|event| event.message == message && event.context["resource"] == resource))
}

fn assert_control_only(pool: &ResourcePool, attempt: &str) -> Result<()> {
    let snapshot = pool.snapshot()?;
    let mut own = snapshot
        .reservations
        .iter()
        .filter(|r| r.owner.attempt_id == attempt);
    let control = &own
        .next()
        .expect("publication retained its control claim")
        .requested;
    assert!(own.next().is_none());
    assert_eq!(control.cpu_threads, 0);
    assert!(control.memory_bytes < 4 * MIB);
    assert!(control.disks.iter().map(|d| d.bytes).sum::<u64>() <= 256 * 1024);
    Ok(())
}

fn substitute_store(
    db: &Database,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    mode: &str,
) -> Result<()> {
    if mode == "destination" {
        let root = Path::new(&config.storage.shared_root);
        fs::rename(root, paths.root.join("original-store"))?;
        fs::create_dir(root)?;
    } else if mode == "settings" {
        let mut config = config.clone();
        config.storage.shared_root = paths.root.join("other-store").display().to_string();
        config.save(&paths.config_path)?;
        db.set_project_config(&config)?;
    }
    Ok(())
}

#[test]
fn local_seal_rejects_a_same_size_rewrite_after_admission() -> Result<()> {
    let mut f = Fixture::new(OutputGroup::Download, &[ArtifactKind::FastqSingle], false)?;
    f.config.storage.shared_root.clear();
    f.config.save(&f.paths.config_path)?;
    f.parent.set_project_config(&f.config)?;
    let changed = &f.outputs[0].path;
    let len = fs::read(changed)?.len();
    let probe = || f.db.check_job_now();
    let fence = Fence::unthrottled(&probe);
    let prepared = prepare_fixture!(f, &fence, &|_, _| {
        fs::write(changed, vec![b'Z'; len])?;
        Ok(())
    })?;
    assert_eq!(prepared.records[0].checksum, f.outputs[0].checksum);
    let error = prepared
        .commit(
            lifecycle::Publication::new(&mut f.generation, &f.request, &[]),
            &fence,
            |_| Ok(()),
            |_, ()| panic!("changed FASTQ reached catalog publication"),
        )
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    assert!(f.parent.generation_heads()?.is_empty());
    drop(prepared);
    drop(f.generation);
    assert!(f.resources.pool().snapshot()?.reservations.is_empty());
    Ok(())
}

#[test]
fn payload_capacity_wait_keeps_only_control_and_fences_changes_or_cancellation() -> Result<()> {
    for (group, kinds) in cases() {
        let mut modes = vec!["release", "cancel", "inode", "bytes", "policy"];
        if group == OutputGroup::Refs {
            modes.extend(["destination", "settings"]);
        }
        for mode in modes {
            let mut f = Fixture::with_wait_seconds(group, &kinds, false, 15)?;
            let shared = Path::new(&f.config.storage.shared_root);
            if mode == "destination" {
                SharedStore::open(shared)?;
            }
            let blocker = Mutex::new(Some(f.competing()?));
            let waited = AtomicBool::new(false);
            let changed = &f.outputs[0].path;
            let bytes = fs::read(changed)?;
            let pool = f.resources.pool().clone();
            let attempt = f.lease.attempt_id().to_owned();
            let check = || -> Result<()> {
                if !waited.load(Ordering::Relaxed) && observed_wait(&f.db, group, "capacity")? {
                    waited.store(true, Ordering::Relaxed);
                    assert_control_only(&pool, &attempt)?;
                    assert_eq!(shared.exists(), mode == "destination");
                    if mode == "cancel" {
                        bail!("cancelled during actual input capacity wait");
                    }
                    if mode == "inode" {
                        fs::rename(changed, f.paths.root.join("original-input"))?;
                        fs::write(changed, &bytes)?;
                    } else if mode == "bytes" {
                        fs::write(changed, vec![b'Z'; bytes.len()])?;
                    }
                    substitute_store(&f.parent, &f.paths, &f.config, mode)?;
                    drop(blocker.lock().unwrap().take());
                }
                Ok(())
            };
            let ready =
                prepare_fixture!(f, &Fence::with_interval(&check, Duration::ZERO), &|_, _| {
                    if mode == "policy" {
                        bail!("source policy changed after waiting");
                    }
                    Ok(())
                });
            assert!(
                waited.load(Ordering::Relaxed),
                "test must observe an actual capacity wait"
            );
            if mode == "release" {
                drop(ready.with_context(|| format!("{} capacity release", group.as_str()))?);
                f.assert_generation_owns_work()?;
            } else {
                assert!(ready.is_err());
                if mode == "destination" {
                    assert_eq!(fs::read_dir(shared)?.count(), 0);
                } else {
                    assert!(!shared.exists());
                }
                assert!(!f.paths.root.join("other-store").exists());
                if mode == "bytes" {
                    let error = ready.as_ref().err().unwrap();
                    assert_eq!(
                        rnaa_storage::error::condition(error),
                        Some(Condition::InputChanged)
                    );
                    assert_eq!(fs::read(changed)?, vec![b'Z'; bytes.len()]);
                } else {
                    assert_eq!(fs::read(changed)?, bytes);
                }
                drop(ready);
            }
            f.prior_intact()?;
            drop(blocker.lock().unwrap().take());
            drop(f.generation);
            assert!(pool.snapshot()?.reservations.is_empty());
        }
    }
    Ok(())
}

#[test]
fn busy_last_blob_drops_all_work_before_retry_and_refuses_substituted_roots() -> Result<()> {
    check_blob_waits(OutputGroup::Refs, REFERENCE_ROLES, &["release", "cancel"])?;
    check_blob_waits(
        OutputGroup::Extract,
        &[ArtifactKind::FastqR1, ArtifactKind::FastqR2],
        &["release", "cancel", "inode", "destination", "settings"],
    )
}

fn check_blob_waits(group: OutputGroup, kinds: &[ArtifactKind], modes: &[&str]) -> Result<()> {
    for &mode in modes {
        let mut f = Fixture::new(group, kinds, false)?;
        let store = SharedStore::open(Path::new(&f.config.storage.shared_root))?;
        let mut files = f
            .outputs
            .iter()
            .filter(|file| file.kind != ArtifactKind::Manifest.as_str())
            .collect::<Vec<_>>();
        files.sort_by(|a, b| (&a.checksum, &a.path).cmp(&(&b.checksum, &b.path)));
        let last = files.last().unwrap();
        let held = Mutex::new(Some(store.prepare(&f.db, last, &Fence::never())?));
        let before = f
            .outputs
            .iter()
            .map(|file| {
                let p = Path::new(&file.path);
                let m = p.metadata()?;
                Ok((p, fs::read(p)?, (m.dev(), m.ino())))
            })
            .collect::<Result<Vec<_>>>()?;
        let waited = AtomicBool::new(false);
        let policy_checked = AtomicBool::new(false);
        let pool = f.resources.pool().clone();
        let attempt = f.lease.attempt_id().to_owned();
        let check = || -> Result<()> {
            if !waited.load(Ordering::Relaxed) && observed_wait(&f.db, group, "blob")? {
                assert!(policy_checked.load(Ordering::Relaxed));
                waited.store(true, Ordering::Relaxed);
                assert_control_only(&pool, &attempt)?;
                for (path, bytes, id) in &before {
                    let m = path.metadata()?;
                    assert_eq!((m.dev(), m.ino()), *id);
                    assert_eq!(fs::read(path)?, *bytes);
                    assert!(!m.permissions().readonly());
                }
                assert_eq!(
                    store.status()?.len(),
                    1,
                    "earlier unlocked payloads cannot create incoming copies"
                );
                match mode {
                    "cancel" => bail!("cancelled during actual input blob wait"),
                    "inode" => {
                        fs::rename(before[0].0, f.paths.root.join("original-read"))?;
                        fs::write(before[0].0, &before[0].1)?;
                    }
                    _ => {}
                }
                substitute_store(&f.parent, &f.paths, &f.config, mode)?;
                drop(held.lock().unwrap().take());
            }
            Ok(())
        };
        let ready = prepare_fixture!(f, &Fence::with_interval(&check, Duration::ZERO), &|_, _| {
            policy_checked.store(true, Ordering::Relaxed);
            Ok(())
        });
        assert!(waited.load(Ordering::Relaxed));
        if mode == "release" {
            drop(ready?);
            f.assert_generation_owns_work()?;
        } else {
            assert!(ready.is_err());
            for (path, bytes, id) in &before {
                let metadata = path.metadata()?;
                if mode != "inode" || path != &before[0].0 {
                    assert_eq!((metadata.dev(), metadata.ino()), *id);
                }
                assert_eq!(fs::read(path)?, *bytes);
                assert!(!metadata.permissions().readonly());
            }
            if mode == "destination" {
                assert_eq!(fs::read_dir(store.root())?.count(), 0);
            }
            assert!(!f.paths.root.join("other-store").exists());
            drop(ready);
        }
        f.prior_intact()?;
        drop(held.lock().unwrap().take());
        drop(f.generation);
        assert!(pool.snapshot()?.reservations.is_empty());
    }
    Ok(())
}

#[test]
fn capacity_and_blob_waits_share_one_budget() -> Result<()> {
    let mut f = Fixture::new(OutputGroup::Refs, REFERENCE_ROLES, false)?;
    let store = SharedStore::open(Path::new(&f.config.storage.shared_root))?;
    let file = &f.outputs[0];
    let _held = store.prepare(&f.db, file, &Fence::never())?;
    let blocker = Mutex::new(Some(f.competing()?));
    let pool = f.resources.pool().clone();
    let check = || -> Result<()> {
        f.db.check_job()?;
        if blocker.lock().unwrap().is_some() && observed_wait(&f.db, OutputGroup::Refs, "capacity")?
        {
            drop(blocker.lock().unwrap().take());
        }
        Ok(())
    };
    let error = prepare_fixture!(
        f,
        &Fence::with_interval(&check, Duration::ZERO),
        &|_, _| Ok(())
    )
    .err()
    .expect("held blob must exhaust the same wait budget");
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    assert!(blocker.lock().unwrap().is_none());
    let events = f.db.list_events(10)?;
    let entered = |resource: &str| {
        events
            .iter()
            .find(|event| {
                event.message == "reference publication waiting"
                    && event.context["resource"] == resource
            })
            .and_then(|event| event.context["wait_spent_seconds"].as_f64())
    };
    assert_eq!(entered("capacity"), Some(0.0));
    let spent = entered("blob").context("held blob never reached the shared wait budget")?;
    assert!((0.0..2.0).contains(&spent) && spent > 0.0);
    for file in &f.outputs {
        assert!(file.matches_file()?);
    }
    assert_eq!(store.status()?.len(), 1);
    f.prior_intact()?;
    assert!(pool.snapshot()?.reservations.is_empty());
    Ok(())
}

#[test]
fn replaced_store_after_preparation_cannot_register_a_reference() -> Result<()> {
    let mut f = Fixture::new(OutputGroup::Refs, REFERENCE_ROLES, false)?;
    let prepared = f.prepare()?;
    substitute_store(&f.parent, &f.paths, &f.config, "destination")?;
    let error = prepared.validate_registration(&prepared.db).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    f.prior_intact()?;
    assert_eq!(f.parent.list_artifacts()?.len(), 1);
    assert_eq!(fs::read_dir(&f.config.storage.shared_root)?.count(), 0);
    drop(prepared);
    drop(f.generation);
    assert!(f.resources.pool().snapshot()?.reservations.is_empty());
    Ok(())
}
