//! Actual contention retains only measured control, never native CPU/work.
use super::*;

#[test]
fn input_capacity_wait_keeps_only_control_and_fences_changes_or_cancellation() -> Result<()> {
    for (group, kinds) in cases() {
        for mode in ["release", "cancel", "inode", "policy"] {
            let mut f = Fixture::new(group, &kinds, false)?;
            let blocker = RefCell::new(Some(f.competing()?));
            let waited = Cell::new(false);
            let changed = f.outputs[0].1.clone();
            let bytes = fs::read(&changed)?;
            let pool = f.resources.pool().clone();
            let attempt = f.lease.attempt_id().to_owned();
            let check = || -> Result<()> {
                let state = pool.snapshot()?;
                if !waited.get()
                    && f.db.list_events(10)?.iter().any(|e| {
                        e.message == "input publication waiting"
                            && e.context["resource"] == "capacity"
                    })
                {
                    waited.set(true);
                    let own = state
                        .reservations
                        .iter()
                        .filter(|r| r.owner.attempt_id == attempt)
                        .collect::<Vec<_>>();
                    assert_eq!(own.len(), 1);
                    assert_eq!(own[0].requested.cpu_threads, 0);
                    assert!(own[0].requested.memory_bytes < 4 * MIB);
                    assert!(
                        own[0].requested.disks.iter().map(|d| d.bytes).sum::<u64>() <= 256 * 1024
                    );
                    assert!(!Path::new(&f.config.storage.shared_root).exists());
                    if mode == "cancel" {
                        bail!("cancelled during actual input capacity wait");
                    }
                    if mode == "inode" {
                        fs::rename(&changed, f.paths.root.join("original-input"))?;
                        fs::write(&changed, &bytes)?;
                    }
                    drop(blocker.borrow_mut().take());
                }
                Ok(())
            };
            let initial = f.initial.take().unwrap();
            let ready = prepare(
                &f.db,
                &mut f.generation,
                &f.paths,
                &f.config,
                crate::payload_publication::Payload {
                    outputs: &f.outputs,
                    resources: &f.resources,
                    claims: vec![initial],
                    control_bytes: MIB,
                },
                &check,
                &|_, _| {
                    if mode == "policy" {
                        bail!("source policy changed after waiting");
                    }
                    Ok(())
                },
            );
            assert!(waited.get(), "test must observe an actual capacity wait");
            if mode == "release" {
                assert!(ready.is_ok());
            } else {
                assert!(ready.is_err());
                assert!(!Path::new(&f.config.storage.shared_root).exists());
                assert_eq!(fs::read(&changed)?, bytes);
                assert!(f.parent.generation_heads()?.is_empty());
            }
            drop(ready);
            drop(blocker.borrow_mut().take());
            drop(f.generation);
            assert!(pool.snapshot()?.reservations.is_empty());
        }
    }
    Ok(())
}

#[test]
fn busy_last_input_blob_drops_all_work_before_retry_and_refuses_substituted_roots() -> Result<()> {
    for mode in ["release", "cancel", "inode", "destination", "settings"] {
        let mut f = Fixture::new(
            OutputGroup::Extract,
            &[ArtifactKind::FastqR1, ArtifactKind::FastqR2],
            false,
        )?;
        let store = SharedStore::open(Path::new(&f.config.storage.shared_root))?;
        let mut files = f
            .outputs
            .iter()
            .filter(|(kind, _)| *kind != ArtifactKind::Manifest)
            .map(|(kind, path)| ManifestArtifact::snapshot(kind.as_str(), path))
            .collect::<Result<Vec<_>>>()?;
        files.sort_by(|a, b| (&a.checksum, &a.path).cmp(&(&b.checksum, &b.path)));
        let last = files.last().unwrap();
        let held = RefCell::new(Some(store.prepare(
            &f.db,
            Path::new(&last.path),
            &last.checksum,
            last.bytes,
        )?));
        let before = f
            .outputs
            .iter()
            .map(|(_, p)| {
                let m = p.metadata()?;
                Ok((p.clone(), fs::read(p)?, (m.dev(), m.ino())))
            })
            .collect::<Result<Vec<_>>>()?;
        let waited = Cell::new(false);
        let pool = f.resources.pool().clone();
        let attempt = f.lease.attempt_id().to_owned();
        let check = || -> Result<()> {
            if !waited.get()
                && f.db.list_events(10)?.iter().any(|e| {
                    e.message == "input publication waiting" && e.context["resource"] == "blob"
                })
            {
                waited.set(true);
                let snapshot = pool.snapshot()?;
                let own = snapshot
                    .reservations
                    .iter()
                    .filter(|r| r.owner.attempt_id == attempt)
                    .collect::<Vec<_>>();
                assert_eq!(own.len(), 1);
                assert_eq!(own[0].requested.cpu_threads, 0);
                assert!(own[0].requested.memory_bytes < 4 * MIB);
                for (path, bytes, id) in &before {
                    let m = path.metadata()?;
                    assert_eq!((m.dev(), m.ino()), *id);
                    assert_eq!(fs::read(path)?, *bytes);
                    assert!(!m.permissions().readonly());
                }
                assert_eq!(
                    store.status()?.len(),
                    1,
                    "earlier unlocked inputs cannot create incoming copies"
                );
                match mode {
                    "cancel" => bail!("cancelled during actual input blob wait"),
                    "inode" => {
                        fs::rename(&before[0].0, f.paths.root.join("original-read"))?;
                        fs::write(&before[0].0, &before[0].1)?;
                    }
                    "destination" => {
                        fs::rename(store.root(), f.paths.root.join("original-store"))?;
                        fs::create_dir(store.root())?;
                    }
                    "settings" => {
                        let mut changed = f.config.clone();
                        changed.storage.shared_root =
                            f.paths.root.join("other-store").display().to_string();
                        changed.save(&f.paths.config_path)?;
                        f.parent.set_project_config(&changed)?;
                    }
                    _ => {}
                }
                drop(held.borrow_mut().take());
            }
            Ok(())
        };
        let initial = f.initial.take().unwrap();
        let ready = prepare(
            &f.db,
            &mut f.generation,
            &f.paths,
            &f.config,
            crate::payload_publication::Payload {
                outputs: &f.outputs,
                resources: &f.resources,
                claims: vec![initial],
                control_bytes: MIB,
            },
            &check,
            &|_, _| Ok(()),
        );
        assert!(waited.get());
        if mode == "release" {
            assert!(ready.is_ok());
        } else {
            assert!(ready.is_err());
            for (path, bytes, _) in &before {
                assert_eq!(fs::read(path)?, *bytes);
            }
            if mode == "destination" {
                assert_eq!(fs::read_dir(store.root())?.count(), 0);
            }
            assert!(f.parent.generation_heads()?.is_empty());
        }
        drop(ready);
        drop(held.borrow_mut().take());
        drop(f.generation);
        assert!(pool.snapshot()?.reservations.is_empty());
    }
    Ok(())
}
