use super::*;
use crate::error::{Condition, condition};
use crate::test_support::create_project;

struct Fixture {
    root: tempfile::TempDir,
    store: SharedStore,
    db: Database,
    source: PathBuf,
    hash: String,
    bytes: u64,
}
impl Fixture {
    fn copy_intent(&self) -> Result<Option<Intent>> {
        SharedStore::copy_intent(&self.store.connection()?, &self.hash)
    }

    fn copy_pending(&self) -> Result<bool> {
        self.store
            .copy_pending(&self.store.connection()?, &self.hash)
    }
}
fn fixture() -> Result<Fixture> {
    let root = tempfile::tempdir()?;
    let store = SharedStore::open(&root.path().join("store"))?;
    let project = root.path().join("project");
    let db = create_project(&project)?;
    let source = project.join("values.h5");
    let values = (0..256 * 1024).map(|n| (n % 251) as u8).collect::<Vec<_>>();
    fs::write(&source, values)?;
    let hash = crate::util::file_checksum::<crate::util::Sha256>(&source)?;
    Ok(Fixture {
        root,
        store,
        db,
        source,
        hash,
        bytes: 256 * 1024,
    })
}
fn prepare(f: &Fixture, check: &(dyn Fn() -> Result<()> + Sync)) -> Result<BlobPublication> {
    let fence = Fence::with_interval(check, Duration::ZERO);
    let input = crate::ManifestArtifact::from_sha256("FIXTURE", &f.source, f.hash.clone(), f.bytes);
    f.store.prepare(&f.db, &input, &fence)
}
fn interrupted(f: &Fixture) -> Result<PathBuf> {
    let part = f.store.copy_directory(&f.hash)?.join("values.part");
    let result = prepare(f, &|| {
        if part
            .metadata()
            .is_ok_and(|m| m.len() >= 64 * 1024 && m.len() < f.bytes)
        {
            return Err(Condition::Cancelled.with_message("controlled partial copy cancellation"));
        }
        Ok(())
    });
    let error = result.err().context("copy must interrupt")?;
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    assert!(!f.store.blob_path(&f.hash)?.exists());
    assert_eq!(f.copy_intent()?.unwrap().state, "WRITING");
    assert!(part.metadata()?.len() < f.bytes);
    Ok(part)
}
fn gc() -> GcOptions {
    GcOptions {
        apply: true,
        purge_expired: true,
        trash_days: 0,
    }
}

#[test]
fn interrupted_copy_is_a_gc_root_and_resumes_the_same_authenticated_inode() -> Result<()> {
    let f = fixture()?;
    let part = interrupted(&f)?;
    let id = private_named_identity(&part, false)?;
    let prefix = fs::read(&part)?;
    let before = serde_json::to_value(f.store.status()?)?;
    let mut dry = gc();
    dry.apply = false;
    assert_eq!(f.store.gc(dry)?.entries[0].action, "held_copy");
    assert_eq!(serde_json::to_value(f.store.status()?)?, before);
    assert_eq!(f.store.gc(gc())?.entries[0].action, "held_copy");
    assert_eq!(fs::read(&part)?, prefix);
    let publication = prepare(&f, &|| Ok(()))?;
    let target = Path::new(&publication.record().storage_path);
    assert_eq!(private_named_identity(target, false)?, id);
    assert_eq!(fs::read(target)?, fs::read(&f.source)?);
    assert!(target.metadata()?.permissions().readonly());
    assert!(!f.copy_pending()?);
    assert!(f.copy_intent()?.is_none());
    drop(publication);
    let second = prepare(&f, &|| Ok(()))?;
    assert_eq!(
        private_named_identity(Path::new(&second.record().storage_path), false)?,
        id
    );
    Ok(())
}

#[cfg(any(target_os = "macos", target_os = "linux"))]
#[test]
fn recovery_binds_the_original_volume_and_inode_after_device_renumbering() -> Result<()> {
    let f = fixture()?;
    let part = interrupted(&f)?;
    let target = f.store.blob_path(&f.hash)?;
    let recorded = private_named_identity(&part, false)?;
    let prefix = fs::read(&part)?;
    let intent = f.copy_intent()?.unwrap();
    let (directory, file) = intent.identities()?;
    let Some(stamp) = &file.durable else {
        // The temporary filesystem may not expose a durable volume or birth time.
        return Ok(());
    };
    let foreign_volume = match stamp.volume {
        identity::VolumeId::Darwin(mut id) => {
            id[0] ^= 1;
            identity::VolumeId::Darwin(id)
        }
        identity::VolumeId::Ext(mut id) => {
            id[0] ^= 1;
            identity::VolumeId::Ext(id)
        }
    };
    let write = |directory: &serde_json::Value, file: &serde_json::Value| -> Result<()> {
        let encode = |value: &serde_json::Value| -> Result<String> {
            let identity: RecordedInode = serde_json::from_value(value.clone())?;
            Ok(serde_json::to_string(&identity)?)
        };
        f.store.connection()?.execute(
            "UPDATE blob_copies SET directory_identity_json=?1,file_identity_json=?2 WHERE sha256=?3",
            params![encode(directory)?, encode(file)?, f.hash],
        )?;
        Ok(())
    };
    let mut directory = serde_json::to_value(directory)?;
    let mut file = serde_json::to_value(file)?;
    let mut foreign_directory = directory.clone();
    let mut foreign_file = file.clone();
    foreign_directory["durable"]["volume"] = serde_json::to_value(foreign_volume)?;
    foreign_file["durable"]["volume"] = serde_json::to_value(foreign_volume)?;
    write(&foreign_directory, &foreign_file)?;
    assert!(prepare(&f, &|| Ok(())).is_err());

    let old_device = serde_json::json!(recorded.device ^ 1);
    directory["device"] = old_device.clone();
    file["device"] = old_device;
    let mut wrong_birth = file.clone();
    let birth = &mut wrong_birth["durable"]["created"]["secs_since_epoch"];
    *birth = serde_json::json!(birth.as_u64().unwrap() ^ 1);
    write(&directory, &wrong_birth)?;
    assert!(prepare(&f, &|| Ok(())).is_err());
    assert_eq!(fs::read(&part)?, prefix);
    assert!(!target.exists());

    write(&directory, &file)?;
    drop(prepare(&f, &|| Ok(()))?);
    assert_eq!(private_named_identity(&target, false)?, recorded);
    assert_eq!(fs::read(&target)?, fs::read(&f.source)?);
    assert!(!f.copy_pending()?);
    Ok(())
}

#[test]
fn changed_blob_during_copy_installation_keeps_its_copy_intent() -> Result<()> {
    use std::sync::atomic::{AtomicBool, Ordering::Relaxed};

    enum Checkpoint {
        Writing,
        Linked,
        Installed,
    }
    for checkpoint in [
        Checkpoint::Writing,
        Checkpoint::Linked,
        Checkpoint::Installed,
    ] {
        let f = fixture()?;
        let directory = f.store.copy_directory(&f.hash)?;
        let part = directory.join("values.part");
        let target = f.store.blob_path(&f.hash)?;
        let values = fs::read(&f.source)?;
        let mut changed = values.clone();
        changed[0] ^= 1;
        let replaced = AtomicBool::new(false);
        let error = prepare(&f, &|| {
            if replaced.load(Relaxed) {
                return Ok(());
            }
            let path = match checkpoint {
                Checkpoint::Writing
                    if part
                        .metadata()
                        .is_ok_and(|m| m.len() > 0 && m.len() < f.bytes) =>
                {
                    &part
                }
                Checkpoint::Linked if target.exists() && part.exists() => &target,
                Checkpoint::Installed
                    if target.exists()
                        && !directory.exists()
                        && f.copy_intent()?
                            .is_some_and(|copy| copy.state == "INSTALLED") =>
                {
                    &target
                }
                _ => return Ok(()),
            };
            crate::generations::make_payload_writable(path)?;
            OpenOptions::new()
                .write(true)
                .open(path)?
                .write_all(&changed[..1])?;
            replaced.store(true, Relaxed);
            Ok(())
        })
        .err()
        .context("copy with changed bytes was accepted")?;
        assert!(replaced.load(Relaxed));
        assert_eq!(condition(&error), Some(Condition::InputChanged));
        assert_eq!(f.copy_intent()?.unwrap().state, "INSTALLED");
        assert_eq!(f.store.gc(gc())?.entries[0].action, "held_copy");
        assert!(f.store.pin(&f.hash, "reader").is_err());
        assert_eq!(fs::read(&target)?, changed);

        crate::generations::make_payload_writable(&target)?;
        fs::write(&target, &values)?;
        let publication = prepare(&f, &|| Ok(()))?;
        assert_eq!(publication.record().checksum, f.hash);
        assert!(target.metadata()?.permissions().readonly());
        assert!(!f.copy_pending()?);
    }
    Ok(())
}

#[test]
fn cancellation_before_blob_installation_keeps_the_complete_prefix_resumable() -> Result<()> {
    for readonly in [false, true] {
        cancel_before_link(readonly)?;
    }
    Ok(())
}

#[test]
fn recovery_authenticates_the_sole_installed_name_before_clearing_its_intent() -> Result<()> {
    let f = fixture()?;
    let dir = f.store.copy_directory(&f.hash)?;
    let part = dir.join("values.part");
    let target = f.store.blob_path(&f.hash)?;
    let error = prepare(&f, &|| {
        if target.is_file() && !part.exists() {
            return Err(Condition::Cancelled.into());
        }
        Ok(())
    })
    .err()
    .context("copy must stop after the temporary link is removed")?;
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    assert_eq!(f.copy_intent()?.unwrap().state, "WRITING");
    let inode = private_named_identity(&target, false)?;
    let original = fs::read(&target)?;
    let mut corrupt = original.clone();
    corrupt[0] ^= 1;
    crate::generations::make_payload_writable(&target)?;
    fs::write(&target, &corrupt)?;
    let error = prepare(&f, &|| Ok(()))
        .err()
        .context("recovery accepted a changed blob")?;
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    assert_eq!(fs::read(&target)?, corrupt);
    assert_eq!(f.store.gc(gc())?.entries[0].action, "held_copy");
    assert!(f.store.pin(&f.hash, "reader").is_err());
    fs::write(&target, &original)?;
    drop(prepare(&f, &|| Ok(()))?);
    assert_eq!(private_named_identity(&target, false)?, inode);
    assert!(target.metadata()?.permissions().readonly());
    assert_eq!(fs::read(&target)?, original);
    assert!(!f.copy_pending()?);
    Ok(())
}

fn cancel_before_link(readonly: bool) -> Result<()> {
    let f = fixture()?;
    let part = f.store.copy_directory(&f.hash)?.join("values.part");
    let target = f.store.blob_path(&f.hash)?;
    let witness = source_witness(&f.source, &f.hash, f.bytes);
    let probe =
        || {
            if part.metadata().is_ok_and(|meta| {
                meta.len() == f.bytes && meta.permissions().readonly() == readonly
            }) {
                return Err(Condition::Cancelled
                    .with_message("cancelled before installing the shared blob"));
            }
            Ok(())
        };
    let fence = Fence::with_interval(&probe, Duration::from_secs(3600));
    fence.poll()?;
    let error = f
        .store
        .try_prepare_batch(&f.db, std::slice::from_ref(&witness), &fence)
        .err()
        .context("a revoked owner must not install the blob")?;
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    assert!(!target.exists());
    let identity = private_named_identity(&part, false)?;
    let expected = fs::read(&f.source)?;
    assert_eq!(fs::read(&part)?, expected);
    assert_eq!(part.metadata()?.permissions().readonly(), readonly);
    assert_eq!(f.copy_intent()?.unwrap().state, "WRITING");

    if readonly {
        fs::write(&f.source, vec![b'X'; expected.len()])?;
        assert!(prepare(&f, &|| Ok(())).is_err());
        assert!(!target.exists());
        assert_eq!(fs::read(&part)?, expected);
        fs::write(&f.source, &expected)?;
    }
    let publications = f
        .store
        .try_prepare_batch(&f.db, &[witness], &Fence::never())?
        .context("retry must acquire the released exclusion")?;
    assert_eq!(publications.len(), 1);
    assert_eq!(private_named_identity(&target, false)?, identity);
    assert!(!f.copy_pending()?);
    Ok(())
}

#[test]
fn corrupt_prefix_source_catalog_or_unknown_staging_is_preserved() -> Result<()> {
    for mode in [
        "prefix",
        "source",
        "catalog",
        "missing_intent",
        "missing_table",
        "file",
        "directory",
        "extra",
        "symlink",
        "links",
    ] {
        let f = fixture()?;
        let part = interrupted(&f)?;
        let source = fs::read(&f.source)?;
        match mode {
            "prefix" => {
                let mut bytes = fs::read(&part)?;
                bytes[0] ^= 1;
                fs::write(&part, bytes)?;
            }
            "source" => {
                let mut bytes = source.clone();
                bytes[0] ^= 1;
                fs::write(&f.source, bytes)?;
            }
            "catalog" => {
                f.store.connection()?.execute(
                    "UPDATE blob_copies SET file_identity_json=?1 WHERE sha256=?2",
                    params!["x".repeat(257), f.hash],
                )?;
            }
            "extra" => fs::write(part.parent().unwrap().join("unknown"), b"retain")?,
            "missing_intent" => {
                f.store
                    .connection()?
                    .execute("DELETE FROM blob_copies WHERE sha256=?1", [&f.hash])?;
            }
            "missing_table" => {
                f.store
                    .connection()?
                    .execute_batch("DROP TABLE blob_copies")?;
            }
            "file" => {
                let saved = f.root.path().join("original-prefix");
                fs::rename(&part, &saved)?;
                fs::copy(saved, &part)?;
            }
            "directory" => {
                let dir = part.parent().unwrap();
                let saved = f.root.path().join("original-directory");
                fs::rename(dir, &saved)?;
                private_directory(dir)?;
                fs::copy(saved.join("values.part"), &part)?;
            }
            "links" => fs::hard_link(&part, f.root.path().join("unknown-link"))?,
            "symlink" => {
                #[cfg(unix)]
                {
                    fs::rename(&part, f.root.path().join("original-prefix"))?;
                    std::os::unix::fs::symlink(&f.source, &part)?;
                }
            }
            _ => unreachable!(),
        }
        let before = fs::read(&part)?;
        assert!(prepare(&f, &|| Ok(())).is_err(), "{mode}");
        assert_eq!(fs::read(&part)?, before, "{mode}");
        assert!(!f.store.blob_path(&f.hash)?.exists(), "{mode}");
        assert_eq!(
            f.store.gc(gc())?.entries[0].action,
            if matches!(mode, "catalog" | "missing_table") {
                "held_error"
            } else {
                "held_copy"
            },
            "{mode}"
        );
        assert_eq!(fs::read(&part)?, before, "{mode}");
    }
    let f = fixture()?;
    let published = prepare(&f, &|| Ok(()))?;
    drop(published);
    let dir = f.store.copy_directory(&f.hash)?;
    private_directory(&dir)?;
    let unknown = dir.join("unexpected");
    fs::write(&unknown, b"preserve even with a healthy global blob")?;
    assert!(prepare(&f, &|| Ok(())).is_err());
    assert_eq!(f.store.gc(gc())?.entries[0].action, "held_copy");
    assert_eq!(
        fs::read(&unknown)?,
        b"preserve even with a healthy global blob"
    );
    Ok(())
}

#[test]
fn cached_store_rejects_future_missing_and_symlinked_catalogs_without_recreating_them() -> Result<()>
{
    let f = fixture()?;
    drop(prepare(&f, &|| Ok(()))?);
    let blob = f.store.blob_path(&f.hash)?;
    let bytes = fs::read(&blob)?;
    let path = f.store.root().join("catalog.sqlite3");
    let catalog = f.store.connection()?;
    let version = super::super::SCHEMA_VERSION;
    catalog.execute_batch(&format!("PRAGMA user_version = {}", version + 1))?;
    assert!(f.store.status().is_err());
    assert!(f.store.gc(gc()).is_err());
    assert_eq!(
        catalog.query_row("PRAGMA user_version", [], |r| r.get::<_, i64>(0))?,
        version + 1
    );
    catalog.execute_batch(&format!("PRAGMA user_version = {version}"))?;
    drop(catalog);
    let saved = f.root.path().join("saved-catalog.sqlite3");
    fs::rename(&path, &saved)?;
    assert!(f.store.status().is_err());
    assert!(
        !path.exists(),
        "inspection must not create an empty replacement catalog"
    );
    #[cfg(unix)]
    {
        std::os::unix::fs::symlink(&saved, &path)?;
        assert!(f.store.status().is_err());
        assert!(f.store.gc(gc()).is_err());
        assert!(path.symlink_metadata()?.file_type().is_symlink());
        fs::remove_file(&path)?;
    }
    fs::rename(&saved, &path)?;
    assert_eq!(f.store.status()?.len(), 1);
    assert_eq!(fs::read(&blob)?, bytes);
    Ok(())
}

#[test]
fn a_healthy_global_copy_cannot_authorize_changed_incoming_source() -> Result<()> {
    let f = fixture()?;
    drop(prepare(&f, &|| Ok(()))?);
    let blob = f.store.blob_path(&f.hash)?;
    let original = fs::read(&blob)?;
    let mut corrupt = original.clone();
    corrupt[0] ^= 1;
    fs::write(&f.source, corrupt)?;
    assert!(prepare(&f, &|| Ok(())).is_err());
    assert_eq!(fs::read(&blob)?, original);
    assert!(f.copy_intent()?.is_none());
    Ok(())
}

#[cfg(target_os = "linux")]
#[test]
fn source_on_another_filesystem_resumes_staging_beside_the_actual_blob_destination() -> Result<()> {
    let mut f = fixture()?;
    let data = tempfile::Builder::new()
        .prefix("rnaa-shared-copy-")
        .tempdir_in("/dev/shm")?;
    assert_ne!(
        f.source.metadata()?.dev(),
        data.path().metadata()?.dev(),
        "this Linux qualification requires /dev/shm separate from project temporary storage"
    );
    f.store = SharedStore::open(data.path())?;
    let part = interrupted(&f)?;
    let target = f.store.blob_path(&f.hash)?;
    assert_eq!(part.parent().and_then(Path::parent), target.parent());
    assert_eq!(
        part.metadata()?.dev(),
        target.parent().unwrap().metadata()?.dev()
    );
    let inode = private_named_identity(&part, false)?;
    let publication = prepare(&f, &|| Ok(()))?;
    assert_eq!(Path::new(&publication.record().storage_path), target);
    assert_eq!(private_named_identity(&target, false)?, inode);
    assert_eq!(fs::read(&target)?, fs::read(&f.source)?);
    assert!(!f.copy_pending()?);
    Ok(())
}

#[cfg(unix)]
#[test]
fn explicit_source_aliases_keep_consumed_byte_authentication_on_fresh_and_cached_copies()
-> Result<()> {
    let f = fixture()?;
    let alias = f.root.path().join("input-alias");
    std::os::unix::fs::symlink(&f.source, &alias)?;
    let first = f.store.prepare_fixture(&f.db, &alias, &f.hash, f.bytes)?;
    let target = PathBuf::from(&first.record().storage_path);
    let id = private_named_identity(&target, false)?;
    drop(first);
    drop(f.store.prepare_fixture(&f.db, &alias, &f.hash, f.bytes)?);
    assert_eq!(private_named_identity(&target, false)?, id);
    let before = fs::read(&target)?;
    let mut changed = before.clone();
    changed[0] ^= 1;
    fs::write(&f.source, changed)?;
    assert!(
        f.store
            .prepare_fixture(&f.db, &alias, &f.hash, f.bytes)
            .is_err()
    );
    assert_eq!(fs::read(&target)?, before);
    assert!(alias.symlink_metadata()?.file_type().is_symlink());
    Ok(())
}

#[cfg(unix)]
fn replace_prefix(path: &Path, saved: &Path, bytes: &[u8]) -> Result<()> {
    fs::rename(path, saved)?;
    OpenOptions::new()
        .write(true)
        .create_new(true)
        .mode(0o600)
        .open(path)?
        .write_all(bytes)?;
    Ok(())
}

#[cfg(unix)]
#[derive(Clone, Copy)]
enum CopyOperation {
    Verify,
    VerifyLinkedPair,
    Append,
}

#[cfg(unix)]
fn verify_refuses_substituted_prefix(operation: CopyOperation) -> Result<()> {
    let f = fixture()?;
    let part = interrupted(&f)?;
    let target = f.store.blob_path(&f.hash)?;
    let mut intent = f.copy_intent()?.unwrap();
    let recorded = private_named_identity(&part, false)?;
    intent.bind_device(target.parent().unwrap())?;
    let original = if matches!(operation, CopyOperation::Append) {
        let prefix = fs::read(&part)?;
        assert!(!prefix.is_empty() && prefix.len() < f.bytes as usize);
        prefix
    } else {
        let bytes = fs::read(&f.source)?;
        fs::write(&part, &bytes)?;
        bytes
    };
    if matches!(operation, CopyOperation::VerifyLinkedPair) {
        fs::hard_link(&part, &target)?;
    }
    let saved = f.root.path().join("recorded-prefix");
    let replaced = std::sync::atomic::AtomicBool::new(false);
    use std::sync::atomic::Ordering::Relaxed;
    let substitute = || {
        if !replaced.swap(true, Relaxed) {
            replace_prefix(&part, &saved, &original)?;
        }
        Ok(())
    };
    let fence = &Fence::unthrottled(&substitute);
    let result = match operation {
        CopyOperation::Verify => f
            .store
            .open_verified_copy(&part, &f.hash, &intent, 1, fence)
            .map(|_| ()),
        CopyOperation::VerifyLinkedPair => f
            .store
            .verify_copy_pair(&target, &part, &f.hash, &intent, fence),
        CopyOperation::Append => f
            .store
            .copy_verified_prefix(&f.source, &part, &f.hash, &intent, fence)
            .map(drop),
    };
    assert!(replaced.load(Relaxed));
    assert!(
        result.is_err(),
        "matching bytes cannot authorize a new inode"
    );
    assert_eq!(private_named_identity(&saved, false)?, recorded);
    assert_ne!(private_named_identity(&part, false)?, recorded);
    assert_eq!(fs::read(&saved)?, original);
    assert_eq!(fs::read(&part)?, original);
    if matches!(operation, CopyOperation::VerifyLinkedPair) {
        assert_eq!(private_named_identity(&target, false)?, recorded);
    } else {
        assert!(!target.exists());
    }
    assert!(prepare(&f, &|| Ok(())).is_err());
    assert_eq!(f.store.gc(gc())?.entries[0].action, "held_copy");
    Ok(())
}

#[cfg(unix)]
#[test]
fn identical_replacement_during_verification_is_refused_without_removing_either_inode() -> Result<()>
{
    verify_refuses_substituted_prefix(CopyOperation::Verify)
}

#[cfg(unix)]
#[test]
fn linked_copy_rejects_substitution_of_the_prefix_during_target_verification() -> Result<()> {
    verify_refuses_substituted_prefix(CopyOperation::VerifyLinkedPair)
}

#[cfg(unix)]
#[test]
fn replacement_before_recording_creation_is_preserved_as_an_ambiguous_gap() -> Result<()> {
    let f = fixture()?;
    let part = f.store.copy_directory(&f.hash)?.join("values.part");
    let saved = f.root.path().join("created-prefix");
    let source = fs::read(&f.source)?;
    let prefix = &source[..32 * 1024];
    use std::sync::atomic::{AtomicBool, Ordering::Relaxed};
    let replaced = AtomicBool::new(false);
    let result = prepare(&f, &|| {
        if !replaced.load(Relaxed)
            && f.copy_intent()?.is_some_and(|i| i.state == "PREPARED")
            && part.exists()
        {
            replaced.store(true, Relaxed);
            replace_prefix(&part, &saved, prefix)?;
        }
        Ok(())
    });
    assert!(replaced.load(Relaxed));
    assert!(
        result.is_err(),
        "creation must bind the file actually opened"
    );
    assert_eq!(fs::read(&saved)?, b"");
    assert_eq!(fs::read(&part)?, prefix);
    assert_eq!(f.copy_intent()?.unwrap().state, "PREPARED");
    assert!(!f.store.blob_path(&f.hash)?.exists());
    assert!(prepare(&f, &|| Ok(())).is_err());
    assert_eq!(f.store.gc(gc())?.entries[0].action, "held_copy");
    Ok(())
}

#[cfg(unix)]
#[test]
fn replacement_before_mutable_open_cannot_receive_even_a_valid_source_suffix() -> Result<()> {
    verify_refuses_substituted_prefix(CopyOperation::Append)
}
