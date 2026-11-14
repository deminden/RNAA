use super::*;
use crate::ProjectConfig;

struct Fixture {
    root: tempfile::TempDir,
    store: SharedStore,
    db: Database,
    source: PathBuf,
    hash: String,
    bytes: u64,
}
fn fixture() -> Result<Fixture> {
    let root = tempfile::tempdir()?;
    let store = SharedStore::open(&root.path().join("store"))?;
    let project = root.path().join("project");
    fs::create_dir(&project)?;
    let db = Database::create(&project, &ProjectConfig::default())?;
    let source = project.join("values.h5");
    let values = (0..256 * 1024).map(|n| (n % 251) as u8).collect::<Vec<_>>();
    fs::write(&source, values)?;
    let hash = crate::util::compute_sha256(&source)?;
    Ok(Fixture {
        root,
        store,
        db,
        source,
        hash,
        bytes: 256 * 1024,
    })
}
fn prepare(f: &Fixture, check: &dyn Fn() -> Result<()>) -> Result<BlobPublication> {
    f.store
        .prepare_checked(&f.db, &f.source, &f.hash, f.bytes, check)
}
fn interrupted(f: &Fixture) -> Result<PathBuf> {
    let part = f.store.copy_directory(&f.hash)?.join("values.part");
    let result = prepare(f, &|| {
        if part
            .metadata()
            .is_ok_and(|m| m.len() >= 64 * 1024 && m.len() < f.bytes)
        {
            bail!("controlled partial copy cancellation");
        }
        Ok(())
    });
    assert!(
        format!("{:#}", result.err().context("copy must interrupt")?)
            .contains("controlled partial")
    );
    assert!(!f.store.blob_path(&f.hash)?.exists());
    assert_eq!(f.store.copy_intent(&f.hash)?.unwrap().state, "WRITING");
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
    let id = Identity::capture(&part, false)?;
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
    assert_eq!(Identity::capture(target, false)?, id);
    assert_eq!(fs::read(target)?, fs::read(&f.source)?);
    assert!(!f.store.copy_pending(&f.hash)?);
    assert!(f.store.copy_intent(&f.hash)?.is_none());
    drop(publication);
    let second = prepare(&f, &|| Ok(()))?;
    assert_eq!(
        Identity::capture(Path::new(&second.record().storage_path), false)?,
        id
    );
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
    catalog.pragma_update(None, "user_version", 6)?;
    assert!(f.store.status().is_err());
    assert!(f.store.gc(gc()).is_err());
    assert_eq!(
        catalog.pragma_query_value(None, "user_version", |r| r.get::<_, i64>(0))?,
        6
    );
    catalog.pragma_update(None, "user_version", 5)?;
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
    assert!(f.store.copy_intent(&f.hash)?.is_none());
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
    let inode = Identity::capture(&part, false)?;
    let publication = prepare(&f, &|| Ok(()))?;
    assert_eq!(Path::new(&publication.record().storage_path), target);
    assert_eq!(Identity::capture(&target, false)?, inode);
    assert_eq!(fs::read(&target)?, fs::read(&f.source)?);
    assert!(!f.store.copy_pending(&f.hash)?);
    Ok(())
}

#[cfg(unix)]
#[test]
fn explicit_source_aliases_keep_consumed_byte_authentication_on_fresh_and_cached_copies()
-> Result<()> {
    let f = fixture()?;
    let alias = f.root.path().join("input-alias");
    std::os::unix::fs::symlink(&f.source, &alias)?;
    let first = f.store.prepare(&f.db, &alias, &f.hash, f.bytes)?;
    let target = PathBuf::from(&first.record().storage_path);
    let id = Identity::capture(&target, false)?;
    drop(first);
    drop(f.store.prepare(&f.db, &alias, &f.hash, f.bytes)?);
    assert_eq!(Identity::capture(&target, false)?, id);
    let before = fs::read(&target)?;
    let mut changed = before.clone();
    changed[0] ^= 1;
    fs::write(&f.source, changed)?;
    assert!(f.store.prepare(&f.db, &alias, &f.hash, f.bytes).is_err());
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
#[test]
fn identical_replacement_during_verification_is_refused_without_removing_either_inode() -> Result<()>
{
    let f = fixture()?;
    let part = interrupted(&f)?;
    let intent = f.store.copy_intent(&f.hash)?.unwrap();
    let original = fs::read(&f.source)?;
    fs::write(&part, &original)?;
    let saved = f.root.path().join("recorded-prefix");
    let replaced = std::cell::Cell::new(false);
    let result = f.store.verify_copy_file(&part, &f.hash, &intent, 1, &|| {
        if !replaced.replace(true) {
            replace_prefix(&part, &saved, &original)?;
        }
        Ok(())
    });
    assert!(replaced.get());
    assert!(
        result.is_err(),
        "matching bytes cannot authorize a new inode"
    );
    assert_eq!(Some(Identity::capture(&saved, false)?), intent.file);
    assert_ne!(Some(Identity::capture(&part, false)?), intent.file);
    assert_eq!(fs::read(&saved)?, original);
    assert_eq!(fs::read(&part)?, original);
    assert!(prepare(&f, &|| Ok(())).is_err());
    assert_eq!(f.store.gc(gc())?.entries[0].action, "held_copy");
    Ok(())
}

#[cfg(unix)]
#[test]
fn replacement_before_recording_creation_is_preserved_as_an_ambiguous_gap() -> Result<()> {
    let f = fixture()?;
    let part = f.store.copy_directory(&f.hash)?.join("values.part");
    let saved = f.root.path().join("created-prefix");
    let source = fs::read(&f.source)?;
    let prefix = &source[..32 * 1024];
    let replaced = std::cell::Cell::new(false);
    let result = prepare(&f, &|| {
        if !replaced.get()
            && f.store
                .copy_intent(&f.hash)?
                .is_some_and(|i| i.state == "PREPARED")
            && part.exists()
        {
            replaced.set(true);
            replace_prefix(&part, &saved, prefix)?;
        }
        Ok(())
    });
    assert!(replaced.get());
    assert!(
        result.is_err(),
        "creation must bind the file actually opened"
    );
    assert_eq!(fs::read(&saved)?, b"");
    assert_eq!(fs::read(&part)?, prefix);
    assert_eq!(f.store.copy_intent(&f.hash)?.unwrap().state, "PREPARED");
    assert!(!f.store.blob_path(&f.hash)?.exists());
    assert!(prepare(&f, &|| Ok(())).is_err());
    assert_eq!(f.store.gc(gc())?.entries[0].action, "held_copy");
    Ok(())
}

#[cfg(unix)]
#[test]
fn replacement_before_mutable_open_cannot_receive_even_a_valid_source_suffix() -> Result<()> {
    let f = fixture()?;
    let part = interrupted(&f)?;
    let intent = f.store.copy_intent(&f.hash)?.unwrap();
    let prefix = fs::read(&part)?;
    assert!(!prefix.is_empty() && prefix.len() < f.bytes as usize);
    let saved = f.root.path().join("owned-before-open");
    let replaced = std::cell::Cell::new(false);
    let result = f
        .store
        .copy_verified_prefix(&f.source, &part, &f.hash, &intent, &|| {
            if !replaced.replace(true) {
                replace_prefix(&part, &saved, &prefix)?;
            }
            Ok(())
        });
    assert!(replaced.get() && result.is_err());
    assert_eq!(Some(Identity::capture(&saved, false)?), intent.file);
    assert_ne!(Some(Identity::capture(&part, false)?), intent.file);
    assert_eq!(fs::read(&saved)?, prefix);
    assert_eq!(
        fs::read(&part)?,
        prefix,
        "unknown file must not be appended"
    );
    assert!(!f.store.blob_path(&f.hash)?.exists());
    assert_eq!(f.store.gc(gc())?.entries[0].action, "held_copy");
    Ok(())
}
