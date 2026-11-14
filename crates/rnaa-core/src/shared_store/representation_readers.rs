//! Normal derived readers use nonblocking OS exclusion and read-only catalog
//! snapshots. They never migrate, revive, repair or create global payloads.
use super::*;
use crate::ManifestArtifact;
use rusqlite::OpenFlags;

pub(crate) struct RepresentationBlob {
    store: SharedStore,
    file: ManifestArtifact,
    owner: ownership::Owner,
    _lock: File,
}
impl RepresentationBlob {
    pub(crate) fn physical(&self) -> &ManifestArtifact {
        &self.file
    }
    pub(crate) fn verify(&self, check: &impl Fn() -> Result<()>) -> Result<()> {
        let conn = read_catalog(&self.store)?;
        verify_owner(&conn, &self.owner)?;
        let (bytes, live) = blob_state(&conn, &self.file.checksum)?;
        if bytes != self.file.bytes || !live {
            bail!("pinned representation blob changed catalog state");
        }
        verify_blob(&self.store, &conn, &self.file, check)
    }
}
fn verify_owner(conn: &Connection, owner: &ownership::Owner) -> Result<()> {
    let present:bool=conn.query_row("SELECT EXISTS(SELECT 1 FROM owners WHERE sha256=?1 AND project_db=?2 AND project_id=?3 AND artifact_path=?4 AND generation_id=?5 AND authority='REPRESENTATION' AND authority_sha256=?6 AND state IN ('PREPARED','COMMITTED'))",params![owner.sha256,owner.project_db,owner.project_id,owner.artifact_path,owner.generation_id,owner.authority.digest()],|r|r.get(0))?;
    if !present {
        bail!("pinned representation lost its mandatory global owner authority");
    }
    Ok(())
}
fn read_catalog(store: &SharedStore) -> Result<Connection> {
    let path = store.root().join("catalog.sqlite3");
    let metadata = path.symlink_metadata()?;
    if !metadata.is_file() || metadata.file_type().is_symlink() {
        bail!("representation catalog must remain a regular file");
    }
    let conn = Connection::open_with_flags(
        path,
        OpenFlags::SQLITE_OPEN_READ_ONLY | OpenFlags::SQLITE_OPEN_NOFOLLOW,
    )?;
    conn.busy_timeout(Duration::from_secs(5))?;
    if SharedStore::catalog_version(&conn)? != 5 {
        bail!("representation reader requires supported global ownership authority");
    }
    Ok(conn)
}
fn blob_state(conn: &Connection, sha: &str) -> Result<(u64, bool)> {
    Ok(conn.query_row(
        "SELECT bytes,state='LIVE' FROM blobs WHERE sha256=?1",
        [sha],
        |r| Ok((read_u64(r, 0)?, r.get(1)?)),
    )?)
}
fn verify_blob(
    store: &SharedStore,
    conn: &Connection,
    file: &ManifestArtifact,
    check: &impl Fn() -> Result<()>,
) -> Result<()> {
    let pending: bool = conn.query_row(
        "SELECT EXISTS(SELECT 1 FROM blob_copies WHERE sha256=?1)",
        [&file.checksum],
        |r| r.get(0),
    )?;
    let blob = store.blob_path(&file.checksum)?;
    let stage = blob
        .parent()
        .unwrap()
        .join(format!(".copy-{}", file.checksum));
    if pending || stage.symlink_metadata().is_ok() {
        bail!("unfinished representation copy must be recovered before reading");
    }
    let metadata = blob.symlink_metadata()?;
    if !metadata.is_file()
        || metadata.file_type().is_symlink()
        || !metadata.permissions().readonly()
    {
        bail!("shared representation blob is not immutable regular data");
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        if metadata.nlink() != 1 {
            bail!("shared representation blob has unknown links");
        }
    }
    if !file.matches_file_checked(check)? {
        bail!("shared representation consumed bytes changed");
    }
    Ok(())
}
pub(crate) fn try_pin(
    db: &Database,
    descriptor: &crate::generations::representations::SharedRepresentation,
    digest: &str,
    check: &impl Fn() -> Result<()>,
) -> Result<Option<RepresentationBlob>> {
    check()?;
    let root = fs::canonicalize(descriptor.shared_root())?;
    let derived = descriptor.physical();
    let owner = ownership::Owner::incoming(
        db,
        Path::new(&derived.path),
        &derived.checksum,
        Some(descriptor.generation_id().into()),
        ownership::Authority::Representation(digest.into()),
    )?;
    let store = SharedStore { root };
    // The catalog and existing managed directories are checked without invoking
    // the writable store constructor or its schema/journal initialization.
    let conn = read_catalog(&store)?;
    verify_owner(&conn, &owner)?;
    let (bytes, live) = blob_state(&conn, &derived.checksum)?;
    if bytes != derived.bytes || !live {
        bail!("shared representation blob differs from its committed project intent");
    }
    let Some(lock) = lock_existing(&store, &derived.checksum)? else {
        return Ok(None);
    };
    let file = ManifestArtifact {
        path: store.blob_path(&derived.checksum)?.display().to_string(),
        ..derived.clone()
    };
    verify_blob(&store, &conn, &file, check)?;
    let reader = RepresentationBlob {
        store,
        file,
        owner,
        _lock: lock,
    };
    reader.verify(check)?;
    Ok(Some(reader))
}

fn lock_existing(store: &SharedStore, sha: &str) -> Result<Option<File>> {
    let _ = store.blob_path(sha)?;
    let path = store.checked_path(Path::new(&format!(".locks/{sha}.lock")), false)?;
    if !path.symlink_metadata()?.is_file() {
        bail!("representation lock is not a regular file");
    }
    let mut options = fs::OpenOptions::new();
    options.read(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        options.custom_flags(libc::O_NOFOLLOW | libc::O_NONBLOCK);
    }
    let file = options.open(&path)?;
    if !file.metadata()?.is_file() {
        bail!("opened representation lock is not a regular file");
    }
    let validate = || -> Result<()> {
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            let fd = file.metadata()?;
            let named = path.symlink_metadata()?;
            if !named.is_file() || (fd.dev(), fd.ino()) != (named.dev(), named.ino()) {
                bail!("representation lock was substituted while opening");
            }
        }
        Ok(())
    };
    validate()?;
    match file.try_lock_shared() {
        Ok(()) => {
            validate()?;
            Ok(Some(file))
        }
        Err(std::fs::TryLockError::WouldBlock) => Ok(None),
        Err(std::fs::TryLockError::Error(error)) => Err(error.into()),
    }
}
pub(crate) fn available(root: &Path, sha: &str) -> Result<bool> {
    let canonical = fs::canonicalize(root)?;
    if canonical != root {
        bail!("waiting representation root was redirected");
    }
    let store = SharedStore { root: canonical };
    Ok(lock_existing(&store, sha)?.is_some())
}
