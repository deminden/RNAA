use super::*;
use sha2::{Digest, Sha256};
#[cfg(unix)]
use std::os::unix::fs::{DirBuilderExt, MetadataExt, OpenOptionsExt, PermissionsExt};
use std::{
    fs::TryLockError,
    fs::{self, OpenOptions},
    io::{Read, Write},
};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Identity {
    device: u64,
    inode: u64,
}
impl Identity {
    pub fn from_metadata(m: &fs::Metadata, directory: bool) -> Result<Self> {
        if directory && !m.is_dir() || !directory && !m.is_file() || m.file_type().is_symlink() {
            bail!("codec scratch requires a real directory or regular file");
        }
        #[cfg(unix)]
        {
            if !directory && m.nlink() != 1 {
                bail!("codec scratch has unexpected hardlinks");
            }
            Ok(Self {
                device: m.dev(),
                inode: m.ino(),
            })
        }
        #[cfg(not(unix))]
        {
            bail!("codec scratch requires a qualified Unix filesystem")
        }
    }
    pub fn capture(path: &Path, directory: bool) -> Result<Self> {
        Self::from_metadata(&path.symlink_metadata()?, directory)
    }
}
pub(super) fn private(m: &fs::Metadata) -> Result<()> {
    #[cfg(unix)]
    if m.permissions().mode() & 0o077 != 0 {
        bail!("codec scratch permissions are not private");
    }
    Ok(())
}
pub(super) fn sync_directory(path: &Path) -> Result<()> {
    File::open(path)?.sync_all()?;
    Ok(())
}
pub(super) fn present(path: &Path) -> Result<bool> {
    match path.symlink_metadata() {
        Ok(_) => Ok(true),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(false),
        Err(e) => Err(e.into()),
    }
}
/// Directory handoffs must not replace even an empty, unowned destination that
/// appears after validation. Unsupported filesystems fail without a fallback.
pub(super) fn move_new(source: &Path, target: &Path) -> Result<()> {
    #[cfg(any(target_os = "linux", target_os = "macos"))]
    {
        use std::{ffi::CString, os::unix::ffi::OsStrExt};
        let source = CString::new(source.as_os_str().as_bytes())?;
        let target = CString::new(target.as_os_str().as_bytes())?;
        // Both NUL-terminated path buffers live through the call. The kernel
        // performs the absent-destination check atomically with the rename.
        #[cfg(target_os = "linux")]
        let result = unsafe {
            libc::renameat2(
                libc::AT_FDCWD,
                source.as_ptr(),
                libc::AT_FDCWD,
                target.as_ptr(),
                libc::RENAME_NOREPLACE,
            )
        };
        #[cfg(target_os = "macos")]
        let result =
            unsafe { libc::renamex_np(source.as_ptr(), target.as_ptr(), libc::RENAME_EXCL) };
        if result != 0 {
            return Err(std::io::Error::last_os_error()).context(
                "codec scratch directory handoff refused; preserve source and destination",
            );
        }
        Ok(())
    }
    #[cfg(not(any(target_os = "linux", target_os = "macos")))]
    {
        let _ = (source, target);
        bail!("codec scratch requires qualified atomic no-replace directory handoffs");
    }
}
pub(super) fn create_directory(path: &Path) -> Result<()> {
    let mut builder = fs::DirBuilder::new();
    #[cfg(unix)]
    builder.mode(0o700);
    builder.create(path)?;
    sync_directory(path.parent().context("codec directory parent missing")?)
}
fn open(path: &Path) -> Result<File> {
    let mut options = OpenOptions::new();
    options.read(true);
    #[cfg(unix)]
    options.custom_flags(libc::O_NOFOLLOW);
    let file = options.open(path)?;
    Identity::from_metadata(&file.metadata()?, false)?;
    private(&file.metadata()?)?;
    if Identity::from_metadata(&file.metadata()?, false)? != Identity::capture(path, false)? {
        bail!("opened codec metadata was substituted");
    }
    Ok(file)
}
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(super) struct Header {
    schema_version: u32,
    pub namespace_id: String,
    base: PathBuf,
    base_identity: Identity,
    root: Identity,
    records: Identity,
    live: Identity,
    trash: Identity,
    lock: Identity,
}
#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Envelope<T> {
    sha256: String,
    value: T,
}
fn encode<T: Serialize>(value: &T) -> Result<Vec<u8>> {
    let digest = hex::encode(Sha256::digest(serde_json::to_vec(value)?));
    let bytes = serde_json::to_vec(&Envelope {
        sha256: digest,
        value,
    })?;
    if bytes.len() as u64 > RECORD_BYTES {
        bail!("codec metadata exceeds its bounded envelope");
    }
    Ok(bytes)
}
fn decode<T: Serialize + serde::de::DeserializeOwned>(path: &Path) -> Result<T> {
    let mut file = open(path)?;
    let before = file.metadata()?;
    if before.len() > RECORD_BYTES {
        bail!("codec metadata exceeds its bounded envelope");
    }
    let mut bytes = Vec::new();
    Read::by_ref(&mut file)
        .take(RECORD_BYTES + 1)
        .read_to_end(&mut bytes)?;
    if bytes.len() as u64 != before.len() || bytes.len() as u64 > RECORD_BYTES {
        bail!("codec metadata changed while reading");
    }
    let envelope: Envelope<T> = serde_json::from_slice(&bytes)?;
    if envelope.sha256 != hex::encode(Sha256::digest(serde_json::to_vec(&envelope.value)?)) {
        bail!("codec metadata checksum differs");
    }
    if Identity::from_metadata(&file.metadata()?, false)? != Identity::capture(path, false)? {
        bail!("codec metadata path changed while reading");
    }
    Ok(envelope.value)
}
fn atomic_write(path: &Path, bytes: &[u8]) -> Result<()> {
    let parent = path.parent().context("codec journal parent missing")?;
    // A killed metadata write may leave a small unindexed .journal-* file.
    // It never authorizes payload deletion and is preserved by maintenance.
    let mut temporary = tempfile::Builder::new()
        .prefix(".journal-")
        .tempfile_in(parent)?;
    #[cfg(unix)]
    temporary
        .as_file()
        .set_permissions(fs::Permissions::from_mode(0o600))?;
    temporary.write_all(bytes)?;
    temporary.as_file().sync_all()?;
    temporary.persist(path).map_err(|e| e.error)?;
    sync_directory(parent)
}

pub(super) struct Namespace {
    pub base: PathBuf,
    pub root: PathBuf,
    pub header: Header,
}
impl Namespace {
    pub fn create(base: &Path) -> Result<(Self, File)> {
        let base = fs::canonicalize(base)?;
        let root = base.join(NAMESPACE);
        match fs::symlink_metadata(&root) {
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
                create_directory(&root)?;
                for name in ["records", "live", "trash"] {
                    create_directory(&root.join(name))?;
                }
                let mut options = OpenOptions::new();
                options.read(true).write(true).create_new(true);
                #[cfg(unix)]
                options.mode(0o600).custom_flags(libc::O_NOFOLLOW);
                let lock = options.open(root.join("lock"))?;
                lock.sync_all()?;
                let header = Header {
                    schema_version: 1,
                    namespace_id: uuid::Uuid::new_v4().to_string(),
                    base: base.clone(),
                    base_identity: Identity::capture(&base, true)?,
                    root: Identity::capture(&root, true)?,
                    records: Identity::capture(&root.join("records"), true)?,
                    live: Identity::capture(&root.join("live"), true)?,
                    trash: Identity::capture(&root.join("trash"), true)?,
                    lock: Identity::from_metadata(&lock.metadata()?, false)?,
                };
                atomic_write(&root.join("namespace.json"), &encode(&header)?)?;
            }
            Err(e) => return Err(e.into()),
            Ok(_) => {}
        }
        let namespace = Self::load(&base)?.context("codec namespace disappeared")?;
        let lock = namespace
            .lock(false)?
            .context("codec scratch maintenance is busy; retry")?;
        namespace.validate()?;
        Ok((namespace, lock))
    }
    pub fn load(base: &Path) -> Result<Option<Self>> {
        let base = fs::canonicalize(base)?;
        let root = base.join(NAMESPACE);
        match root.symlink_metadata() {
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
            Err(e) => return Err(e.into()),
            Ok(m) => {
                Identity::from_metadata(&m, true)?;
                private(&m)?;
            }
        }
        let header: Header = decode(&root.join("namespace.json"))?;
        let value = Self { base, root, header };
        value.validate()?;
        Ok(Some(value))
    }
    pub fn validate(&self) -> Result<()> {
        uuid::Uuid::parse_str(&self.header.namespace_id)?;
        if self.header.schema_version != 1
            || self.base != self.header.base
            || fs::canonicalize(&self.base)? != self.base
            || Identity::capture(&self.base, true)? != self.header.base_identity
        {
            bail!("codec staging root changed");
        }
        for (path, id) in [
            (&self.root, self.header.root),
            (&self.root.join("records"), self.header.records),
            (&self.root.join("live"), self.header.live),
            (&self.root.join("trash"), self.header.trash),
        ] {
            if Identity::capture(path, true)? != id {
                bail!("codec namespace directory changed");
            }
            private(&path.symlink_metadata()?)?;
        }
        if Identity::capture(&self.root.join("lock"), false)? != self.header.lock {
            bail!("codec namespace lock changed");
        }
        private(&self.root.join("lock").symlink_metadata()?)?;
        Ok(())
    }
    /// Streaming accesses active paths only. Full journal/header checks still
    /// precede creation, publication and cleanup; no journal decode per row.
    pub fn check_active(&self) -> Result<()> {
        if Identity::capture(&self.base, true)? != self.header.base_identity {
            bail!("codec staging root changed");
        }
        for (path, expected) in [
            (&self.root, self.header.root),
            (&self.root.join("live"), self.header.live),
        ] {
            let metadata = path.symlink_metadata()?;
            if Identity::from_metadata(&metadata, true)? != expected {
                bail!("active codec namespace changed");
            }
            private(&metadata)?;
        }
        Ok(())
    }
    pub fn validate_destination(&self, destination: &ScratchDestination) -> Result<()> {
        self.validate()?;
        if self.base != destination.staging
            || self.header.base_identity != destination.staging_identity
            || self.header.root.device != destination.staging_identity.device
            || self.header.live.device != destination.staging_identity.device
            || self.header.records.device != destination.staging_identity.device
            || self.header.trash.device != destination.staging_identity.device
        {
            bail!("codec namespace differs from its admitted filesystem");
        }
        Ok(())
    }
    pub fn validate_payload_device(&self, identity: Identity) -> Result<()> {
        if identity.device != self.header.base_identity.device {
            bail!("codec scratch output is on an unadmitted filesystem");
        }
        Ok(())
    }
    pub fn lock(&self, exclusive: bool) -> Result<Option<File>> {
        self.validate()?;
        let file = open(&self.root.join("lock"))?;
        let result = if exclusive {
            file.try_lock()
        } else {
            file.try_lock_shared()
        };
        match result {
            Ok(()) => {
                self.validate()?;
                Ok(Some(file))
            }
            Err(TryLockError::WouldBlock) => Ok(None),
            Err(TryLockError::Error(e)) => Err(e.into()),
        }
    }
    fn record_path(&self, id: &str) -> Result<PathBuf> {
        uuid::Uuid::parse_str(id)?;
        Ok(self.root.join("records").join(format!("{id}.json")))
    }
    pub fn read(&self, id: &str) -> Result<Record> {
        self.validate()?;
        if decode::<Header>(&self.root.join("namespace.json"))? != self.header {
            bail!("codec namespace journal changed");
        }
        let record: Record = decode(&self.record_path(id)?)?;
        if record.schema_version != 1
            || record.namespace_id != self.header.namespace_id
            || record.operation_id != id
            || record.purpose != "retained-text-to-hdf5-v1"
        {
            bail!("codec journal identity differs");
        }
        if record.file.is_some() && record.directory.is_none() {
            bail!("codec file has no recorded directory");
        }
        if record.state == State::Prepared
            && (record.directory.is_some() || record.file.is_some() || record.payload.is_some())
            || record.directory.is_none()
                && !matches!(record.state, State::Prepared | State::Discarded)
            || matches!(
                record.state,
                State::Prepared | State::Writing | State::Discarding | State::Discarded
            ) && (record.payload.is_some()
                || record.trashed_at_ms.is_some()
                || record.purge_after_ms.is_some())
        {
            bail!("codec journal state has incompatible ownership fields");
        }
        if let Some(payload) = &record.payload
            && (Some(payload.identity) != record.file
                || payload.bytes > record.maximum_output
                || payload.sha256.len() != 64
                || !payload.sha256.bytes().all(|b| b.is_ascii_hexdigit()))
        {
            bail!("invalid codec payload receipt");
        }
        if (record.trashed_at_ms.is_some() != record.purge_after_ms.is_some())
            || record
                .trashed_at_ms
                .zip(record.purge_after_ms)
                .is_some_and(|(a, b)| a > b)
            || matches!(
                record.state,
                State::Trashing
                    | State::Trashed
                    | State::Restoring
                    | State::Abandoned
                    | State::Purging
                    | State::Purged
            ) && record.trashed_at_ms.is_none()
        {
            bail!("invalid codec trash deadline");
        }
        Ok(record)
    }
    pub fn write(&self, record: &Record) -> Result<()> {
        self.validate()?;
        if decode::<Header>(&self.root.join("namespace.json"))? != self.header {
            bail!("codec namespace journal changed");
        }
        atomic_write(&self.record_path(&record.operation_id)?, &encode(record)?)?;
        self.validate()
    }
    pub fn live(&self, record: &Record) -> PathBuf {
        self.root.join("live").join(&record.operation_id)
    }
    pub fn location(&self, record: &Record, trash: bool) -> PathBuf {
        self.root
            .join(if trash { "trash" } else { "live" })
            .join(&record.operation_id)
    }
    pub fn verify_directory(
        &self,
        record: &Record,
        trash: bool,
        allow_missing: bool,
    ) -> Result<bool> {
        self.validate()?;
        let path = self.location(record, trash);
        match path.symlink_metadata() {
            Err(e) if e.kind() == std::io::ErrorKind::NotFound && allow_missing => {
                return Ok(false);
            }
            Err(e) => return Err(e.into()),
            Ok(m) => {
                if Some(Identity::from_metadata(&m, true)?) != record.directory {
                    bail!("codec scratch directory identity changed");
                }
                private(&m)?;
            }
        }
        for entry in fs::read_dir(&path)? {
            let entry = entry?;
            if entry.file_name() != "values.h5"
                || record.file.is_none()
                || Some(Identity::capture(&entry.path(), false)?) != record.file
            {
                bail!("codec scratch contains an unowned or substituted entry");
            }
            private(&entry.metadata()?)?;
        }
        Ok(true)
    }
    pub fn remove_owned(
        &self,
        record: &Record,
        trash: bool,
        partial: bool,
        check: &impl Fn() -> Result<()>,
    ) -> Result<()> {
        check()?;
        if !self.verify_directory(record, trash, partial)? {
            return Ok(());
        }
        let path = self.location(record, trash);
        let file = path.join("values.h5");
        if present(&file)? {
            if Some(Identity::capture(&file, false)?) != record.file {
                bail!("codec deletion inode changed");
            }
            fs::remove_file(&file)?;
            sync_directory(&path)?;
        }
        check()?;
        self.verify_directory(record, trash, false)?;
        fs::remove_dir(&path)?;
        sync_directory(path.parent().unwrap())?;
        check()
    }
}
