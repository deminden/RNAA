//! Store-wide ownership with a pinned handoff from project publication.
//! Blob locks are always taken before short catalog transactions. Project SQLite
//! reads never run inside a store transaction; unresolved projects retain owners.
mod batch;
mod copy;
mod files;
mod gc;
mod legacy;
mod ownership;
pub(crate) mod representation_readers;
mod representations;
mod results;
mod retained;
mod views;
pub use legacy::{LegacyImportEntry, LegacyImportOptions, LegacyImportReport};
pub use results::{SharedResult, SharedResultClaim, SharedResultKey, SuspendedSharedResult};
pub use views::{VIEW_MEMORY_BYTES, VIEW_STAGING_BYTES, ViewMethod, ViewPolicy};
#[cfg(test)]
mod catalog_tests;
#[cfg(test)]
mod tests;
#[cfg(test)]
use crate::util::compute_sha256;
use crate::{
    Database, SharedBlobRecord,
    util::{file_size, now_rfc3339},
};
use anyhow::{Context, Result, bail};
const APPLICATION_ID: i64 = 0x524e4141;
pub use gc::{GcEntry, GcOptions, GcReport};
use rusqlite::{Connection, OptionalExtension, TransactionBehavior, params};
use serde::Serialize;
use std::{
    fs::{self, File},
    path::{Path, PathBuf},
    time::Duration,
};

#[derive(Clone, Debug)]
pub struct SharedStore {
    root: PathBuf,
}

fn read_u64(row: &rusqlite::Row<'_>, index: usize) -> rusqlite::Result<u64> {
    let value: i64 = row.get(index)?;
    u64::try_from(value).map_err(|error| {
        rusqlite::Error::FromSqlConversionFailure(
            index,
            rusqlite::types::Type::Integer,
            Box::new(error),
        )
    })
}

/// Holds writer exclusion until the project transaction and store handoff finish.
/// A crash leaves a durable PREPARED owner which collection must reconcile.
pub struct BlobPublication {
    db: Database,
    _project_pin: ProjectExclusion,
    store: SharedStore,
    owner: ownership::Owner,
    record: SharedBlobRecord,
    _lock: std::sync::Arc<File>,
}

#[derive(Clone)]
enum ProjectExclusion {
    Reader {
        _pin: std::sync::Arc<crate::generations::GenerationStorePin>,
    },
    Maintenance(std::sync::Arc<crate::generations::pins::MaintenanceGuard>),
    Representation(std::sync::Arc<crate::generations::representations::sharing::Authority>),
}
/// One handoff retains both project-before-blob exclusions together.
struct PublicationExclusion {
    project: ProjectExclusion,
    blob: std::sync::Arc<File>,
}
impl BlobPublication {
    pub fn record(&self) -> &SharedBlobRecord {
        &self.record
    }
    /// Register another output with identical content under the same exclusion.
    /// Batch publishers acquire distinct hashes in sorted order and use this
    /// handoff for duplicates instead of waiting for a lock they already hold.
    pub fn prepare_alias(&self, source: &Path) -> Result<Self> {
        self.prepare_alias_checked(source, &|| self.db.check_job())
    }
    pub(crate) fn prepare_alias_checked(
        &self,
        source: &Path,
        check: &dyn Fn() -> Result<()>,
    ) -> Result<Self> {
        if matches!(&self._project_pin, ProjectExclusion::Representation(_)) {
            bail!("each derived representation alias requires its own sharing intent");
        }
        if let ProjectExclusion::Maintenance(guard) = &self._project_pin {
            self.store.validate_retained_preparation(
                &self.db,
                guard,
                source,
                &self.record.checksum,
                self.record.bytes,
            )?;
        }
        self.store
            .verify_file_checked(source, &self.record.checksum, self.record.bytes, check)?;
        self.store.prepare_locked(
            &self.db,
            source,
            &self.record.checksum,
            self.record.bytes,
            PublicationExclusion {
                blob: self._lock.clone(),
                project: self._project_pin.clone(),
            },
            check,
        )
    }
    pub fn finish(&self) -> Result<()> {
        if !matches!(&self._project_pin, ProjectExclusion::Reader { .. }) {
            bail!("retained publication requires its scoped maintenance finalizer");
        }
        let ownership::Proof::Present(generation) = ownership::prove(&self.store, &self.owner)?
        else {
            bail!("shared blob publication is not committed in its project");
        };
        self.mark_committed(generation)
    }
    pub(crate) fn mark_committed(&self, generation: Option<String>) -> Result<()> {
        let changed = self.store.connection()?.execute(
            "UPDATE owners SET state='COMMITTED',generation_id=?1
             WHERE sha256=?2 AND project_db=?3 AND project_id=?4 AND artifact_path=?5 AND authority=?6 AND authority_sha256 IS ?7",
            params![
                generation,
                self.owner.sha256,
                self.owner.project_db,
                self.owner.project_id,
                self.owner.artifact_path,
                self.owner.authority.name(),self.owner.authority.digest()
            ],
        )?;
        if changed != 1 {
            bail!("shared publication reservation changed before finalization");
        }
        Ok(())
    }
}

/// A reader keeps both an inspectable durable pin and a shared OS lock. Expiry or
/// a stopped heartbeat can never authorize deletion underneath a live reader.
pub struct BlobReader {
    store: SharedStore,
    pin: String,
    record: SharedBlobRecord,
    _lock: File,
}
impl BlobReader {
    pub fn record(&self) -> &SharedBlobRecord {
        &self.record
    }
}
impl Drop for BlobReader {
    fn drop(&mut self) {
        if let Ok(connection) = self.store.connection() {
            let _ = connection.execute("DELETE FROM pins WHERE pin_id=?1", [&self.pin]);
        }
    }
}

#[derive(Debug, Serialize)]
pub struct BlobStatus {
    pub sha256: String,
    pub bytes: u64,
    pub state: String,
    pub legacy_hold: bool,
    pub owners: u64,
    pub prepared_owners: u64,
    pub reader_pins: u64,
    pub trashed_at_ms: Option<i64>,
    pub purge_after_ms: Option<i64>,
    pub legacy_import_id: Option<String>,
}

impl SharedStore {
    /// The same explicit configuration/environment precedence for CLI and library
    /// producers. Relative destinations are resolved against the project root.
    pub fn configured_root(configured: &str, project_root: &Path) -> Option<PathBuf> {
        let configured = configured.trim();
        let value = if configured.is_empty() {
            std::env::var("RNAA_SHARED_ROOT").ok()?
        } else {
            configured.to_owned()
        };
        let value = value.trim();
        if value.is_empty() {
            return None;
        }
        let path = PathBuf::from(value);
        Some(if path.is_absolute() {
            path
        } else {
            project_root.join(path)
        })
    }
    pub fn open(root: &Path) -> Result<Self> {
        fs::create_dir_all(root)?;
        let store = Self {
            root: fs::canonicalize(root)?,
        };
        for name in ["blobs/sha256", "trash", ".locks", ".imports"] {
            store.checked_path(Path::new(name), true)?;
        }
        // WAL mode changes precede the migration transaction and need their own
        // exclusion. Release this lock before any blob publication/GC locking.
        let _initialization_lock = store.initialization_lock()?;
        let path = store.root.join("catalog.sqlite3");
        if path
            .symlink_metadata()
            .is_ok_and(|metadata| !metadata.is_file())
        {
            bail!("shared catalog must be a regular file");
        }
        // Inspect a future or unrelated catalog without changing its journal
        // mode or letting a read-write connection recover somebody else's DB.
        if path.try_exists()? {
            let observed = Connection::open_with_flags(
                &path,
                rusqlite::OpenFlags::SQLITE_OPEN_READ_ONLY
                    | rusqlite::OpenFlags::SQLITE_OPEN_NOFOLLOW,
            )?;
            observed.busy_timeout(Duration::from_secs(15))?;
            Self::catalog_version(&observed)?;
        }
        let mut connection = store.open_connection(true)?;
        Self::catalog_version(&connection)?;
        connection
            .pragma_update(None, "journal_mode", "WAL")
            .context("failed to select shared catalog WAL mode")?;
        let transaction = connection.transaction_with_behavior(TransactionBehavior::Immediate)?;
        // Read the version after taking SQLite's writer: simultaneous initializers
        // must observe the upgrade completed by the previous lock holder.
        let version = Self::catalog_version(&transaction)?;
        if version < 1 {
            transaction.execute_batch(include_str!("schema.sql"))?;
        }
        if version < 2 {
            transaction.execute_batch(include_str!("legacy_schema.sql"))?;
            transaction.execute_batch("ALTER TABLE blobs ADD COLUMN legacy_import_id TEXT REFERENCES legacy_imports(import_id);")?;
        }
        if version < 3 {
            transaction.execute_batch(include_str!("results/schema.sql"))?;
        }
        if version < 4 {
            transaction.execute_batch(include_str!("copy_schema.sql"))?;
        }
        if version < 5 {
            transaction.execute_batch(include_str!("representation_schema.sql"))?;
        }
        transaction.commit()?;
        Ok(store)
    }
    pub fn root(&self) -> &Path {
        &self.root
    }
    fn connection(&self) -> Result<Connection> {
        let connection = self.open_connection(false)?;
        let version = Self::catalog_version(&connection)?;
        if version != 5 {
            bail!("unsupported shared store schema {version}");
        }
        Ok(connection)
    }
    fn catalog_version(connection: &Connection) -> Result<i64> {
        let version: i64 = connection.pragma_query_value(None, "user_version", |r| r.get(0))?;
        let application: i64 =
            connection.pragma_query_value(None, "application_id", |r| r.get(0))?;
        if !(0..=5).contains(&version) {
            bail!("unsupported shared store schema {version}");
        }
        if application != 0 && application != APPLICATION_ID
            || version == 5 && application != APPLICATION_ID
        {
            bail!("shared catalog application identity is unsupported");
        }
        if version == 0 {
            let populated: bool = connection.query_row(
                "SELECT EXISTS(SELECT 1 FROM sqlite_master WHERE name NOT LIKE 'sqlite_%')",
                [],
                |r| r.get(0),
            )?;
            if populated {
                bail!("unidentified nonempty SQLite catalog must be preserved");
            }
        } else {
            connection
                .prepare("SELECT sha256,bytes,state,legacy_hold,created_at FROM blobs LIMIT 0")?;
            connection.prepare("SELECT sha256,project_db,project_id,artifact_path,state,created_at FROM owners LIMIT 0")?;
            connection.prepare("SELECT pin_id FROM pins LIMIT 0")?;
        }
        Ok(version)
    }
    fn open_connection(&self, create: bool) -> Result<Connection> {
        let path = self.root.join("catalog.sqlite3");
        match path.symlink_metadata() {
            Ok(meta) if !meta.is_file() || meta.file_type().is_symlink() => {
                bail!("shared catalog must remain a regular file")
            }
            Err(error) if !create || error.kind() != std::io::ErrorKind::NotFound => {
                return Err(error.into());
            }
            _ => {}
        }
        let mut flags =
            rusqlite::OpenFlags::SQLITE_OPEN_READ_WRITE | rusqlite::OpenFlags::SQLITE_OPEN_NOFOLLOW;
        if create {
            flags |= rusqlite::OpenFlags::SQLITE_OPEN_CREATE;
        }
        let connection = Connection::open_with_flags(path, flags)?;
        connection.busy_timeout(Duration::from_secs(15))?;
        connection.pragma_update(None, "foreign_keys", true)?;
        connection.pragma_update(None, "synchronous", "FULL")?;
        Ok(connection)
    }
    pub fn status(&self) -> Result<Vec<BlobStatus>> {
        let connection = self.connection()?;
        let mut query = connection.prepare(
            "SELECT b.sha256,b.bytes,b.state,b.legacy_hold,b.trashed_at_ms,
            (SELECT count(*) FROM owners o WHERE o.sha256=b.sha256),
            (SELECT count(*) FROM owners o WHERE o.sha256=b.sha256 AND o.state='PREPARED'),
            (SELECT count(*) FROM pins p WHERE p.sha256=b.sha256),b.purge_after_ms,b.legacy_import_id
            FROM blobs b ORDER BY b.sha256",
        )?;
        Ok(query
            .query_map([], |row| {
                Ok(BlobStatus {
                    sha256: row.get(0)?,
                    bytes: read_u64(row, 1)?,
                    state: row.get(2)?,
                    legacy_hold: row.get(3)?,
                    trashed_at_ms: row.get(4)?,
                    owners: read_u64(row, 5)?,
                    prepared_owners: read_u64(row, 6)?,
                    reader_pins: read_u64(row, 7)?,
                    purge_after_ms: row.get(8)?,
                    legacy_import_id: row.get(9)?,
                })
            })?
            .collect::<std::result::Result<Vec<_>, _>>()?)
    }
    pub fn prepare(
        &self,
        db: &Database,
        source: &Path,
        sha256: &str,
        bytes: u64,
    ) -> Result<BlobPublication> {
        self.prepare_checked(db, source, sha256, bytes, &|| Ok(()))
    }
    /// Add caller cancellation to the owned-job checks while waiting for blob
    /// exclusion, copying and completing the durable handoff.
    pub fn prepare_checked(
        &self,
        db: &Database,
        source: &Path,
        sha256: &str,
        bytes: u64,
        external_check: &dyn Fn() -> Result<()>,
    ) -> Result<BlobPublication> {
        let check = || {
            db.check_job()?;
            external_check()
        };
        check()?;
        let project_pin =
            crate::generations::GenerationStorePin::acquire(db.path(), "shared blob publication")?;
        check()?;
        files::validate_hash(sha256)?;
        let started = std::time::Instant::now();
        let lock = loop {
            check()?;
            if let Some(lock) = self.lock(sha256, false)? {
                break lock;
            }
            if started.elapsed() >= Duration::from_secs(15) {
                bail!("shared blob is busy; retry publication");
            }
            std::thread::sleep(Duration::from_millis(25));
        };
        self.prepare_locked(
            db,
            source,
            sha256,
            bytes,
            PublicationExclusion {
                blob: std::sync::Arc::new(lock),
                project: ProjectExclusion::Reader { _pin: project_pin },
            },
            &check,
        )
    }

    pub(crate) fn prepare_retained(
        &self,
        db: &Database,
        guard: &std::sync::Arc<crate::generations::pins::MaintenanceGuard>,
        source: &Path,
        sha256: &str,
        bytes: u64,
        check: &dyn Fn() -> Result<()>,
    ) -> Result<BlobPublication> {
        self.validate_retained_preparation(db, guard, source, sha256, bytes)?;
        files::validate_hash(sha256)?;
        let started = std::time::Instant::now();
        let lock = loop {
            check()?;
            if let Some(lock) = self.lock(sha256, false)? {
                break lock;
            }
            if started.elapsed() >= Duration::from_secs(15) {
                bail!("shared blob is busy; retry retained-view migration");
            }
            std::thread::sleep(Duration::from_millis(25));
        };
        // An incoming authenticated owner can cancel collection without reading
        // other projects or proving that they have relinquished ownership.
        self.revive_retained_blob(db, source, sha256, bytes, check)?;
        let publication = self.prepare_locked(
            db,
            source,
            sha256,
            bytes,
            PublicationExclusion {
                blob: std::sync::Arc::new(lock),
                project: ProjectExclusion::Maintenance(guard.clone()),
            },
            check,
        )?;
        publication.protect_blob(check)?;
        Ok(publication)
    }
    fn prepare_locked(
        &self,
        db: &Database,
        source: &Path,
        sha256: &str,
        bytes: u64,
        exclusion: PublicationExclusion,
        check: &dyn Fn() -> Result<()>,
    ) -> Result<BlobPublication> {
        check()?;
        self.recover_blob(sha256)?;
        let path = self.blob_path(sha256)?;
        let (generation_id, authority) = match &exclusion.project {
            ProjectExclusion::Representation(authority) => {
                authority.validate(db, self)?;
                if Path::new(&authority.source().path) != source
                    || authority.source().checksum != sha256
                    || authority.source().bytes != bytes
                {
                    bail!(
                        "derived global publication differs from its authenticated local representation"
                    );
                }
                (
                    Some(authority.generation().into()),
                    ownership::Authority::Representation(authority.digest().into()),
                )
            }
            _ => (
                ownership::source_generation(db, source)?,
                ownership::Authority::Artifact,
            ),
        };
        let owner = ownership::Owner::incoming(db, source, sha256, generation_id, authority)?;
        let mut connection = self.connection()?;
        let transaction = connection.transaction_with_behavior(TransactionBehavior::Immediate)?;
        let existing: Option<(u64, String)> = transaction
            .query_row(
                "SELECT bytes,state FROM blobs WHERE sha256=?1",
                [sha256],
                |row| Ok((read_u64(row, 0)?, row.get(1)?)),
            )
            .optional()?;
        if let Some((length, state)) = &existing {
            if *length != bytes {
                bail!("shared catalog size differs from requested blob");
            }
            if state == "TRASHED" {
                drop(transaction);
                drop(connection);
                self.restore_locked(sha256)?;
            } else if state != "LIVE" && state != "DELETED" {
                bail!("shared blob has an unresolved operation");
            } else {
                transaction.commit()?;
            }
        } else {
            transaction.execute("INSERT INTO blobs(sha256,bytes,state,legacy_hold,created_at) VALUES (?1,?2,'LIVE',?3,?4)",
                params![sha256,i64::try_from(bytes)?,path.exists(),now_rfc3339()])?;
            transaction.commit()?;
        }
        // This durable reservation precedes the first shared payload byte.
        let mut connection = self.connection()?;
        let transaction = connection.transaction_with_behavior(TransactionBehavior::Immediate)?;
        ownership::reserve_owner(&transaction, &owner)?;
        transaction.execute(
            "UPDATE blobs SET state='LIVE',trashed_at_ms=NULL,purge_after_ms=NULL WHERE sha256=?1 AND state='DELETED'",
            [sha256],
        )?;
        transaction.commit()?;
        self.publish_owned_copy(source, sha256, bytes, check)?;
        self.verify_file_checked(&path, sha256, bytes, check)?;
        check()?;
        Ok(BlobPublication {
            db: db.clone(),
            _project_pin: exclusion.project,
            store: self.clone(),
            owner,
            record: self.record(sha256, bytes, &path),
            _lock: exclusion.blob,
        })
    }
    pub fn pin(&self, sha256: &str, owner: &str) -> Result<BlobReader> {
        files::validate_hash(sha256)?;
        let lock = self
            .lock(sha256, true)?
            .context("shared blob is being published or collected; retry")?;
        let connection = self.connection()?;
        let (bytes, state): (u64, String) = connection.query_row(
            "SELECT bytes,state FROM blobs WHERE sha256=?1",
            [sha256],
            |row| Ok((read_u64(row, 0)?, row.get(1)?)),
        )?;
        if state != "LIVE" {
            bail!("shared blob is not live; restore it before reading");
        }
        let path = self.blob_path(sha256)?;
        self.verify_file(&path, sha256, bytes)?;
        let pin = uuid::Uuid::new_v4().to_string();
        connection.execute(
            "INSERT INTO pins(pin_id,sha256,owner,created_at) VALUES (?1,?2,?3,?4)",
            params![pin, sha256, owner, now_rfc3339()],
        )?;
        Ok(BlobReader {
            store: self.clone(),
            pin,
            record: self.record(sha256, bytes, &path),
            _lock: lock,
        })
    }
    fn record(&self, sha256: &str, bytes: u64, path: &Path) -> SharedBlobRecord {
        SharedBlobRecord {
            blob_id: format!("sha256:{sha256}"),
            storage_path: path.display().to_string(),
            checksum_type: "sha256".into(),
            checksum: sha256.into(),
            bytes,
            created_at: now_rfc3339(),
        }
    }
}
