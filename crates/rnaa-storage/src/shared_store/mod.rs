//! Store-wide ownership with a pinned handoff from project publication.
//! Blob locks are always taken before short catalog transactions. Project SQLite
//! reads never run inside a store transaction; unresolved projects retain owners.
mod batch;
mod copy;
mod files;
mod gc;
mod ownership;
mod results;
mod retained;
mod views;
pub(crate) use files::{COPY_PART, blob_relative, copy_relative, trash_relative, validate_hash};
pub use results::{SharedResult, SharedResultClaim, SharedResultKey, SuspendedSharedResult};
pub use views::{
    PreparedViews, VIEW_MEMORY_BYTES, VIEW_STAGING_BYTES, ViewBudget, ViewMethod, ViewPolicy,
};
#[cfg(test)]
mod catalog_tests;
#[cfg(test)]
mod tests;
#[cfg(test)]
use crate::util::{compute_sha256, file_size};
use crate::{Database, Fence, ManifestArtifact, SharedBlobRecord, util::now_rfc3339};
use anyhow::{Context, Result, bail};
const APPLICATION_ID: i64 = 0x524e4141;
const SCHEMA_VERSION: i64 = 6;
use crate::db::Connection;
pub use crate::generations::CollectionOptions as GcOptions;
pub use gc::{GcEntry, GcReport};
use rusqlite::{OptionalExtension, TransactionBehavior, params};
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
    building_download: bool,
    reflink: Option<Reflink>,
    _lock: std::sync::Arc<File>,
}

struct Reflink {
    source: rnaa_runtime::file_identity::FileIdentity,
    blob: rnaa_runtime::file_identity::FileIdentity,
}

#[derive(Clone)]
enum ProjectExclusion {
    Reader {
        _pin: std::sync::Arc<crate::generations::GenerationStorePin>,
    },
    Maintenance(std::sync::Arc<crate::generations::pins::MaintenanceGuard>),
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
    pub fn prepare_alias(&self, source: &Path, fence: &Fence<'_>) -> Result<Self> {
        let owned = self.db.ownership_fence(Some(fence));
        let fence = &owned;
        if let ProjectExclusion::Maintenance(guard) = &self._project_pin {
            self.store.validate_retained_preparation(
                &self.db,
                guard,
                source,
                &self.record.checksum,
                self.record.bytes,
            )?;
        } else {
            self.store.verify_file_checked(
                source,
                &self.record.checksum,
                self.record.bytes,
                fence,
            )?;
        }
        self.store.prepare_locked(
            &self.db,
            source,
            &self.record.checksum,
            self.record.bytes,
            PublicationExclusion {
                blob: self._lock.clone(),
                project: self._project_pin.clone(),
            },
            fence,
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
             WHERE sha256=?2 AND project_db=?3 AND project_id=?4 AND artifact_path=?5",
            params![
                generation,
                self.owner.sha256,
                self.owner.project_db,
                self.owner.project_id,
                self.owner.artifact_path,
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
        for name in ["blobs/sha256", "trash", ".locks"] {
            store.checked_path(Path::new(name), true)?;
        }
        // WAL mode changes precede the schema transaction and need their own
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
            Self::validate_catalog(&observed, true)?;
        }
        let connection = store.open_connection(true)?;
        let empty = Self::validate_catalog(&connection, true)?;
        connection
            .execute_batch("PRAGMA journal_mode = 'WAL'")
            .context("failed to select shared catalog WAL mode")?;
        if empty {
            let transaction = connection.begin(TransactionBehavior::Immediate)?;
            if Self::validate_catalog(&transaction, true)? {
                transaction.execute_batch(include_str!("schema.sql"))?;
            }
            transaction.commit()?;
        }
        Ok(store)
    }
    pub fn root(&self) -> &Path {
        &self.root
    }
    fn connection(&self) -> Result<Connection> {
        let connection = self.open_connection(false)?;
        Self::validate_catalog(&connection, false)?;
        Ok(connection)
    }
    /// Return true for a blank SQLite catalog eligible for initialization.
    pub(crate) fn validate_catalog(connection: &Connection, allow_empty: bool) -> Result<bool> {
        use crate::error::Condition;
        let version: i64 = connection.query_row("PRAGMA user_version", [], |r| r.get(0))?;
        if version != SCHEMA_VERSION && !(allow_empty && version == 0) {
            return Err(Condition::InvalidInput.with_message(format!(
                "unsupported shared store schema {version}; use the producing version to inspect the store"
            )));
        }
        let application: i64 = connection.query_row("PRAGMA application_id", [], |r| r.get(0))?;
        let empty = version == 0;
        if application != if empty { 0 } else { APPLICATION_ID } {
            return Err(Condition::InvalidInput
                .with_message("shared catalog application identity is unsupported"));
        }
        if empty {
            let populated: bool = connection.query_row(
                "SELECT EXISTS(SELECT 1 FROM sqlite_master WHERE name NOT LIKE 'sqlite_%')",
                [],
                |r| r.get(0),
            )?;
            if populated {
                return Err(Condition::InvalidInput
                    .with_message("unidentified nonempty SQLite catalog must be preserved"));
            }
        } else {
            connection.prepare(
                "SELECT b.sha256,b.bytes,b.state,b.legacy_hold,b.created_at,
                        o.sha256,o.project_db,o.project_id,o.artifact_path,o.state,o.created_at,p.pin_id
                 FROM blobs b, owners o, pins p LIMIT 0",
            )?;
        }
        Ok(empty)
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
        connection.execute_batch("PRAGMA foreign_keys = 1")?;
        connection.execute_batch("PRAGMA synchronous = 'FULL'")?;
        Ok(connection)
    }
    pub fn status(&self) -> Result<Vec<BlobStatus>> {
        self.connection()?.query_collect(
            "SELECT b.sha256,b.bytes,b.state,b.legacy_hold,b.trashed_at_ms,
            (SELECT count(*) FROM owners o WHERE o.sha256=b.sha256),
            (SELECT count(*) FROM owners o WHERE o.sha256=b.sha256 AND o.state='PREPARED'),
            (SELECT count(*) FROM pins p WHERE p.sha256=b.sha256),b.purge_after_ms
            FROM blobs b ORDER BY b.sha256",
            [],
            |row| {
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
                })
            },
        )
    }
    /// Prepare one witnessed output through the same exclusion and copy path as a batch.
    pub fn prepare(
        &self,
        db: &Database,
        input: &ManifestArtifact,
        fence: &Fence<'_>,
    ) -> Result<BlobPublication> {
        self.prepare_batch_checked(db, std::slice::from_ref(input), fence)?
            .pop()
            .context("shared publication did not return its owner")
    }

    pub(crate) fn prepare_retained(
        &self,
        db: &Database,
        guard: &std::sync::Arc<crate::generations::pins::MaintenanceGuard>,
        source: &Path,
        sha256: &str,
        bytes: u64,
        fence: &Fence<'_>,
    ) -> Result<BlobPublication> {
        self.validate_retained_preparation(db, guard, source, sha256, bytes)?;
        files::validate_hash(sha256)?;
        let lock = self.wait_for_blob(sha256, fence, "retained-view migration")?;
        let publication = self.prepare_locked(
            db,
            source,
            sha256,
            bytes,
            PublicationExclusion {
                blob: std::sync::Arc::new(lock),
                project: ProjectExclusion::Maintenance(guard.clone()),
            },
            fence,
        )?;
        publication.protect_blob(fence, true)?;
        Ok(publication)
    }

    fn wait_for_blob(&self, sha256: &str, fence: &Fence<'_>, operation: &str) -> Result<File> {
        crate::filesystem::wait_for_lock(
            || self.lock(sha256, false),
            (Duration::from_secs(15), Duration::from_millis(25)),
            fence,
            || Ok(()),
        )?
        .ok_or_else(|| {
            crate::error::Condition::ResourceRefused
                .with_message(format_args!("shared blob is busy; retry {operation}"))
        })
    }
    fn prepare_locked(
        &self,
        db: &Database,
        source: &Path,
        sha256: &str,
        bytes: u64,
        exclusion: PublicationExclusion,
        fence: &Fence<'_>,
    ) -> Result<BlobPublication> {
        fence.poll()?;
        let path = self.blob_path(sha256)?;
        let generation = ownership::source_generation(db, source)?;
        let retained = matches!(&exclusion.project, ProjectExclusion::Maintenance(_));
        if retained && generation.is_none() {
            bail!("retained publication lost its managed generation");
        }
        let building_download = db.job.is_some()
            && !retained
            && generation.as_ref().is_some_and(|(_, download)| *download);
        let owner = ownership::Owner::incoming(db, source, sha256, generation.map(|(id, _)| id))?;
        if retained {
            // An authenticated retained owner can cancel collection without
            // reading other projects or relinquishing their owners.
            self.revive_for_owner(source, bytes, &owner, fence)?;
        } else {
            let existing = self.recover_blob_state(sha256, fence)?;
            let mut activate = false;
            if let Some((length, state)) = existing.as_ref() {
                if *length != bytes {
                    bail!("shared catalog size differs from requested blob");
                }
                match state.as_str() {
                    "TRASHED" => self.restore_retained(sha256, bytes, fence)?,
                    "DELETED" => activate = true,
                    "LIVE" => {}
                    _ => bail!("shared blob has an unresolved operation"),
                }
            }
            // This durable reservation precedes the first shared payload byte.
            fence.check_now()?;
            self.reserve_blob_owner(
                &owner,
                bytes,
                existing.is_none().then(|| path.exists()),
                activate,
            )?;
        }
        let reflink = self.publish_owned_copy(source, sha256, bytes, building_download, fence)?;
        fence.poll()?;
        Ok(BlobPublication {
            db: db.clone(),
            _project_pin: exclusion.project,
            store: self.clone(),
            owner,
            record: self.record(sha256, bytes, &path),
            building_download,
            reflink,
            _lock: exclusion.blob,
        })
    }

    fn existing_blob(&self, sha256: &str) -> Result<Option<(u64, String)>> {
        Ok(self
            .connection()?
            .query_row(
                "SELECT bytes,state FROM blobs WHERE sha256=?1",
                [sha256],
                |row| Ok((read_u64(row, 0)?, row.get(1)?)),
            )
            .optional()?)
    }

    /// The caller holds the exclusive blob lock and has checked the blob state.
    fn reserve_blob_owner(
        &self,
        owner: &ownership::Owner,
        bytes: u64,
        new_blob_hold: Option<bool>,
        activate: bool,
    ) -> Result<()> {
        let connection = self.connection()?;
        let tx = connection.begin(TransactionBehavior::Immediate)?;
        if let Some(hold) = new_blob_hold {
            tx.execute(
                "INSERT INTO blobs(sha256,bytes,state,legacy_hold,created_at)
                 VALUES (?1,?2,'LIVE',?3,?4)",
                params![owner.sha256, i64::try_from(bytes)?, hold, now_rfc3339()],
            )?;
        }
        ownership::reserve_owner(&tx, owner)?;
        if activate {
            tx.execute(
                "UPDATE blobs SET state='LIVE',trashed_at_ms=NULL,purge_after_ms=NULL WHERE sha256=?1",
                [&owner.sha256],
            )?;
        }
        Ok(tx.commit()?)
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
        self.verify_file_checked(&path, sha256, bytes, &Fence::never())?;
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
            checksum: sha256.into(),
            bytes,
        }
    }
}
