//! Project maintenance exclusion. Locks precede SQLite transactions everywhere.
use crate::{Database, util::now_rfc3339};
use anyhow::{Context, Result, bail};
use rusqlite::{Connection, OpenFlags, params};
use std::{
    fs::{self, File, OpenOptions, TryLockError},
    path::{Path, PathBuf},
    sync::Arc,
    time::Duration,
};

fn lock_file(db_path: &Path) -> Result<File> {
    let root = fs::canonicalize(
        db_path
            .parent()
            .context("generation database has no root")?,
    )?;
    let directory = root.join(".rnaa-locks");
    fs::create_dir_all(&directory)?;
    if directory.symlink_metadata()?.file_type().is_symlink() {
        bail!("generation lock directory must not be a symlink");
    }
    let path = directory.join("generation-store.lock");
    if path.symlink_metadata().is_ok_and(|meta| !meta.is_file()) {
        bail!("generation lock must be a regular file");
    }
    Ok(OpenOptions::new()
        .read(true)
        .write(true)
        .create(true)
        .truncate(false)
        .open(path)?)
}
pub(crate) fn read_lock(db_path: &Path) -> Result<File> {
    read_lock_checked(db_path, &|| Ok(()))
}
fn read_lock_checked(db_path: &Path, check: &impl Fn() -> Result<()>) -> Result<File> {
    let lock = lock_file(db_path)?;
    let started = std::time::Instant::now();
    loop {
        check()?;
        match lock.try_lock_shared() {
            Ok(()) => {
                check()?;
                return Ok(lock);
            }
            Err(TryLockError::WouldBlock) if started.elapsed() < Duration::from_secs(15) => {
                std::thread::sleep(Duration::from_millis(25))
            }
            Err(TryLockError::WouldBlock) => bail!("generation maintenance is busy; retry"),
            Err(TryLockError::Error(error)) => return Err(error.into()),
        }
    }
}
pub(super) fn maintenance_lock(db: &Database) -> Result<Option<File>> {
    if db.job.is_some() {
        bail!("generation maintenance cannot run inside an owned worker");
    }
    maintenance_lock_path(db.path())
}
/// Legacy catalog inspection uses the same exclusion without migrating or writing
/// the inspected SQLite database. Callers must first verify the catalog exists.
pub(crate) fn maintenance_lock_path(path: &Path) -> Result<Option<File>> {
    let lock = lock_file(path)?;
    match lock.try_lock() {
        Ok(()) => Ok(Some(lock)),
        Err(TryLockError::WouldBlock) => Ok(None),
        Err(TryLockError::Error(error)) => Err(error.into()),
    }
}

/// Private authority for a resource-admitted maintenance operation. Keeping this
/// capability alive retains both exclusive project access and its work claim.
pub(crate) struct MaintenanceGuard {
    path: PathBuf,
    project_id: String,
    work: Arc<crate::resources::ResourceReservation>,
    _lock: File,
}
impl MaintenanceGuard {
    pub(crate) fn acquire(
        db: &Database,
        work: Arc<crate::resources::ResourceReservation>,
    ) -> Result<Option<Arc<Self>>> {
        if db.read_only || db.job.is_some() {
            bail!("retained-view maintenance requires an idle writable project");
        }
        Self::acquire_project(db, work)
    }
    /// Inspect compatibility through the read-only handle while holding real
    /// exclusion, before a migration can open any writer or change journals.
    pub(crate) fn acquire_inspected(
        db: &Database,
        work: Arc<crate::resources::ResourceReservation>,
    ) -> Result<Option<Arc<Self>>> {
        if !db.read_only || db.job.is_some() || db.has_atomic_session() {
            bail!("format migration requires an idle read-only inspection handle");
        }
        Self::acquire_project(db, work)
    }
    fn acquire_project(
        db: &Database,
        work: Arc<crate::resources::ResourceReservation>,
    ) -> Result<Option<Arc<Self>>> {
        let path = fs::canonicalize(db.path())?;
        let root = path.parent().context("maintenance project root missing")?;
        let snapshot = work.snapshot();
        if snapshot.owner.project_root != root || snapshot.requested.cpu_threads < 1 {
            bail!("maintenance work allowance belongs to another project");
        }
        let Some(lock) = maintenance_lock_path(&path)? else {
            return Ok(None);
        };
        // Compare borrowed catalog values in SQLite rather than cloning any
        // substituted, potentially oversized project identity into this claim.
        let project: bool = db.read(|conn| Ok(conn.query_row(
            "SELECT (SELECT COUNT(*) FROM projects)=1 AND EXISTS(SELECT 1 FROM projects WHERE project_id=?1)",
            [db.project_id()],|row|row.get(0))?))?;
        if !project {
            bail!("maintenance project identity changed");
        }
        Ok(Some(Arc::new(Self {
            path,
            project_id: db.project_id().into(),
            work,
            _lock: lock,
        })))
    }
    pub(crate) fn validate(&self, db: &Database) -> Result<()> {
        if !db.generation_maintenance
            || db.inspection_limits.is_none()
            || db.job.is_some()
            || db.read_only
            || self.project_id != db.project_id()
            || self.path != fs::canonicalize(db.path())?
        {
            bail!("invalid retained-view maintenance authority");
        }
        Ok(())
    }
    pub(crate) fn work(&self) -> &crate::resources::ResourceReservation {
        &self.work
    }
}
#[derive(Debug)]
pub struct GenerationStorePin {
    path: PathBuf,
    pin: Option<String>,
    _lock: File,
}
impl GenerationStorePin {
    /// Try shared exclusion without waiting under a caller's compute allowance.
    /// Busy callers must drop decoded state and full work before retrying.
    pub(crate) fn try_acquire_read_only(db_path: &Path) -> Result<Option<Arc<Self>>> {
        let lock = lock_file(db_path)?;
        match lock.try_lock_shared() {
            Ok(()) => Ok(Some(Arc::new(Self {
                path: db_path.into(),
                pin: None,
                _lock: lock,
            }))),
            Err(TryLockError::WouldBlock) => Ok(None),
            Err(TryLockError::Error(error)) => Err(error.into()),
        }
    }
    /// OS exclusion without writing the inspected project catalog.
    pub(crate) fn acquire_read_only(
        db_path: &Path,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Arc<Self>> {
        Ok(Arc::new(Self {
            path: db_path.into(),
            pin: None,
            _lock: read_lock_checked(db_path, check)?,
        }))
    }
    /// Retain maintenance exclusion in a supervised child across parent death.
    pub fn child_keepalive(&self) -> Result<File> {
        Ok(self._lock.try_clone()?)
    }
    pub fn acquire(db_path: &Path, owner: &str) -> Result<Arc<Self>> {
        let lock = read_lock(db_path)?;
        let pin = uuid::Uuid::new_v4().to_string();
        let connection = Connection::open_with_flags(db_path, OpenFlags::SQLITE_OPEN_READ_WRITE)?;
        connection.busy_timeout(Duration::ZERO)?;
        // A containing publication transaction may hold the SQLite writer. The
        // OS pin still protects its reader; durable row insertion is best-effort
        // in that case, while normal snapshots record an inspectable pin.
        match connection.execute(
            "INSERT INTO generation_store_pins(pin_id,owner,created_at) VALUES (?1,?2,?3)",
            params![pin, owner, now_rfc3339()],
        ) {
            Ok(_) => {}
            Err(rusqlite::Error::SqliteFailure(error, _))
                if matches!(
                    error.code,
                    rusqlite::ErrorCode::DatabaseBusy | rusqlite::ErrorCode::DatabaseLocked
                ) => {}
            Err(error) => return Err(error.into()),
        }
        Ok(Arc::new(Self {
            path: db_path.to_path_buf(),
            pin: Some(pin),
            _lock: lock,
        }))
    }
}
impl Drop for GenerationStorePin {
    fn drop(&mut self) {
        let Some(pin) = &self.pin else { return };
        if let Ok(connection) =
            Connection::open_with_flags(&self.path, OpenFlags::SQLITE_OPEN_READ_WRITE)
        {
            let _ = connection.busy_timeout(Duration::ZERO);
            let _ = connection.execute("DELETE FROM generation_store_pins WHERE pin_id=?1", [pin]);
        }
    }
}
