//! Project maintenance exclusion. Locks precede SQLite transactions everywhere.
use crate::filesystem::{LockMode, lock_options, try_file_lock, wait_for_file_lock};
use crate::{Database, Fence};
use anyhow::{Context, Result, bail};
use std::{
    fs::{self, File},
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
    Ok(lock_options(true).open(path)?)
}
pub(crate) fn read_lock(db_path: &Path) -> Result<File> {
    read_lock_checked(db_path, &Fence::never())
}
fn read_lock_checked(db_path: &Path, fence: &Fence<'_>) -> Result<File> {
    let lock = wait_for_file_lock(
        lock_file(db_path)?,
        LockMode::Shared,
        (Duration::from_secs(15), Duration::from_millis(25)),
        fence,
        || {
            #[cfg(test)]
            rnaa_runtime::test_wait::reached("project maintenance lock");
            Ok(())
        },
    )?
    .context("generation maintenance is busy; retry")?;
    fence.poll()?;
    Ok(lock)
}

impl Database {
    pub(crate) fn pin_generation_store(&self, fence: &Fence<'_>) -> Result<Option<File>> {
        (!self.generation_maintenance)
            .then(|| read_lock_checked(self.path(), fence))
            .transpose()
    }
}

pub(super) fn maintenance_lock(db: &Database) -> Result<Option<File>> {
    if db.job.is_some() {
        bail!("generation maintenance cannot run inside an owned worker");
    }
    maintenance_lock_path(db.path())
}

pub(super) fn maintenance_database(db: &Database) -> Result<Option<(File, Database)>> {
    Ok(maintenance_lock(db)?.map(|lock| {
        let mut catalog = db.clone();
        catalog.generation_maintenance = true;
        (lock, catalog)
    }))
}

/// Take project maintenance exclusion before opening a catalog for changes.
pub(crate) fn maintenance_lock_path(path: &Path) -> Result<Option<File>> {
    let lock = lock_file(path)?;
    Ok(try_file_lock(&lock, LockMode::Exclusive)?.then_some(lock))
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
        let project: bool = db.read_row(
            "SELECT (SELECT COUNT(*) FROM projects)=1 AND EXISTS(SELECT 1 FROM projects WHERE project_id=?1)",
            [db.project_id()],|row|row.get(0))?;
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
    _lock: File,
}
impl GenerationStorePin {
    /// Try shared exclusion without waiting under a caller's compute allowance.
    /// Busy callers must drop decoded state and full work before retrying.
    pub(crate) fn try_acquire(db_path: &Path) -> Result<Option<Arc<Self>>> {
        let lock = lock_file(db_path)?;
        Ok(try_file_lock(&lock, LockMode::Shared)?.then(|| Arc::new(Self { _lock: lock })))
    }
    /// Hold project files in place without writing to the catalog.
    pub fn acquire(db_path: &Path, fence: &Fence<'_>) -> Result<Arc<Self>> {
        Ok(Arc::new(Self {
            _lock: read_lock_checked(db_path, fence)?,
        }))
    }
    /// Retain maintenance exclusion in a supervised child across parent death.
    pub fn child_keepalive(&self) -> Result<File> {
        Ok(self._lock.try_clone()?)
    }
}
