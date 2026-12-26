//! Project maintenance exclusion. Locks precede SQLite transactions everywhere.
use crate::filesystem::{LockMode, lock_options, try_file_lock, wait_for_file_lock};
use crate::{Database, Fence};
use anyhow::{Context, Result, bail};
use std::{
    fs::{self, File},
    path::Path,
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
