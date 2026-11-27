use super::{ReservationSnapshot, ResourcePool};
use anyhow::{Result, bail};
use std::{
    fs::File,
    sync::atomic::{AtomicBool, Ordering},
};

pub struct ResourceReservation {
    pub(super) pool: ResourcePool,
    pub(super) snapshot: Box<ReservationSnapshot>,
    pub(super) owner_file: Option<File>,
    pub(super) exported: AtomicBool,
}
impl ResourceReservation {
    /// Canonical pool identity for validating caller-supplied phase allowances.
    pub fn pool_root(&self) -> &std::path::Path {
        self.pool.root()
    }

    pub fn snapshot(&self) -> &ReservationSnapshot {
        &self.snapshot
    }
    /// Clone the kernel ownership proof for an explicitly supervised child.
    /// The reservation must outlive the supervising call. If inherited owners
    /// remain at release, lock-based recovery retains the row until they exit.
    pub fn child_keepalive(&self) -> Result<File> {
        let file = self
            .owner_file
            .as_ref()
            .ok_or_else(|| anyhow::anyhow!("resource reservation has been released"))?
            .try_clone()?;
        self.exported.store(true, Ordering::Release);
        Ok(file)
    }
    pub fn release(mut self) -> Result<()> {
        self.release_inner()
    }

    fn release_inner(&mut self) -> Result<()> {
        if self.owner_file.is_none() {
            return Ok(());
        }
        tracing::trace!(
            target: "rnaa::calibration",
            stage = %self.snapshot.owner.stage,
            memory_bytes = self.snapshot.requested.memory_bytes,
            rss_bytes = crate::subprocess::current_process_rss().unwrap_or_default(),
            "reservation release RSS"
        );
        let catalog = self.pool.catalog()?;
        // A supervised external process may still own this open-file description
        // after its parent dies or returns from emergency group shutdown. Drop
        // our exported reference under catalog exclusion, then prove sole ownership using
        // a fresh description before deleting capacity. Never explicitly unlock
        // the inherited description: that would also unlock the child's proof.
        let path = self.pool.owner_path(&self.snapshot.reservation_id)?;
        let _sole_owner = if self.exported.load(Ordering::Acquire) {
            drop(self.owner_file.take());
            match super::files::try_owner(&path, Some(self.snapshot.owner_file_identity))? {
                Some(file) => Some(file),
                None => return Ok(()),
            }
        } else {
            // Ordinary in-process owners retain their explicit release authority
            // even if the pathname was removed/replaced. An exported description
            // requires a fresh probe to prove native work no longer retains it.
            None
        };
        let deleted = catalog.connection.execute_cached(
            "DELETE FROM reservations WHERE reservation_id=?1 AND descriptor_json=?2",
            rusqlite::params![
                self.snapshot.reservation_id,
                serde_json::to_string(&self.snapshot)?
            ],
        )?;
        if deleted != 1 {
            bail!("resource reservation changed outside its owner; release is held");
        }
        drop(self.owner_file.take());
        super::files::remove_owner(&path, self.snapshot.owner_file_identity)?;
        File::open(path.parent().unwrap())?.sync_all()?;
        Ok(())
    }
}
impl Drop for ResourceReservation {
    fn drop(&mut self) {
        if let Err(error) = self.release_inner() {
            tracing::warn!(reservation=%self.snapshot.reservation_id,%error,"resource reservation release will require lock-based recovery");
        }
    }
}
