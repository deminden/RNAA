use super::{ReservationSnapshot, ResourcePool};
use anyhow::{Result, bail};
use std::fs::File;

pub struct ResourceReservation {
    pub(super) pool: ResourcePool,
    /// What the holder may use.
    pub(super) snapshot: Box<ReservationSnapshot>,
    /// The entry in the catalog, which can have fewer CPUs; see `own`.
    pub(super) entry: Box<ReservationSnapshot>,
    pub(super) owner_file: Option<File>,
}
impl ResourceReservation {
    /// Canonical pool identity for validating caller-supplied phase allowances.
    pub fn pool_root(&self) -> &std::path::Path {
        self.pool.root()
    }

    pub fn snapshot(&self) -> &ReservationSnapshot {
        &self.snapshot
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
            rss_bytes = crate::process_memory::current_process_rss().unwrap_or_default(),
            "reservation release RSS"
        );
        let catalog = self.pool.catalog()?;
        let path = self.pool.owner_path(&self.snapshot.reservation_id)?;
        let deleted = catalog.connection.execute_cached(
            "DELETE FROM reservations WHERE reservation_id=?1 AND descriptor_json=?2",
            rusqlite::params![
                self.snapshot.reservation_id,
                serde_json::to_string(&self.entry)?
            ],
        )?;
        if deleted != 1 {
            bail!("resource reservation changed outside its owner; release is held");
        }
        drop(self.owner_file.take());
        super::own::remove(&self.snapshot.reservation_id);
        super::files::remove_owner(&path, self.snapshot.owner_file_identity)?;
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
