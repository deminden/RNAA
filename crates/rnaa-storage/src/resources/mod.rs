//! Cross-process admission accounting, held by kernel locks rather than timeouts.
mod admission;
mod destinations;
pub use destinations::validate_disk_destinations;
mod bundle;
mod files;
mod own;
mod platform;
pub(crate) use platform::boot_session;
mod policy;
mod reservation;
mod store;
mod types;
mod waiting;
pub use policy::{ExecutionResources, ResourceAdmissionError, ResourceConfig};
pub use reservation::ResourceReservation;
pub use store::ResourcePool;
pub use types::{
    Admission, AdmissionWait, BundleAdmission, DiskRequest, OwnerFileIdentity, PoolLimits,
    PoolSnapshot, ReservationClaim, ReservationOwner, ReservationSnapshot, ResourceRequest,
};
pub use waiting::CapacityWait;

/// Available bytes on the filesystem containing the nearest existing ancestor.
/// The size of the filesystem that holds `path`, or will.
pub fn total_disk_bytes(path: &std::path::Path) -> anyhow::Result<u64> {
    platform::total_disk_bytes(&files::existing_path(path)?)
}

pub fn available_disk_bytes(path: &std::path::Path) -> anyhow::Result<u64> {
    platform::available_disk_bytes(&files::existing_path(path)?)
}

#[cfg(test)]
mod tests;
