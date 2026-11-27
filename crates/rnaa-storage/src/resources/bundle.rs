//! Atomic admission for allocations whose ownership lifetimes will diverge.
use super::{
    Admission, BundleAdmission, PoolLimits, PoolSnapshot, ReservationClaim, ReservationSnapshot,
    ResourcePool, ResourceRequest, ResourceReservation,
    admission::{WaitPolicy, denied},
    platform,
};
use crate::Fence;
use anyhow::{Context, Result, bail};
use std::{
    fs::{File, OpenOptions},
    path::Path,
    time::Duration,
};

// Deliberately not a ResourceReservation: rollback must close its file without
// attempting another catalog transaction while this admission owns the lock.
struct Pending {
    snapshot: Box<ReservationSnapshot>,
    file: File,
}
impl ResourcePool {
    pub fn try_reserve_bundle(
        &self,
        limits: PoolLimits,
        claims: Vec<ReservationClaim>,
    ) -> Result<BundleAdmission> {
        self.reserve_bundle_with_probe(limits, claims, &platform::available_disk_bytes, None)
    }
    pub(super) fn reserve_bundle_with_probe(
        &self,
        limits: PoolLimits,
        mut claims: Vec<ReservationClaim>,
        probe: &impl Fn(&Path) -> Result<u64>,
        choose_memory: Option<&dyn Fn(u64) -> u64>,
    ) -> Result<BundleAdmission> {
        if claims.is_empty() {
            bail!("resource admission bundle must not be empty");
        }
        let mut total = ResourceRequest::default();
        for claim in &mut claims {
            claim.owner.validate()?;
            let request = &mut claim.request;
            request.validate(limits)?;
            request.normalize_disk_paths()?;
            total.cpu_threads = total
                .cpu_threads
                .checked_add(request.cpu_threads)
                .context("bundle CPU total overflows")?;
            total.memory_bytes = total
                .memory_bytes
                .checked_add(request.memory_bytes)
                .context("bundle memory total overflows")?;
            total.disks.extend(request.disks.iter().cloned());
        }
        // A bundle that cannot fit by itself must not wait for capacity that
        // no other owner can release. Admission checks the sum, never a prefix.
        total.validate(limits)?;
        let catalog = self.catalog()?;
        let pending = self.with_live_rows(&catalog, |transaction, live, _| {
            let usage = PoolSnapshot::from_rows(live)?;
            if let Some(choose) = choose_memory {
                let capacity = usage
                    .effective_limits
                    .map_or(limits, |live| limits.intersect(live))
                    .memory_bytes;
                let memory = choose(capacity.saturating_sub(usage.memory_bytes));
                anyhow::ensure!(
                    claims.len() == 1
                        && (total.memory_bytes..=limits.memory_bytes).contains(&memory),
                    "selected memory must fit the declared range of one reservation"
                );
                total.memory_bytes = memory;
                claims[0].request.memory_bytes = memory;
            }
            if let Some(wait) = denied(&usage, limits, &total, probe)? {
                return Ok(Admission::Wait(wait));
            }
            let mut pending = Vec::with_capacity(claims.len());
            for claim in claims {
                let id = uuid::Uuid::new_v4().to_string();
                let path = self.owner_path(&id)?;
                let mut options = OpenOptions::new();
                options.read(true).write(true).create_new(true);
                #[cfg(unix)]
                {
                    use std::os::unix::fs::OpenOptionsExt;
                    options.mode(0o600);
                }
                let file = options.open(&path)?;
                file.try_lock()
                    .context("cannot hold a bundled resource owner lock")?;
                file.sync_all()?;
                let snapshot = Box::new(ReservationSnapshot {
                    reservation_id: id,
                    owner: claim.owner,
                    limits,
                    requested: claim.request,
                    created_at: crate::util::now_rfc3339(),
                    owner_file_identity: super::files::identity(&file.metadata()?)?,
                });
                transaction.execute_cached(
                    "INSERT INTO reservations(reservation_id,descriptor_json) VALUES(?1,?2)",
                    rusqlite::params![snapshot.reservation_id, serde_json::to_string(&snapshot)?],
                )?;
                pending.push(Pending { snapshot, file });
            }
            File::open(self.root.join("owners"))?.sync_all()?;
            Ok(Admission::Granted(pending))
        })?;
        // Only committed rows become independently releasing guards. A failed
        // transaction leaves unlocked empty files for explicit orphan recovery.
        Ok(pending.map(|pending| {
            pending
                .into_iter()
                .map(|p| ResourceReservation {
                    pool: self.clone(),
                    snapshot: p.snapshot,
                    owner_file: Some(p.file),
                    exported: std::sync::atomic::AtomicBool::new(false),
                })
                .collect()
        }))
    }
    pub fn reserve_bundle(
        &self,
        limits: PoolLimits,
        claims: Vec<ReservationClaim>,
        timeout: Duration,
        fence: &Fence<'_>,
    ) -> Result<Vec<ResourceReservation>> {
        self.reserve_bundle_with_wait(limits, claims, timeout, fence, |_| Ok(()))
    }
    /// Run pressure relief only after a denied admission, outside catalog locks.
    /// Successful immediate admission must not evict reusable resident state.
    pub fn reserve_bundle_with_wait(
        &self,
        limits: PoolLimits,
        claims: Vec<ReservationClaim>,
        timeout: Duration,
        fence: &Fence<'_>,
        mut on_wait: impl FnMut(&super::AdmissionWait) -> Result<()>,
    ) -> Result<Vec<ResourceReservation>> {
        self.wait_for_capacity(
            limits,
            claims,
            timeout,
            fence,
            WaitPolicy::Bundle(&mut on_wait),
        )
    }
}

#[cfg(test)]
mod tests;
