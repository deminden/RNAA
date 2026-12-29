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
    entry: Box<ReservationSnapshot>,
    file: File,
}
impl ResourcePool {
    pub fn try_reserve_bundle(
        &self,
        limits: PoolLimits,
        claims: Vec<ReservationClaim>,
    ) -> Result<BundleAdmission> {
        self.reserve_bundle_with_probe(limits, claims, &platform::available_disk_bytes)
    }
    pub(super) fn reserve_bundle_with_probe(
        &self,
        limits: PoolLimits,
        mut claims: Vec<ReservationClaim>,
        probe: &impl Fn(&Path) -> Result<u64>,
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
        let pending = self.with_live_rows(&catalog, |transaction, live| {
            let usage = PoolSnapshot::from_rows(live)?;
            let mut entries = claims.clone();
            if self.scheduled {
                super::own::narrow(&usage, limits, &mut entries);
                total.cpu_threads = entries.iter().map(|entry| entry.request.cpu_threads).sum();
            }
            if let Some(wait) = denied(&usage, limits, &total, probe)? {
                return Ok(Admission::Wait(wait));
            }
            let mut pending = Vec::with_capacity(claims.len());
            for (claim, entry) in claims.into_iter().zip(entries) {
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
                let snapshot = Box::new(ReservationSnapshot {
                    reservation_id: id,
                    owner: claim.owner,
                    limits,
                    requested: claim.request,
                    created_at: crate::util::now_rfc3339(),
                    owner_file_identity: super::files::identity(&file.metadata()?)?,
                    boot_session: super::platform::boot_session().to_owned(),
                });
                let entry = Box::new(ReservationSnapshot {
                    requested: entry.request,
                    ..(*snapshot).clone()
                });
                transaction.execute_cached(
                    "INSERT INTO reservations(reservation_id,descriptor_json) VALUES(?1,?2)",
                    rusqlite::params![snapshot.reservation_id, serde_json::to_string(&entry)?],
                )?;
                pending.push(Pending {
                    snapshot,
                    entry,
                    file,
                });
            }
            Ok(Admission::Granted(pending))
        })?;
        drop(catalog);
        if let Admission::Wait(wait) = &pending {
            self.relieve_memory_pressure(wait)?;
        }
        // Only committed rows become independently releasing guards. A failed
        // transaction leaves unlocked empty files for explicit orphan recovery.
        Ok(pending.map(|pending| {
            pending
                .into_iter()
                .map(|p| {
                    if self.scheduled {
                        super::own::add(&p.snapshot.reservation_id);
                    }
                    ResourceReservation {
                        pool: self.clone(),
                        snapshot: p.snapshot,
                        entry: p.entry,
                        owner_file: Some(p.file),
                    }
                })
                .collect()
        }))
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
