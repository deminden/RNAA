use super::{
    Admission, AdmissionWait, BundleAdmission, CapacityWait, PoolLimits, PoolSnapshot,
    ReservationClaim, ReservationOwner, ResourcePool, ResourceRequest, ResourceReservation,
    platform,
};
use crate::filesystem::{LockMode, poll_delay, wait_for_file_lock};
use crate::{
    Fence,
    error::{Condition, needs},
};
use anyhow::{Context, Result, bail};
use std::{
    path::Path,
    time::{Duration, Instant},
};

pub(super) fn denied(
    usage: &PoolSnapshot,
    limits: PoolLimits,
    request: &ResourceRequest,
    probe: &impl Fn(&Path) -> Result<u64>,
) -> Result<Option<AdmissionWait>> {
    let limits = usage
        .effective_limits
        .map_or(limits, |active| limits.intersect(active));
    for (resource, requested, used, capacity) in [
        (
            "CPU",
            request.cpu_threads,
            usage.cpu_threads,
            limits.cpu_threads,
        ),
        (
            "memory",
            request.memory_bytes,
            usage.memory_bytes,
            limits.memory_bytes,
        ),
    ] {
        let (requested, available) = match capacity.checked_sub(used) {
            Some(free) => (requested, free),
            None => (used, capacity),
        };
        if requested > available {
            return Ok(Some(AdmissionWait {
                resource,
                requested,
                available,
                live_reservations: usage.reservations.len(),
                own_reservations: super::own::count(usage),
                mark: usage.mark(),
                path: None,
            }));
        }
    }
    // Paths can share physical backing even when their filesystem identifiers
    // differ (APFS volumes, subvolumes and overlays). Sum every pending promise
    // instead of treating such paths as independent copies of free space.
    let requested = request.disk_bytes()?;
    for disk in &request.disks {
        let free = probe(&disk.path)?;
        let available = free
            .saturating_sub(limits.disk_headroom_bytes)
            .saturating_sub(usage.pending_disk_bytes);
        if requested > available {
            return Ok(Some(AdmissionWait {
                resource: "disk",
                requested,
                available,
                live_reservations: usage.reservations.len(),
                own_reservations: super::own::count(usage),
                mark: usage.mark(),
                path: Some(disk.path.clone()),
            }));
        }
    }
    Ok(None)
}

pub(super) enum WaitPolicy<'a> {
    Single,
    Bundle(&'a mut dyn FnMut(&AdmissionWait) -> Result<()>),
}

impl WaitPolicy<'_> {
    fn announce(&self, claims: &[ReservationClaim], wait: &AdmissionWait) {
        match self {
            Self::Single => announce_wait(&claims[0].owner, wait),
            Self::Bundle(_) => tracing::info!(name: "resource_bundle_wait",
                stages = ?claims.iter().map(|claim| claim.owner.stage.as_str()).collect::<Vec<_>>(),
                resource = wait.resource, requested = wait.requested, available = wait.available,
                live_reservations = wait.live_reservations, "waiting for shared resource bundle"),
        }
    }
}

fn announce_wait(owner: &ReservationOwner, wait: &AdmissionWait) {
    tracing::info!(name: "resource_admission_wait", stage=%owner.stage, attempt=%owner.attempt_id,
        resource=wait.resource, requested=wait.requested, available=wait.available,
        live_reservations=wait.live_reservations, "waiting for shared resource capacity");
}

impl ResourcePool {
    pub fn try_reserve(
        &self,
        limits: PoolLimits,
        owner: ReservationOwner,
        request: ResourceRequest,
    ) -> Result<Admission> {
        self.reserve_with_probe(limits, owner, request, &platform::available_disk_bytes)
    }

    pub(super) fn reserve_with_probe(
        &self,
        limits: PoolLimits,
        owner: ReservationOwner,
        request: ResourceRequest,
        probe: &impl Fn(&Path) -> Result<u64>,
    ) -> Result<Admission> {
        Ok(self
            .reserve_bundle_with_probe(limits, vec![ReservationClaim { owner, request }], probe)?
            .map(|mut guards| guards.pop().expect("one admitted claim")))
    }

    /// Wait without holding a catalog transaction. Callers supply their own
    /// cancellation/ownership fence, which is checked before every admission.
    pub fn reserve(
        &self,
        limits: PoolLimits,
        owner: ReservationOwner,
        request: ResourceRequest,
        timeout: Duration,
        fence: &Fence<'_>,
    ) -> Result<ResourceReservation> {
        Ok(self
            .wait_for_capacity(
                limits,
                vec![ReservationClaim { owner, request }],
                timeout,
                fence,
                WaitPolicy::Single,
            )?
            .pop()
            .expect("one admitted claim"))
    }

    pub(super) fn wait_for_capacity(
        &self,
        limits: PoolLimits,
        claims: Vec<ReservationClaim>,
        timeout: Duration,
        fence: &Fence<'_>,
        mut policy: WaitPolicy<'_>,
    ) -> Result<Vec<ResourceReservation>> {
        let mut waiting = CapacityWait::new(timeout);
        let mut announced = false;
        loop {
            fence.poll()?;
            let wait = match self.reserve_bundle_with_probe(
                limits,
                claims.clone(),
                &platform::available_disk_bytes,
            )? {
                BundleAdmission::Granted(guards) => {
                    fence.check_now()?;
                    return Ok(guards);
                }
                BundleAdmission::Wait(wait) => wait,
            };
            // Catalog work can cross a cancellation boundary without granting capacity.
            let Some(remaining) = waiting.remaining(&claims[0].owner.stage, &wait) else {
                fence.check_now()?;
                let subject = match policy {
                    WaitPolicy::Single => "resource admission",
                    WaitPolicy::Bundle(_) => "resource bundle admission",
                };
                return Err(needs(Condition::ResourceRefused.with_message(format_args!(
                    "{subject} gave up after {:.0} s: {} {wait}; {} other reservation(s) of RNAA are live",
                    waiting.started().elapsed().as_secs_f64(),
                    claims[0].owner.stage,
                    wait.live_reservations
                )), wait.need()));
            };
            fence.poll()?;
            if let WaitPolicy::Bundle(on_wait) = &mut policy {
                on_wait(&wait)?;
                fence.poll()?;
            }
            if !announced {
                policy.announce(&claims, &wait);
                rnaa_runtime::test_wait::reached("resource capacity wait");
                announced = true;
            }
            let pause = poll_delay(waiting.started(), Duration::from_millis(50));
            std::thread::sleep(pause.min(remaining));
        }
    }
}

impl ResourceReservation {
    /// Give a live reader time to grow when another claim temporarily takes its memory.
    /// Give the current waiter a chance to accept the memory a second reader
    /// has just returned. Only the lock holder waits for a full growth budget.
    /// The caller may lend idle CPU slots and must stop suspended work on refusal or error.
    /// Past the configured wait, callers can release their claims and replan.
    /// Include only unspent disk bytes in the replacement request.
    pub fn try_grow_memory(
        &mut self,
        request: ResourceRequest,
        timeout: Duration,
        fence: &Fence<'_>,
        idle_cpu_threads: u64,
    ) -> Result<Option<AdmissionWait>> {
        let mut denied = self.try_resize_retaining_disk(request.clone())?;
        let Some(wait) = denied.as_ref().filter(|wait| {
            !timeout.is_zero() && wait.resource == "memory" && wait.live_reservations > 0
        }) else {
            return Ok(denied);
        };
        let start = Instant::now();
        let poll = Duration::from_millis(50);
        let mut yielded_cpu = false;
        if idle_cpu_threads > 0 && self.snapshot.requested.cpu_threads > 0 {
            fence.check_now()?;
            let mut paused = self.snapshot.requested.clone();
            paused.cpu_threads = paused.cpu_threads.saturating_sub(idle_cpu_threads);
            yielded_cpu = self.try_resize_retaining_disk(paused)?.is_none();
        }
        let handoff = (2 * poll).min(timeout.saturating_sub(start.elapsed()));
        let waiter = super::files::regular(&self.pool.root.join("memory-growth.lock"), true)?;
        let Some(_waiter) =
            wait_for_file_lock(waiter, LockMode::Exclusive, (handoff, poll), fence, || {
                rnaa_runtime::test_wait::reached("waiting for live memory growth handoff");
                Ok(())
            })?
        else {
            return Ok(denied);
        };
        announce_wait(&self.snapshot.owner, wait);
        rnaa_runtime::test_wait::reached("waiting to grow live input memory");
        loop {
            fence.check_now()?;
            denied = self.try_resize_retaining_disk(request.clone())?;
            let remaining = timeout.saturating_sub(start.elapsed());
            let blocked = denied.as_ref().is_some_and(|wait| {
                wait.live_reservations > 0
                    && (wait.resource == "memory" || (yielded_cpu && wait.resource == "CPU"))
            });
            if !blocked || remaining.is_zero() {
                return Ok(denied);
            }
            if denied.as_ref().is_some_and(|wait| wait.resource == "CPU") {
                rnaa_runtime::test_wait::reached("waiting to reacquire reader CPU");
            }
            std::thread::sleep(remaining.min(poll_delay(start, poll)));
        }
    }

    pub fn try_resize(&mut self, request: ResourceRequest) -> Result<Option<AdmissionWait>> {
        self.resize_request(request, false)
    }

    /// Change the request, and wait for disk space that others free, inside or
    /// outside RNAA. Return what is missing when the time is over.
    pub fn resize_when_disk_allows(
        &mut self,
        request: ResourceRequest,
        timeout: Duration,
        fence: &Fence<'_>,
    ) -> Result<Option<AdmissionWait>> {
        let mut waiting = CapacityWait::new(timeout);
        let mut announced = false;
        loop {
            let denied = self.try_resize(request.clone())?;
            let remaining = denied
                .as_ref()
                .filter(|wait| wait.resource == "disk")
                .and_then(|wait| {
                    let remaining = waiting.remaining(&self.snapshot.owner.stage, wait)?;
                    if !std::mem::replace(&mut announced, true) {
                        announce_wait(&self.snapshot.owner, wait);
                    }
                    Some(remaining)
                });
            let Some(remaining) = remaining else {
                return Ok(denied);
            };
            std::thread::sleep(remaining.min(Duration::from_millis(250)));
            fence.check_now()?;
        }
    }

    /// Keep reserved disk bytes while changing the CPU and memory allowances.
    /// The caller must deduct bytes already spent. A new path or extra bytes
    /// still need fresh disk admission.
    pub fn try_resize_retaining_disk(
        &mut self,
        request: ResourceRequest,
    ) -> Result<Option<AdmissionWait>> {
        self.resize_request(request, true)
    }

    fn resize_request(
        &mut self,
        mut request: ResourceRequest,
        retain_disk: bool,
    ) -> Result<Option<AdmissionWait>> {
        request.validate(self.snapshot.limits)?;
        request.normalize_disk_paths()?;
        if self.owner_file.is_none() {
            bail!("resource reservation has been released");
        }
        let Some(wait) = self.resize_normalized(&mut request, retain_disk)? else {
            return Ok(None);
        };
        if self.pool.relieve_memory_pressure(&wait)? {
            self.resize_normalized(&mut request, retain_disk)
        } else {
            Ok(Some(wait))
        }
    }

    fn resize_normalized(
        &mut self,
        request: &mut ResourceRequest,
        retain_disk: bool,
    ) -> Result<Option<AdmissionWait>> {
        let catalog = self.pool.catalog()?;
        let resized = self
            .pool
            .with_live_rows(&catalog, |transaction, mut live| {
                let position = live
                    .iter()
                    .position(|row| row.reservation_id == self.snapshot.reservation_id)
                    .context("resource reservation lost its catalog record")?;
                if live.remove(position) != *self.entry {
                    bail!("resource reservation changed outside its owner");
                }
                let usage = PoolSnapshot::from_rows(live)?;
                let mut entry = [ReservationClaim {
                    owner: self.snapshot.owner.clone(),
                    request: request.clone(),
                }];
                if self.pool.scheduled {
                    super::own::narrow(&usage, self.snapshot.limits, &mut entry);
                }
                let [ReservationClaim { request: entry, .. }] = entry;
                let prior = &self.snapshot.requested.disks;
                let disk_covered = retain_disk
                    && prior.len() == request.disks.len()
                    && prior
                        .iter()
                        .zip(&request.disks)
                        .all(|(held, next)| held.path == next.path && held.bytes >= next.bytes);
                let compute = ResourceRequest::compute(entry.cpu_threads, entry.memory_bytes);
                if let Some(wait) = denied(
                    &usage,
                    self.snapshot.limits,
                    if disk_covered { &compute } else { &entry },
                    &platform::available_disk_bytes,
                )? {
                    return Ok(Admission::Wait(wait));
                }
                let mut snapshot = self.snapshot.clone();
                snapshot.requested = std::mem::take(request);
                let mut row = snapshot.clone();
                row.requested = entry;
                transaction.execute_cached(
                    "UPDATE reservations SET descriptor_json=?1 WHERE reservation_id=?2",
                    rusqlite::params![serde_json::to_string(&row)?, row.reservation_id],
                )?;
                Ok(Admission::Granted((snapshot, row)))
            })?;
        match resized {
            Admission::Granted((snapshot, row)) => (self.snapshot, self.entry) = (snapshot, row),
            Admission::Wait(wait) => return Ok(Some(wait)),
        }
        Ok(None)
    }
}
