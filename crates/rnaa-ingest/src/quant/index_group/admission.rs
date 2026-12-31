//! Resident graph ownership, atomic first-run admission and idle eviction.
use super::*;
use crate::quant::resources::QuantResources;
use rnaa_storage::resources::{
    Admission, AdmissionWait, BundleAdmission, CapacityWait, ExecutionResources,
    ReservationSnapshot, ResourceAdmissionError, ResourceRequest, ResourceReservation,
};
use rnaa_storage::{memory_turn, process_memory};
use std::{ops::Deref, path::PathBuf, sync::TryLockError, time::Duration};

pub(in crate::quant) struct ResidentIndex {
    pub index: BifrostIndex,
    // Field order: free the graph before releasing its memory promise.
    pub reservation: ResourceReservation,
    pub pool_root: PathBuf,
}
impl Deref for ResidentIndex {
    type Target = BifrostIndex;
    fn deref(&self) -> &BifrostIndex {
        &self.index
    }
}

pub(in crate::quant) struct RunLease {
    pub index: Arc<ResidentIndex>,
    pub reservation: ResourceReservation,
}

pub(in crate::quant) struct ScanLease {
    _reservation: ResourceReservation,
    // A warm scan can reuse the process allowance only while the index is pinned.
    _index: Option<Arc<ResidentIndex>>,
}

impl Deref for RunLease {
    type Target = BifrostIndex;
    fn deref(&self) -> &BifrostIndex {
        &self.index.index
    }
}
impl RunLease {
    pub fn snapshots(&self) -> Vec<ReservationSnapshot> {
        [&self.index.reservation, &self.reservation]
            .map(|guard| guard.snapshot().clone())
            .into()
    }
}

pub(in crate::quant) fn wait(
    waiting: &mut CapacityWait,
    reason: Option<AdmissionWait>,
) -> Result<()> {
    // Another worker loads the index; it reports its own wait.
    let over = match &reason {
        Some(reason) => waiting.remaining("quant", reason).is_none(),
        None => waiting.is_over(),
    };
    if over {
        return Err(ResourceAdmissionError::new(rnaa_storage::error::needs(
            anyhow::anyhow!(
                "quant resource admission gave up after {:.0} s: {}",
                waiting.started().elapsed().as_secs_f64(),
                reason.as_ref().map_or_else(
                    || "another worker is still loading the index".into(),
                    |wait| format!("quantification {wait}")
                )
            ),
            rnaa_storage::error::Need::resource(reason.map_or("memory", |wait| wait.resource)),
        ))
        .into());
    }
    std::thread::sleep(rnaa_storage::filesystem::poll_delay(
        waiting.started(),
        Duration::from_millis(50),
    ));
    Ok(())
}
fn announce(phase: &str, reason: &AdmissionWait, announced: &mut bool) {
    if !*announced {
        tracing::info!(
            phase,
            resource = reason.resource,
            requested = reason.requested,
            available = reason.available,
            live_reservations = reason.live_reservations,
            "quantification waiting for shared resources"
        );
        *announced = true;
    }
}
impl QuantIndexGroup {
    pub(in crate::quant) fn stream_memory_hint(
        &self,
        context: &ExecutionResources,
        threads: u64,
    ) -> Result<Option<u64>> {
        let own_index = {
            let Ok(index) = self.index.try_lock() else {
                return Ok(None);
            };
            index
                .as_ref()
                .filter(|index| index.pool_root == context.pool().root())
                .map(|index| {
                    let claim = index.reservation.snapshot();
                    (claim.reservation_id.clone(), claim.limits)
                })
        };
        let own_id = own_index.as_ref().map(|(id, _)| id.as_str());
        let live = context
            .pool()
            .snapshot_if_competing(own_id)
            .map_err(ResourceAdmissionError::new)?;
        let (limits, used_cpus, used_memory) = if let Some(live) = live {
            let resident = live
                .reservations
                .iter()
                .find(|claim| Some(claim.reservation_id.as_str()) == own_id)
                .map_or(0, |claim| claim.requested.memory_bytes);
            (
                live.effective_limits,
                live.cpu_threads,
                live.memory_bytes - resident,
            )
        } else {
            (own_index.map(|(_, limits)| limits), 0, 0)
        };
        let requested = context.limits();
        let Some(limits) = limits.filter(|limits| {
            // Memory availability may change while waiting for CPU slots.
            requested
                .cpu_threads
                .min(limits.cpu_threads)
                .saturating_sub(used_cpus)
                >= threads
        }) else {
            return Ok(None);
        };
        Ok(Some(
            requested
                .memory_bytes
                .min(limits.memory_bytes)
                .saturating_sub(used_memory),
        ))
    }

    pub fn has_resident_index(&self) -> bool {
        self.index.try_lock().is_ok_and(|slot| slot.is_some())
    }

    /// Safe only when the cache owns the last graph reference. Used before
    /// waiting for run capacity and when preprocessing must feed later waves.
    pub fn release_idle(&self) -> Result<bool> {
        let mut slot = match self.index.try_lock() {
            Ok(slot) => slot,
            Err(TryLockError::WouldBlock) => return Ok(false),
            Err(TryLockError::Poisoned(_)) => bail!("quant index loader panicked"),
        };
        if slot
            .as_ref()
            .is_some_and(|index| Arc::strong_count(index) == 1)
        {
            drop(slot.take());
            self.evictions.fetch_add(1, Ordering::Relaxed);
            return Ok(true);
        }
        Ok(false)
    }

    /// Evict only after memory admission waits and no CPU work owns the pool.
    pub fn relieve_idle_pressure(
        &self,
        context: &ExecutionResources,
        wait: &AdmissionWait,
    ) -> Result<()> {
        if wait.resource == "memory" && context.pool().snapshot()?.cpu_threads == 0 {
            self.release_idle()?;
        }
        Ok(())
    }

    pub(in crate::quant) fn acquire_scan(
        &self,
        context: &ExecutionResources,
        request: ResourceRequest,
        fence: &Fence<'_>,
    ) -> Result<ScanLease> {
        fence.poll()?;
        let mut waiting = CapacityWait::new(context.timeout());
        let mut announced = false;
        loop {
            fence.poll()?;
            let index = self.index.try_lock().ok().and_then(|slot| {
                slot.as_ref()
                    .filter(|index| index.pool_root == context.pool().root())
                    .cloned()
            });
            let mut actual = request.clone();
            if let Some(index) = &index {
                actual.memory_bytes -= crate::fastq::CAPTURE_PROCESS_BYTES;
                if Arc::strong_count(index) == 2 {
                    // Only the cache and this scan hold the index. A previous
                    // mapper can leave resident pages outside the graph claim.
                    let claimed = index.reservation.snapshot().requested.memory_bytes;
                    let held = || process_memory::current_process_rss().unwrap_or(0);
                    let limit = context.limits().memory_bytes;
                    let fits = |retained: u64| actual.memory_bytes + retained <= limit;
                    let mut retained = held().saturating_sub(claimed);
                    if !fits(retained) && fits(0) {
                        process_memory::give_back();
                        retained = held().saturating_sub(claimed);
                        if !fits(retained) {
                            return Err(memory_turn::refuse(
                                context,
                                format_args!(
                                    "this process holds {} of memory from earlier runs",
                                    rnaa_runtime::usage::gigabytes(retained)
                                ),
                            ));
                        }
                    }
                    actual.memory_bytes = actual
                        .memory_bytes
                        .checked_add(retained)
                        .context("warm FASTQ capture memory estimate overflows")?;
                }
            } else {
                actual.memory_bytes = actual
                    .memory_bytes
                    .checked_add(self.resident_overhead)
                    .context("cold FASTQ capture memory estimate overflows")?;
            }
            match context.try_reserve("scan", actual)? {
                Admission::Granted(guard) => {
                    fence.poll()?;
                    return Ok(ScanLease {
                        _reservation: guard,
                        _index: index,
                    });
                }
                Admission::Wait(reason) => {
                    drop(index);
                    announce("scan", &reason, &mut announced);
                    self.relieve_idle_pressure(context, &reason)?;
                    wait(&mut waiting, Some(reason))?;
                }
            }
        }
    }
    pub(in crate::quant) fn acquire(
        &self,
        estimate: &QuantResources,
        run: ResourceRequest,
        context: &ExecutionResources,
        fence: &Fence<'_>,
    ) -> Result<RunLease> {
        let mut waiting = CapacityWait::new(context.timeout());
        let mut announced = false;
        loop {
            fence.poll()?;
            let mut slot = match self.index.try_lock() {
                Ok(slot) => slot,
                Err(TryLockError::WouldBlock) => {
                    wait(&mut waiting, None)?;
                    continue;
                }
                Err(TryLockError::Poisoned(_)) => bail!("quant index loader panicked"),
            };
            if let Some(index) = slot.as_ref() {
                if index.pool_root != context.pool().root() {
                    bail!("quant group cannot mix resource pools");
                }
                let resident = index.reservation.snapshot().requested.memory_bytes;
                if resident
                    .checked_add(run.memory_bytes)
                    .is_none_or(|n| n > context.limits().memory_bytes)
                {
                    return Err(ResourceAdmissionError::new(rnaa_storage::error::needs(
                        anyhow::anyhow!(
                            "resident index plus quant run exceeds its own memory capacity"
                        ),
                        rnaa_storage::error::Need::Resource("memory"),
                    ))
                    .into());
                }
                match context.try_reserve("run", run.clone())? {
                    Admission::Granted(guard) => {
                        fence.poll()?;
                        self.verify(fence)?;
                        return Ok(RunLease {
                            index: Arc::clone(index),
                            reservation: guard,
                        });
                    }
                    Admission::Wait(reason) => {
                        announce("run", &reason, &mut announced);
                        if reason.resource == "memory"
                            && Arc::strong_count(index) == 1
                            && context.pool().snapshot()?.cpu_threads == 0
                        {
                            drop(slot.take());
                            self.evictions.fetch_add(1, Ordering::Relaxed);
                            drop(slot);
                            // Retry cold with no resident allocation held. The
                            // first run and index must then fit atomically.
                            continue;
                        }
                        drop(slot);
                        wait(&mut waiting, Some(reason))?;
                        continue;
                    }
                }
            }
            match context.try_reserve_bundle(vec![
                ("index", estimate.index_request(true)),
                ("run", run.clone()),
            ])? {
                BundleAdmission::Wait(reason) => {
                    announce("index_and_run", &reason, &mut announced);
                    drop(slot);
                    wait(&mut waiting, Some(reason))?;
                }
                BundleAdmission::Granted(mut guards) => {
                    let run_guard = guards.pop().expect("run claim");
                    let mut index_guard = guards.pop().expect("index claim");
                    fence.poll()?;
                    let peak_before_load =
                        tracing::enabled!(target: "rnaa::calibration", tracing::Level::TRACE)
                            .then(rnaa_storage::process_memory::current_process_peak_rss)
                            .flatten();
                    let index = self.build(estimate.threads, fence)?;
                    tracing::trace!(
                        target: "rnaa::calibration",
                        memory_bytes = index_guard.snapshot().requested.memory_bytes
                            + run_guard.snapshot().requested.memory_bytes,
                        peak_before_bytes = peak_before_load.unwrap_or_default(),
                        resident_bytes = rnaa_storage::process_memory::current_process_rss().unwrap_or_default(),
                        peak_through_bytes = rnaa_storage::process_memory::current_process_peak_rss().unwrap_or_default(),
                        "quant index load RSS"
                    );
                    if index_guard
                        .try_resize(estimate.index_request(false))?
                        .is_some()
                    {
                        bail!("cannot reduce index loading reservation to resident ownership");
                    }
                    let index = Arc::new(ResidentIndex {
                        index,
                        reservation: index_guard,
                        pool_root: context.pool().root().into(),
                    });
                    fence.check_now()?;
                    *slot = Some(Arc::clone(&index));
                    self.loads.fetch_add(1, Ordering::Relaxed);
                    return Ok(RunLease {
                        index,
                        reservation: run_guard,
                    });
                }
            }
        }
    }
}
