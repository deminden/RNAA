//! Memory that a mate or a pair may take while its reads are decoded.
use super::super::FastqSummary;
use super::*;
use anyhow::{Result, anyhow};
use std::sync::{
    Condvar, Mutex,
    atomic::{AtomicU64, Ordering},
};

pub(super) fn packed_growth_fits(limit: Option<u64>, observed: Option<u64>) -> bool {
    limit.is_none_or(|limit| observed.unwrap_or(0) <= limit)
}

pub(crate) type ShapeAdmission<'a> = dyn Fn(
        usize,
        &FastqSummary,
        u64,
        Option<&MateObservation>,
        bool,
        &mut StreamingBounds,
    ) -> Result<bool>
    + Sync
    + 'a;
pub(crate) type ScratchRelease<'a> =
    dyn Fn(usize, usize) -> Result<Option<StreamingBounds>> + Sync + 'a;
type RecordAdmission<'a> =
    dyn Fn(usize, u64, u64, [u64; 2], Option<&FastqSummary>) -> Result<()> + Sync + 'a;

#[derive(Debug)]
pub(crate) struct GrowthRefused;

impl std::fmt::Display for GrowthRefused {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("streamed FASTQ input needs a larger reservation")
    }
}

impl std::error::Error for GrowthRefused {}

pub(super) fn grow_shape(
    bounds: &mut StreamingBounds,
    admit: Option<&ShapeAdmission<'_>>,
    mate: usize,
    seen: &FastqSummary,
    packed_bytes: u64,
    budget: &DecodeBudget<'_>,
) -> Result<()> {
    if let Some(admit) = admit
        && let Some(expanded) = match &budget.paired {
            Some(paired) => paired.resize(mate, seen, |other, reclaim_peer, bounds| {
                admit(mate, seen, packed_bytes, other, reclaim_peer, bounds)
            }),
            None => admit(mate, seen, packed_bytes, None, false, bounds)
                .map(|admitted| admitted.then_some(*bounds)),
        }?
    {
        debug_assert!(expanded.covers(mate, seen, seen.max_record_bytes, packed_bytes));
        *bounds = expanded;
        return Ok(());
    }
    Err(GrowthRefused.into())
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Refill {
    Idle,
    Reading,
    WaitingForPeer,
    Failed,
}

pub(super) struct PairedShape {
    bounds: StreamingBounds,
    pub(super) observed: [Option<MateObservation>; 2],
    refills: [Refill; 2],
}

pub(super) struct PairedAdmission {
    pub(super) shape: Mutex<PairedShape>,
    boundary: Condvar,
}

pub(super) struct RefillGuard<'a> {
    paired: &'a PairedAdmission,
    mate: usize,
    pub(super) observed: Option<MateObservation>,
}

impl Drop for RefillGuard<'_> {
    fn drop(&mut self) {
        self.paired.finish_refill(self.mate, self.observed.take());
    }
}

impl PairedAdmission {
    pub(super) fn begin_refill(&self, mate: usize) -> (StreamingBounds, RefillGuard<'_>) {
        let shape = self.shape.lock().expect("paired FASTQ shape lock");
        let mut shape = self
            .boundary
            .wait_while(shape, |shape| {
                shape.refills[1 - mate] == Refill::WaitingForPeer
            })
            .expect("paired FASTQ shape lock");
        shape.refills[mate] = Refill::Reading;
        (
            shape.bounds,
            RefillGuard {
                paired: self,
                mate,
                observed: None,
            },
        )
    }

    fn finish_refill(&self, mate: usize, observed: Option<MateObservation>) {
        let mut shape = self
            .shape
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        // An unsuccessful refill can retain scratch absent from its observation.
        shape.refills[mate] = if let Some(observed) = observed {
            shape.observed[mate] = Some(observed);
            Refill::Idle
        } else {
            Refill::Failed
        };
        if shape.refills[1 - mate] == Refill::WaitingForPeer {
            self.boundary.notify_all();
        }
    }

    fn release_record_buffer(&self, mate: usize) {
        let mut shape = self.shape.lock().expect("paired FASTQ shape lock");
        debug_assert!(shape.refills[mate] == Refill::Idle);
        if let Some(observed) = &mut shape.observed[mate] {
            observed.summary.max_record_bytes = 0;
        }
    }

    pub(super) fn resize(
        &self,
        mate: usize,
        seen: &FastqSummary,
        admit: impl Fn(Option<&MateObservation>, bool, &mut StreamingBounds) -> Result<bool>,
    ) -> Result<Option<StreamingBounds>> {
        let peer = 1 - mate;
        let attempt = |shape: &mut PairedShape| {
            // Keep a released allowance visible even if the pending growth fails.
            admit(
                shape.observed[peer].as_ref(),
                matches!(shape.refills[peer], Refill::Idle | Refill::WaitingForPeer),
                &mut shape.bounds,
            )
        };
        let mut shape = self.shape.lock().expect("paired FASTQ shape lock");
        let mut admitted = attempt(&mut shape)?;
        if !admitted && shape.refills[peer] == Refill::Reading {
            // A reader pauses before the next allocation or handoff. Its
            // requested prefix bounds all that it can occupy while waiting.
            // The peer may grow against that prefix without waiting in turn.
            shape.observed[mate] = Some(MateObservation {
                summary: seen.clone(),
                finished: false,
            });
            shape.refills[mate] = Refill::WaitingForPeer;
            shape = self
                .boundary
                .wait_while(shape, |shape| shape.refills[peer] == Refill::Reading)
                .expect("paired FASTQ shape lock");
            shape.refills[mate] = Refill::Reading;
            self.boundary.notify_all();
            if shape.refills[peer] == Refill::Idle {
                admitted = attempt(&mut shape)?;
            }
        }
        Ok(admitted.then_some(shape.bounds))
    }
}

pub(crate) struct DecodeBudget<'a> {
    limit: Option<u64>,
    decoded: AtomicU64,
    normalized: AtomicU64,
    pub(super) scratch: [AtomicU64; 2],
    admit: Option<&'a RecordAdmission<'a>>,
    pub(super) paired: Option<PairedAdmission>,
    pub(super) release: Option<&'a ScratchRelease<'a>>,
}

impl<'a> DecodeBudget<'a> {
    pub(crate) fn new(limit: Option<u64>) -> Self {
        Self {
            limit,
            decoded: AtomicU64::new(0),
            normalized: AtomicU64::new(0),
            scratch: Default::default(),
            admit: None,
            paired: None,
            release: None,
        }
    }

    /// Keep both readers' allowances and refill boundaries under one lock.
    pub(crate) fn with_paired_shape(mut self, bounds: StreamingBounds) -> Self {
        self.paired = Some(PairedAdmission {
            shape: Mutex::new(PairedShape {
                bounds,
                observed: [None, None],
                refills: [Refill::Idle; 2],
            }),
            boundary: Condvar::new(),
        });
        self
    }

    /// Admit normalized volume and scratch for preprocessing's single reader
    /// thread. Partial records ask only for scratch at their current wire size.
    pub(crate) fn with_admission(mut self, admit: &'a RecordAdmission<'a>) -> Self {
        self.admit = Some(admit);
        self
    }

    pub(crate) fn with_scratch_release(mut self, release: &'a ScratchRelease<'a>) -> Self {
        self.release = Some(release);
        self
    }

    pub(super) fn reclaim_record_buffer(
        &self,
        mate: usize,
        sequence: usize,
    ) -> Result<Option<StreamingBounds>> {
        let Some(release) = self.release else {
            return Ok(None);
        };
        if let Some(paired) = &self.paired {
            let mut shape = paired.shape.lock().expect("paired FASTQ shape lock");
            if let Some(bounds) = release(mate, sequence)? {
                shape.bounds = bounds;
            }
            return Ok(None); // Both readers obtain the shared bounds at begin_refill.
        }
        release(mate, sequence)
    }

    pub(super) fn reserve_record_buffer(&self, mate: usize, bytes: u64) -> Result<()> {
        self.admit_record(mate, bytes, None)
    }

    pub(super) fn release_record_buffer(&self, mate: usize) {
        if self.admit.is_some() {
            self.scratch[mate].store(0, Ordering::Relaxed);
        }
        if let Some(paired) = &self.paired {
            paired.release_record_buffer(mate);
        }
    }

    fn admit_record(
        &self,
        mate: usize,
        wire: u64,
        completed: Option<(u64, &FastqSummary)>,
    ) -> Result<()> {
        let Some(admit) = self.admit else {
            return Ok(());
        };
        let (normalized, progress) = if let Some((bytes, progress)) = completed {
            let previous = self
                .normalized
                .try_update(Ordering::Relaxed, Ordering::Relaxed, |seen| {
                    seen.checked_add(bytes)
                })
                .map_err(|_| anyhow!("normalized FASTQ byte count overflows"))?;
            (previous + bytes, Some(progress))
        } else {
            (self.normalized.load(Ordering::Relaxed), None)
        };
        let mut scratch = self
            .scratch
            .each_ref()
            .map(|bytes| bytes.load(Ordering::Relaxed));
        if wire > scratch[mate] {
            self.scratch[mate].store(wire, Ordering::Relaxed);
            scratch[mate] = wire;
        }
        admit(mate, normalized, wire, scratch, progress)
    }

    pub(super) fn count(
        &self,
        mate: usize,
        wire: u64,
        normalized: u64,
        progress: &FastqSummary,
    ) -> Result<()> {
        if let Some(limit) = self.limit {
            self.decoded
                .try_update(Ordering::Relaxed, Ordering::Relaxed, |seen| {
                    seen.checked_add(wire).filter(|&total| total <= limit)
                })
                .map_err(|_| super::super::decoded_limit_exceeded(limit))?;
        }
        self.admit_record(mate, wire, Some((normalized, progress)))
    }
}
