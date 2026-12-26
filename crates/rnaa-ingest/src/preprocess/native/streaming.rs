//! Grow one preprocessing reservation before handing additional bytes to fasterp.
use super::{engine::Settings, resources::Shape, *};
use rnaa_storage::error::Condition;
use std::{ops::ControlFlow, time::Duration};

const INITIAL_BYTES: u64 = 16 * 1024 * 1024;
/// Compression ratio and size of a typical adapter sample.
const EXPECTED_EXPANSION: u64 = 6;
const EXPECTED_SAMPLE_BYTES: u64 = 96 * 1024 * 1024;

struct Plan<'a> {
    sources: &'a FastqInputs,
    output: &'a Path,
    settings: Settings,
    capacity: u64,
    resident_bytes: u64,
    limit: Shape,
}

struct Reservation {
    shape: Shape,
    estimate: resources::Estimate,
}

impl Plan<'_> {
    fn bounds(&self) -> StreamingBounds {
        StreamingBounds {
            min_mate_sequence_bytes: [1; 2],
            max_mate_sequence_bytes: self.limit.sequence.map(|bytes| bytes as usize),
            max_fragments: self.limit.fragments,
            decoded_bytes: [Some(self.sources.decoded_bytes_upper()); 2],
            max_mate_record_bytes: self.limit.record,
            max_mate_packed_bytes: [u64::MAX; 2],
            max_mate_packed_growth_bytes: [None; 2],
        }
    }

    fn estimate(&self, shape: Shape) -> Result<resources::Estimate> {
        let mut estimate = resources::Estimate::new(
            shape,
            self.sources.paired(),
            self.sources.witness_json_bytes(),
            self.settings,
        )?;
        estimate.memory_bytes = estimate
            .memory_bytes
            .checked_add(self.resident_bytes)
            .context("preprocessing execution estimate overflows")?;
        Ok(estimate)
    }

    /// Typical reads, and the part of the library that memory depends on.
    fn initial(&self) -> Result<Shape> {
        let shape = |volume| {
            Shape {
                volume,
                sample: volume,
                fragments: volume / 256,
                record: [4096; 2],
                sequence: [512; 2],
            }
            .min(self.limit)
        };
        let expected = self
            .sources
            .encoded_bytes()
            .saturating_mul(EXPECTED_EXPANSION)
            .clamp(INITIAL_BYTES, EXPECTED_SAMPLE_BYTES);
        let expected = shape(expected);
        Ok(if self.estimate(expected)?.memory_bytes <= self.capacity {
            expected
        } else {
            shape(self.sources.encoded_bytes().min(INITIAL_BYTES))
        })
    }

    fn admit(
        &self,
        shape: Shape,
        context: &ExecutionResources,
        fence: &Fence<'_>,
    ) -> Result<(Reservation, ResourceReservation)> {
        let estimate = self.estimate(shape)?;
        if estimate.memory_bytes > self.capacity {
            return Err(memory_refused());
        }
        let guard = context.reserve("engine", estimate.request(self.output, 0)?, fence)?;
        Ok((Reservation { shape, estimate }, guard))
    }

    fn resize(
        &self,
        current: &mut Reservation,
        next: Shape,
        disk: &Mutex<disk::Disk>,
        wait: Option<(Duration, &Fence<'_>)>,
    ) -> Result<bool> {
        let estimate = self.estimate(next)?;
        if estimate.memory_bytes > self.capacity
            || !disk
                .lock()
                .expect("preprocessing disk allowance lock")
                .resize(&estimate, wait)?
        {
            return Ok(false);
        }
        *current = Reservation {
            shape: next,
            estimate,
        };
        Ok(true)
    }

    fn grow(
        &self,
        current: &mut Reservation,
        observed: Shape,
        disk: &Mutex<disk::Disk>,
        wait: (Duration, &Fence<'_>),
    ) -> Result<()> {
        let needed = current.shape.max(observed);
        let ample = current.shape.grown(needed, self.limit);
        // Give back speculative room before waiting for other claims.
        if self.resize(current, ample, disk, None)?
            || self.resize(current, needed, disk, None)?
            || self.resize(current, observed, disk, Some(wait))?
        {
            return Ok(());
        }
        Err(GrowthRefused.into())
    }
}

pub(super) fn process(
    sources: &FastqInputs,
    outputs: (&Path, Option<&Path>),
    settings: Settings,
    admission: &ExecutionResources,
    resident_bytes: u64,
    fence: &Fence<'_>,
) -> Result<Processed> {
    let plan = Plan {
        sources,
        output: outputs.0,
        settings,
        capacity: admission.limits().memory_bytes,
        resident_bytes,
        limit: resources::Estimate::limit(sources),
    };
    let startup = plan.admit(plan.initial()?, admission, fence)?;
    let observed = match attempt(&plan, outputs, startup, admission.timeout(), fence)? {
        ControlFlow::Continue(processed) => return Ok(processed),
        ControlFlow::Break(observed) => observed,
    };
    // The first claim is released. Reserve the observed prefix before reading
    // the input again, so claims that wait for each other cannot persist.
    let admitted = sources.recheck_on_failure(plan.admit(observed, admission, fence), fence)?;
    match attempt(&plan, outputs, admitted, admission.timeout(), fence)? {
        ControlFlow::Continue(processed) => Ok(processed),
        ControlFlow::Break(_) => sources.recheck_on_failure(Err(memory_refused()), fence),
    }
}

fn memory_refused() -> anyhow::Error {
    ResourceAdmissionError::new(
        Condition::ResourceRefused
            .with_message("insufficient memory to stream preprocessing input"),
    )
    .into()
}

fn attempt(
    plan: &Plan<'_>,
    outputs: (&Path, Option<&Path>),
    (reserved, guard): (Reservation, ResourceReservation),
    timeout: Duration,
    fence: &Fence<'_>,
) -> Result<ControlFlow<Shape, Processed>> {
    let staged = StagedReads::new(outputs, guard, &reserved.estimate, timeout)?;
    // Both decoding threads grow the one claim, and wait for it in turn.
    let state = Mutex::new((reserved, Shape::default()));
    let grow = |mate: usize,
                normalized: u64,
                record: u64,
                scratch: [u64; 2],
                progress: Option<&FastqSummary>|
     -> Result<()> {
        let (current, observed) = &mut *state.lock().expect("preprocessing reservation lock");
        observed.observe(mate, normalized, record.max(scratch[mate]), progress);
        if current.shape.covers(*observed) {
            return Ok(());
        }
        fence.check_now()?;
        if !plan.limit.covers(*observed) {
            return Err(GrowthRefused.into());
        }
        plan.grow(current, *observed, &staged.disk, (timeout, fence))
    };
    let budget = DecodeBudget::new(Some(plan.sources.decoded_bytes_upper())).with_admission(&grow);
    let result = staged.process(plan.sources, plan.bounds(), plan.settings, &budget, fence)?;
    let (reservation, observed) = state.into_inner().expect("preprocessing reservation lock");
    let Some((report, summary)) = result else {
        return Ok(ControlFlow::Break(observed));
    };
    Ok(ControlFlow::Continue(Processed {
        report,
        observed: summary,
        estimate: reservation.estimate,
        processing: staged.into_reservation(),
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{fastq::fixture_mates, test_resources};
    use rnaa_storage::resources::ResourceRequest;
    use std::time::Instant;

    const MIB: u64 = 1024 * 1024;

    fn context(dir: &Path, wait_seconds: u64) -> Result<ExecutionResources> {
        ExecutionResources::open(
            &test_resources::config(dir, 2, 512, wait_seconds),
            test_resources::owner(dir, "preprocess", "fixture", None),
        )
    }

    /// Many short pairs, then one with a long description, whose copies need
    /// more memory than the initial claim.
    fn late_growth(dir: &Path) -> Result<FastqInputs> {
        let read = format!("\n{}\n+\n{}\n", "ACGT".repeat(25), "I".repeat(100));
        let short: String = (0..4000).map(|index| format!("@r{index}{read}")).collect();
        let long = format!("{short}@last {}{read}", "x".repeat(4 * MIB as usize));
        let (layout, files) =
            fixture_mates(dir, "fastq", &[&long, &format!("{short}@last{read}")])?;
        let limits = crate::fastq::FastqLimits {
            max_line_bytes: 6 * MIB as usize,
            max_decoded_bytes: None,
        };
        FastqInputs::capture(layout, &files, limits, &Fence::never())
    }

    fn trim(
        dir: &Path,
        name: &str,
        sources: &FastqInputs,
        resources: &ExecutionResources,
        fence: &Fence<'_>,
    ) -> Result<(Processed, [Vec<u8>; 2])> {
        let [first, second] = [1, 2].map(|mate| dir.join(format!("{name}.{mate}.gz")));
        let outputs = (first.as_path(), Some(second.as_path()));
        let settings = Settings::new(2, false);
        let processed = process(sources, outputs, settings, resources, 0, fence)?;
        Ok((processed, [fs::read(&first)?, fs::read(&second)?]))
    }

    #[test]
    fn growth_waits_for_a_peer_and_keeps_the_open_input() -> Result<()> {
        let root = tempfile::tempdir()?;
        let dir = root.path();
        let sources = late_growth(dir)?;
        let resources = context(dir, 30)?;
        let (control, expected) = trim(dir, "control", &sources, &resources, &Fence::never())?;
        let peak = control.estimate.memory_bytes;
        assert_eq!(control.observed.fragments, 4001);
        assert_eq!(control.report["passed_reads"], 8002);
        drop(control);

        // The peer leaves room to start, but not for the last pair.
        let bytes = resources.limits().memory_bytes - peak + 8 * MIB;
        let peer =
            resources.reserve("peer", ResourceRequest::compute(0, bytes), &Fence::never())?;
        let held = Mutex::new((Some(peer), None::<Instant>));
        // Waiting for memory lends all but one CPU thread.
        let release_while_waiting = || -> Result<()> {
            let (peer, waiting) = &mut *held.lock().unwrap();
            let lent = peer.is_some()
                && resources.pool().snapshot()?.reservations.iter().any(|row| {
                    row.owner.stage == "preprocess.engine" && row.requested.cpu_threads == 1
                });
            if lent
                && waiting
                    .get_or_insert_with(Instant::now)
                    .elapsed()
                    .as_millis()
                    > 100
            {
                peer.take().unwrap().release()?;
            }
            Ok(())
        };
        let fence = Fence::unthrottled(&release_while_waiting);
        let (waited, output) = trim(dir, "waited", &sources, &resources, &fence)?;
        assert!(held.lock().unwrap().0.is_none(), "growth never waited");
        assert_eq!(waited.report["passed_reads"], 8002);
        assert_eq!(waited.processing.snapshot().requested.cpu_threads, 2);
        assert!(output == expected);
        Ok(())
    }

    #[test]
    fn refused_growth_restarts_once_with_the_observed_shape() -> Result<()> {
        let root = tempfile::tempdir()?;
        let dir = root.path();
        let sources = late_growth(dir)?;
        let resources = context(dir, 1)?;
        let (control, expected) = trim(dir, "control", &sources, &resources, &Fence::never())?;
        let peak = control.estimate.memory_bytes;
        drop(control);
        let bytes = resources.limits().memory_bytes - peak + 8 * MIB;
        let peer =
            resources.reserve("peer", ResourceRequest::compute(0, bytes), &Fence::never())?;
        let held = Mutex::new((Some(peer), None::<String>));
        // Release only once the first claim is gone.
        let release_between_attempts = || -> Result<()> {
            let (peer, engine) = &mut *held.lock().unwrap();
            if peer.is_some() {
                let claim = resources
                    .pool()
                    .snapshot()?
                    .reservations
                    .into_iter()
                    .find(|row| row.owner.stage == "preprocess.engine")
                    .map(|row| row.reservation_id);
                if engine.is_some() && claim != *engine {
                    peer.take().unwrap().release()?;
                }
                *engine = engine.take().or(claim);
            }
            Ok(())
        };
        let fence = Fence::unthrottled(&release_between_attempts);
        let (restarted, output) = trim(dir, "restarted", &sources, &resources, &fence)?;
        assert!(held.lock().unwrap().0.is_none());
        assert_eq!(restarted.report["passed_reads"], 8002);
        assert!(output == expected);

        // Without room for the observed input the run is refused.
        drop(restarted);
        let bytes = resources.limits().memory_bytes - peak + 8 * MIB;
        let _peer =
            resources.reserve("peer", ResourceRequest::compute(0, bytes), &Fence::never())?;
        let error = trim(dir, "refused", &sources, &resources, &Fence::never())
            .err()
            .unwrap();
        assert_eq!(
            rnaa_storage::error::condition(&error),
            Some(Condition::ResourceRefused)
        );
        assert!(!dir.join("refused.1.gz").exists());
        Ok(())
    }
}
