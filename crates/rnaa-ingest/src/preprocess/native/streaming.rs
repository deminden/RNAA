//! Grow one preprocessing reservation before handing additional bytes to fasterp.
use super::*;
use crate::fastq::{grow_bound, reduced_scratch};
use rnaa_storage::error::Condition;
use std::{
    cell::Cell,
    ops::ControlFlow,
    sync::Mutex,
    time::{Duration, Instant},
};

const INITIAL_NORMALIZED_BYTES: u64 = 16 * 1024 * 1024;
const INITIAL_SEQUENCE_BYTES: u64 = 150;
const STREAM_BATCH_BYTES: usize = 256 * 1024;
const COMPACT_BATCH_BYTES: usize = 64 * 1024;
const STREAM_BATCH_RECORDS: usize = 2048;
const COMPACT_BATCH_RECORDS: usize = 512;

fn compact(mut options: NativeProcessOptions) -> NativeProcessOptions {
    options.batch_bytes = COMPACT_BATCH_BYTES;
    options.max_batch_records = COMPACT_BATCH_RECORDS;
    options
}

#[derive(Clone, Copy, PartialEq, Eq)]
struct Envelope {
    normalized: u64,
    mate_bytes: [u64; 2],
    fragments: u64,
    record: [u64; 2],
    scratch: [u64; 2],
    min_record: [u64; 2],
    sequence: [u64; 2],
}

impl Envelope {
    const EMPTY: Self = Self {
        normalized: 0,
        mate_bytes: [0; 2],
        fragments: 0,
        record: [0; 2],
        scratch: [0; 2],
        min_record: [u64::MAX; 2],
        sequence: [0; 2],
    };
}

#[derive(Clone, Copy)]
struct Plan<'a> {
    sources: &'a FastqInputs,
    output: &'a Path,
    options: NativeProcessOptions,
    capacity: u64,
    resident_bytes: u64,
    wire_limit: u64,
    limit: Envelope,
}

struct Reservation {
    envelope: Envelope,
    batches: usize,
    estimate: resources::Estimate,
    last_release: [Option<Instant>; 2],
}

impl<'a> Plan<'a> {
    fn new(
        sources: &'a FastqInputs,
        output: &'a Path,
        mut options: NativeProcessOptions,
        capacity: u64,
    ) -> Self {
        options.batch_bytes = STREAM_BATCH_BYTES;
        options.max_batch_records = STREAM_BATCH_RECORDS;
        options.min_record_bytes = resources::MIN_NORMALIZED_RECORD_BYTES as usize;
        let files = sources.inputs().len() as u64;
        let wire_limit = sources.decoded_bytes_upper();
        // Normalization can append one final newline to each lane.
        let normalized = wire_limit.saturating_add(files);
        let mate_bytes = sources
            .mate_decoded_bytes_upper()
            .map(|bytes| bytes.saturating_add(files));
        let mates = 1 + u64::from(sources.paired());
        let fragments = sources
            .fragments_upper()
            .min(normalized / (resources::MIN_NORMALIZED_RECORD_BYTES * mates));
        // A slightly larger batch can avoid a second set of statistics.
        if normalized <= 2 * STREAM_BATCH_BYTES as u64 {
            options.batch_bytes = options.batch_bytes.max(normalized as usize);
        }
        let engine_record = (isize::MAX as usize / options.max_in_flight_batches)
            .saturating_sub(options.batch_bytes)
            .saturating_sub(2);
        let record = sources
            .mate_record_bytes_upper()
            .map(|bytes| bytes.min(wire_limit).min(engine_record as u64));
        let sequence = record.map(|bytes| (bytes / 2).min(sources.limits.max_line_bytes as u64));
        options.max_record_bytes =
            ((record[0].max(record[1]) + 1) as usize).max(options.min_record_bytes);
        Self {
            sources,
            output,
            options,
            capacity,
            resident_bytes: 0,
            wire_limit,
            limit: Envelope {
                normalized,
                mate_bytes,
                fragments,
                record,
                scratch: record,
                min_record: [resources::MIN_NORMALIZED_RECORD_BYTES - 1; 2],
                sequence,
            },
        }
    }

    fn bounds(&self, envelope: Envelope) -> crate::fastq::StreamingBounds {
        crate::fastq::StreamingBounds {
            min_mate_sequence_bytes: [1; 2],
            max_mate_sequence_bytes: envelope.sequence.map(|bytes| bytes as usize),
            max_fragments: envelope.fragments,
            decoded_bytes: [Some(self.wire_limit); 2],
            max_mate_record_bytes: envelope.record,
            max_mate_packed_bytes: [u64::MAX; 2],
            max_mate_packed_growth_bytes: [None; 2],
        }
    }

    fn summary(&self, envelope: Envelope) -> FastqSummary {
        FastqSummary {
            paired: self.sources.paired(),
            fragments: envelope.fragments,
            max_mate_sequence_bytes: envelope.sequence.map(|bytes| bytes as usize),
            max_mate_record_bytes: envelope.record,
            r1_normalized_bytes: envelope.mate_bytes[0],
            r2_normalized_bytes: envelope.mate_bytes[1],
            ..Default::default()
        }
    }

    fn estimate(
        &self,
        envelope: Envelope,
        batches: usize,
        paused_mate: Option<usize>,
    ) -> Result<resources::Estimate> {
        let mut options = self.options;
        options.max_in_flight_batches = batches;
        let mut estimate = resources::Estimate::for_stream(
            &self.summary(envelope),
            self.sources,
            options,
            envelope.normalized,
            envelope.min_record,
            envelope.scratch,
            paused_mate,
        )?;
        estimate.memory_bytes = estimate
            .memory_bytes
            .checked_add(self.resident_bytes)
            .context("preprocessing execution estimate overflows")?;
        Ok(estimate)
    }

    fn reservation(&self, envelope: Envelope) -> Result<Reservation> {
        let batches = self.options.max_in_flight_batches;
        Ok(Reservation {
            envelope,
            batches,
            estimate: self.estimate(envelope, batches, None)?,
            last_release: [None; 2],
        })
    }

    fn initial_envelope(&self, encoded: u64) -> Envelope {
        let record = self.limit.record.map(|bytes| bytes.min(4096));
        Envelope {
            // Leave headroom for other runs before the compression ratio is known.
            normalized: self
                .limit
                .normalized
                .min(encoded.saturating_mul(32).max(INITIAL_NORMALIZED_BYTES)),
            // Keep startup geometry tied to the whole group. Per-mate
            // allowances are reclaimed only after both readers start.
            mate_bytes: [u64::MAX; 2],
            fragments: self.limit.fragments,
            record,
            scratch: record,
            // No records are live yet. Admit the first record, and every new
            // minimum, before its buffer enters an engine batch.
            min_record: [record[0].max(record[1]); 2],
            sequence: self
                .limit
                .sequence
                .map(|bytes| bytes.min(INITIAL_SEQUENCE_BYTES)),
        }
    }

    fn admit_initial(
        &mut self,
        context: &ExecutionResources,
        fence: &Fence<'_>,
    ) -> Result<(Reservation, ResourceReservation)> {
        let encoded = self.sources.encoded_bytes();
        let initial = self.initial_envelope(encoded);
        let mut reduced = initial;
        reduced.normalized = initial.normalized.min(INITIAL_NORMALIZED_BYTES);
        let mut compressed = reduced;
        compressed.normalized = reduced
            .normalized
            .min(encoded.max(COMPACT_BATCH_BYTES as u64));
        let compact = compact(self.options);
        let single = NativeProcessOptions {
            max_in_flight_batches: 1,
            ..compact
        };
        let mut candidates = [
            (self.options, initial),
            (self.options, reduced),
            (compact, initial),
            (compact, reduced),
            (compact, compressed),
            (single, compressed),
            (single, Envelope::EMPTY),
        ]
        .into_iter()
        .map(|(options, envelope)| Ok((options, Self { options, ..*self }.reservation(envelope)?)))
        .collect::<Result<Vec<_>>>()?;
        let floor = candidates
            .last()
            .unwrap()
            .1
            .estimate
            .request(self.output, 0)?;
        if floor.memory_bytes > self.capacity {
            return Err(memory_refused());
        }
        let full = candidates[0].1.estimate.memory_bytes;
        let queued = full - self.estimate(initial, 1, None)?.memory_bytes;
        // Leave room for a larger record when a live claim reduces headroom.
        let growth = (0..2)
            .map(|mate| self.limit.record[mate].saturating_sub(initial.record[mate]))
            .max()
            .unwrap_or_default()
            .saturating_mul(resources::BATCH_BYTES_PER_INPUT_BYTE);
        let selected = Cell::new(0);
        let choose_memory = |available: u64| {
            let prefer_compact = queued > 0
                && full <= self.capacity
                && (self.capacity - full < queued
                    || (available < self.capacity
                        && available.saturating_sub(full) < queued.saturating_add(growth)));
            let fit = |index: &usize| candidates[*index].1.estimate.memory_bytes <= available;
            // Try the full compact envelope only when starting in compact mode.
            let first = if prefer_compact {
                (2..candidates.len()).find(fit)
            } else {
                [0, 1].into_iter().chain(3..candidates.len()).find(fit)
            };
            let index = first.unwrap_or(candidates.len() - 1);
            selected.set(index);
            candidates[index].1.estimate.memory_bytes
        };
        let guard = context.reserve_for_capacity("engine", floor, fence, &choose_memory)?;
        let (options, reservation) = candidates.swap_remove(selected.get());
        self.options = options;
        Ok((reservation, guard))
    }

    fn require(
        &self,
        envelope: Envelope,
        context: &ExecutionResources,
        fence: &Fence<'_>,
    ) -> Result<(Reservation, ResourceReservation)> {
        let reservation = self.reservation(envelope)?;
        if reservation.estimate.memory_bytes > self.capacity {
            return Err(memory_refused());
        }
        let guard = context.reserve(
            "engine",
            reservation.estimate.request(self.output, 0)?,
            fence,
        )?;
        Ok((reservation, guard))
    }

    fn resize(
        &self,
        current: &mut Reservation,
        next: Envelope,
        disk: &Mutex<disk::Disk>,
        wait: Option<(Duration, &Fence<'_>)>,
    ) -> Result<bool> {
        let estimate = self.estimate(next, current.batches, None)?;
        if estimate.memory_bytes > self.capacity
            || !disk
                .lock()
                .expect("preprocessing disk allowance lock")
                .resize(&estimate, wait)?
        {
            return Ok(false);
        }
        current.envelope = next;
        current.estimate = estimate;
        Ok(true)
    }

    fn release_memory(
        &self,
        current: &mut Reservation,
        next: Envelope,
        paused_mate: Option<usize>,
        disk: &Mutex<disk::Disk>,
        fence: &Fence<'_>,
    ) -> Result<bool> {
        let estimate = self.estimate(next, current.batches, paused_mate)?;
        if estimate.memory_bytes >= current.estimate.memory_bytes {
            return Ok(false);
        }
        fence.check_now()?;
        if !disk
            .lock()
            .expect("preprocessing disk allowance lock")
            .release_memory(estimate.memory_bytes)?
        {
            return Ok(false);
        }
        current.envelope = next;
        current.estimate = estimate;
        Ok(true)
    }

    fn release_scratch(
        &self,
        current: &mut Reservation,
        mate: usize,
        disk: &Mutex<disk::Disk>,
        fence: &Fence<'_>,
    ) -> Result<()> {
        let mut next = current.envelope;
        if let Some(retained) = reduced_scratch(
            next.scratch[mate],
            next.sequence[mate],
            current.last_release[mate],
        ) {
            // The decoder discarded its refill. Keep the full engine batch
            // allowance, plus the decoder's retained sequence and quality.
            next.scratch[mate] = retained;
            if self.release_memory(current, next, None, disk, fence)? {
                current.last_release[mate] = Some(Instant::now());
            }
        }
        Ok(())
    }

    fn grow(
        &self,
        current: &mut Reservation,
        mate: usize,
        observed: Envelope,
        disk: &Mutex<disk::Disk>,
    ) -> Result<Option<Envelope>> {
        if observed.scratch[mate].max(observed.record[mate]) > self.limit.record[mate] {
            return Err(GrowthRefused.into());
        }
        let previous = current.envelope;
        let needed = Envelope {
            normalized: observed.normalized.max(previous.normalized),
            mate_bytes: std::array::from_fn(|m| observed.mate_bytes[m].max(previous.mate_bytes[m])),
            fragments: observed.fragments.max(previous.fragments),
            record: std::array::from_fn(|index| observed.record[index].max(previous.record[index])),
            scratch: std::array::from_fn(|index| {
                observed.scratch[index].max(previous.scratch[index])
            }),
            min_record: std::array::from_fn(|mate| {
                observed.min_record[mate].min(previous.min_record[mate])
            }),
            sequence: std::array::from_fn(|index| {
                observed.sequence[index].max(previous.sequence[index])
            }),
        };
        let mut next = Envelope {
            normalized: grow_bound(
                previous.normalized,
                needed.normalized,
                self.limit.normalized,
            ),
            mate_bytes: std::array::from_fn(|m| {
                grow_bound(
                    previous.mate_bytes[m],
                    needed.mate_bytes[m],
                    self.limit.mate_bytes[m],
                )
            }),
            fragments: grow_bound(previous.fragments, needed.fragments, self.limit.fragments),
            ..needed
        };
        next.sequence[mate] = grow_bound(
            previous.sequence[mate],
            needed.sequence[mate],
            self.limit.sequence[mate],
        );
        next.record[mate] = grow_bound(
            previous.record[mate],
            needed.record[mate],
            self.limit.record[mate],
        );
        next.scratch[mate] = grow_bound(
            previous.scratch[mate],
            needed.scratch[mate],
            self.limit.record[mate],
        );
        if self.resize(current, next, disk, None)?
            || (next != needed && self.resize(current, needed, disk, None)?)
        {
            return Ok(None);
        }
        // The producer has one thread for both mates. Every forwarded
        // record and each live partial record are covered by these bounds.
        // Charge for records that exist, even if long descriptions make the
        // prefix look large enough to contain thousands of short records.
        let prefix = Envelope {
            min_record: needed.min_record,
            ..observed
        };
        if prefix != needed && self.resize(current, prefix, disk, None)? {
            return Ok(None);
        }
        Ok(Some(prefix))
    }
}

pub(super) fn process(
    sources: &FastqInputs,
    outputs: (&Path, Option<&Path>),
    options: NativeProcessOptions,
    admission: &ExecutionResources,
    resident_bytes: u64,
    fence: &Fence<'_>,
) -> Result<Processed> {
    let mut plan = Plan::new(sources, outputs.0, options, admission.limits().memory_bytes);
    plan.resident_bytes = resident_bytes;
    let startup = plan.admit_initial(admission, fence)?;
    let observed = match attempt(&plan, outputs, startup, admission.timeout(), fence)? {
        ControlFlow::Continue(processed) => return Ok(processed),
        ControlFlow::Break(observed) => observed,
    };
    // Reserve the observed prefix before reopening either mate. The second
    // attempt sizes later records as it validates and trims them.
    plan.options = compact(plan.options);
    plan.options.max_in_flight_batches = 1;
    let admitted = sources.recheck_on_failure(plan.require(observed, admission, fence), fence)?;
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
) -> Result<ControlFlow<Envelope, Processed>> {
    let staged = StagedReads::new(outputs, guard, &reserved.estimate, timeout)?;
    let window = NativeBatchWindow::new(reserved.batches);
    // Fasterp reads both mates on the same producer. The lock also lets
    // that producer hand its final reservation back to the caller.
    let state = Mutex::new((reserved, Envelope::EMPTY));
    let grow = |mate: usize,
                normalized: u64,
                record: u64,
                scratch: [u64; 2],
                progress: Option<&FastqSummary>|
     -> Result<()> {
        let (current, observed) = &mut *state.lock().expect("preprocessing reservation lock");
        observed.normalized = normalized;
        observed.scratch = scratch;
        if let Some(progress) = progress {
            observed.record[mate] = observed.record[mate].max(record);
            observed.min_record[mate] = progress.min_record_bytes;
            observed.fragments = observed.fragments.max(progress.fragments);
            observed.mate_bytes[mate] = progress.normalized_per_mate()[mate];
            observed.sequence[mate] = progress.max_sequence_bytes as u64;
        }
        let admitted = current.envelope;
        if normalized > admitted.normalized
            || observed.mate_bytes[mate] > admitted.mate_bytes[mate]
            || observed.fragments > admitted.fragments
            || observed.record[mate] > admitted.record[mate]
            || scratch[mate] > admitted.scratch[mate]
            || observed.min_record[mate] < admitted.min_record[mate]
            || observed.sequence[mate] > admitted.sequence[mate]
        {
            fence.check_now()?;
            let mut waiting = plan.grow(current, mate, *observed, &staged.disk)?;
            if waiting.is_some() && plan.options.threads > 1 && current.batches > 1 {
                // Drain older batches before admitting this larger record.
                window.drain_to_one(|| fence.check_now())?;
                current.batches = 1;
                waiting = plan.grow(current, mate, *observed, &staged.disk)?;
            }
            if let Some(prefix) = waiting {
                // Both sets of bounds cover records already in fasterp.
                // Return speculative input volume while keeping the admitted
                // record shape and retained decoder buffers.
                let retained = Envelope {
                    normalized: admitted.normalized.min(prefix.normalized),
                    mate_bytes: std::array::from_fn(|mate| {
                        admitted.mate_bytes[mate].min(prefix.mate_bytes[mate])
                    }),
                    fragments: admitted.fragments.min(prefix.fragments),
                    scratch: std::array::from_fn(|mate| {
                        admitted.scratch[mate].min(prefix.scratch[mate])
                    }),
                    ..admitted
                };
                plan.release_memory(current, retained, Some(mate), &staged.disk, fence)?;
                if !plan.resize(current, prefix, &staged.disk, Some((timeout, fence)))? {
                    return Err(GrowthRefused.into());
                }
            }
        }
        Ok(())
    };
    let release = |mate, _sequence_bytes| {
        let (current, _) = &mut *state.lock().expect("preprocessing reservation lock");
        plan.release_scratch(current, mate, &staged.disk, fence)?;
        Ok(None)
    };
    let budget = DecodeBudget::new(Some(plan.wire_limit))
        .with_admission(&grow)
        .with_scratch_release(&release);
    let result = staged.process(
        plan.sources,
        plan.bounds(plan.limit),
        plan.options,
        &budget,
        &window,
        fence,
    )?;
    let (reservation, prefix) = state.into_inner().expect("preprocessing reservation lock");
    let Some((result, observed)) = result else {
        return Ok(ControlFlow::Break(prefix));
    };
    Ok(ControlFlow::Continue(Processed {
        result,
        observed,
        estimate: reservation.estimate,
        processing: staged.into_reservation()?,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        fastq::{FastqLimits, fixture_mates, gzip_fixture},
        test_resources,
    };
    use rnaa_storage::resources::{Admission, PoolLimits, ResourceRequest};

    fn context(dir: &Path, cpu_threads: u64) -> Result<ExecutionResources> {
        ExecutionResources::open(
            &test_resources::config(dir, cpu_threads, 256, 1),
            test_resources::owner(dir, "preprocess", "fixture", None),
        )
    }

    #[test]
    fn paired_reader_grows_memory_with_existing_disk_credit() -> Result<()> {
        const MIB: usize = 1024 * 1024;
        let root = tempfile::tempdir()?;
        let dir = root.path();
        let resources = context(dir, 2)?;
        let fence = Fence::never();
        let read = format!("@read\n{}\n+\n{}\n", "ACGT".repeat(25), "I".repeat(100));
        let description = format!("@read {}", "x".repeat(2 * MIB));
        let first = gzip_fixture(read.replacen("@read", &description, 1) + &read.repeat(7))?;
        let second = gzip_fixture(read.repeat(8))?;
        let (layout, files) = fixture_mates(dir, "fastq.gz", &[first, second])?;
        let sources = FastqInputs::capture(
            layout,
            &files,
            FastqLimits {
                max_line_bytes: 4 * MIB,
                max_decoded_bytes: None,
            },
            &fence,
        )?;
        let opts = NativeProcessOptions::for_threads(2);
        let control = (dir.join("control.1.gz"), dir.join("control.2.gz"));
        let expected = process(
            &sources,
            (&control.0, Some(&control.1)),
            opts,
            &resources,
            0,
            &fence,
        )?;
        let expected_summary = serde_json::to_value(&expected.observed)?;
        let expected_report = expected.result.json_report.clone();
        drop(expected);

        let output = (dir.join("pressured.1.gz"), dir.join("pressured.2.gz"));
        let mut plan = Plan::new(&sources, &output.0, opts, resources.limits().memory_bytes);
        let initial = plan.admit_initial(&resources, &fence)?;
        let id = initial.1.snapshot().reservation_id.clone();
        let disk_credit = initial.1.snapshot().requested.disk_bytes()?;
        let initial_memory = initial.0.estimate.memory_bytes;
        let peer = resources.pool().reserve(
            PoolLimits {
                disk_headroom_bytes: u64::MAX,
                ..resources.limits()
            },
            test_resources::owner(dir, "disk-peer", "fixture", None),
            ResourceRequest::compute(0, 1),
            Duration::ZERO,
            &fence,
        )?;
        let held = Mutex::new(Some(peer));
        let release_after_growth = || -> Result<()> {
            let mut held = held.lock().unwrap();
            if held.is_some()
                && let Some(row) =
                    resources
                        .pool()
                        .snapshot()?
                        .reservations
                        .into_iter()
                        .find(|row| {
                            row.reservation_id == id
                                && row.requested.memory_bytes > initial_memory + MIB as u64
                        })
            {
                assert_eq!(row.requested.disk_bytes()?, disk_credit);
                held.take().unwrap().release()?;
            }
            Ok(())
        };
        let ControlFlow::Continue(processed) = attempt(
            &plan,
            (&output.0, Some(&output.1)),
            initial,
            Duration::from_secs(2),
            &Fence::unthrottled(&release_after_growth),
        )?
        else {
            anyhow::bail!("preprocessing reopened the input after a disk-only shortage");
        };
        assert!(held.into_inner().unwrap().is_none());
        assert_eq!(serde_json::to_value(&processed.observed)?, expected_summary);
        assert_eq!(processed.result.json_report, expected_report);
        assert_eq!(fs::read(output.0)?, fs::read(control.0)?);
        assert_eq!(fs::read(output.1)?, fs::read(control.1)?);
        Ok(())
    }

    #[test]
    fn preprocessing_returns_consumed_scratch_while_trimming_remains_active() -> Result<()> {
        const MIB: u64 = 1024 * 1024;
        let root = tempfile::tempdir()?;
        let dir = root.path();
        let short = format!("@read\n{}\n+\n{}\n", "ACGT".repeat(25), "I".repeat(100));
        let reads = short.replacen(
            "@read",
            &format!("@read {}", "x".repeat(2 * MIB as usize)),
            1,
        ) + &short.repeat(63);
        let (layout, files) = fixture_mates(dir, "fastq", &[reads])?;
        let sources = FastqInputs::capture(
            layout,
            &files,
            FastqLimits {
                max_line_bytes: 3 * MIB as usize,
                max_decoded_bytes: None,
            },
            &Fence::never(),
        )?;
        let resources = context(dir, 2)?;
        let state = Mutex::new((0_u64, None));
        let probe = || {
            let (peak, peer) = &mut *state.lock().unwrap();
            if peer.is_none()
                && let Some(engine) = resources
                    .pool()
                    .snapshot()?
                    .reservations
                    .into_iter()
                    .find(|claim| claim.owner.stage == "preprocess.engine")
            {
                let current = engine.requested.memory_bytes;
                *peak = (*peak).max(current);
                if *peak - current >= 4 * MIB {
                    // This claim could not fit while the decoder held its
                    // large refill, and remains active through the last read.
                    let bytes = resources.limits().memory_bytes - *peak + 4 * MIB;
                    let Admission::Granted(guard) =
                        resources.try_reserve("peer", ResourceRequest::compute(0, bytes))?
                    else {
                        anyhow::bail!("the competing claim needs the released decoder memory");
                    };
                    *peer = Some(guard);
                }
            }
            Ok(())
        };
        let result = process(
            &sources,
            (&dir.join("trimmed.fastq.gz"), None),
            NativeProcessOptions::for_threads(1),
            &resources,
            0,
            &Fence::unthrottled(&probe),
        )?;
        assert_eq!(result.observed.fragments, 64);
        assert!(result.observed.max_record_bytes >= 2 * MIB);
        assert!(state.into_inner().unwrap().1.is_some());
        Ok(())
    }

    #[test]
    fn preprocessing_keeps_original_readers_through_memory_and_cpu_contention() -> Result<()> {
        const MIB: u64 = 1024 * 1024;
        let root = tempfile::tempdir()?;
        let dir = root.path();
        let fence = Fence::never();
        let mut random = 17_u32;
        let mut reads = |long_description_at| -> Result<Vec<u8>> {
            use std::fmt::Write;
            let mut fastq = String::new();
            let quality = "I".repeat(100);
            for record in 0..12_000 {
                write!(fastq, "@read{record}")?;
                if long_description_at == Some(record) {
                    write!(fastq, " {}", "x".repeat(4 * MIB as usize))?;
                }
                fastq.push('\n');
                for _ in 0..100 {
                    random ^= random << 13;
                    random ^= random >> 17;
                    random ^= random << 5;
                    fastq.push(b"ACGT"[(random & 3) as usize] as char);
                }
                writeln!(fastq, "\n+\n{quality}")?;
            }
            gzip_fixture(fastq)
        };
        let first = reads(Some(11_999))?;
        let second = reads(None)?;
        let (layout, files) = fixture_mates(dir, "fastq.gz", &[&first, &second])?;
        let sources = FastqInputs::capture(
            layout,
            &files,
            FastqLimits {
                max_line_bytes: 6 * MIB as usize,
                max_decoded_bytes: None,
            },
            &fence,
        )?;
        // At 86 MiB the paused refill must also return its temporary copy allowance.
        for (threads, available, release) in [
            (1, 86, Some(2)),
            (1, 102, Some(10)),
            (2, 98, Some(2)),
            (1, 86, None),
            (2, 98, None),
        ] {
            let work = tempfile::tempdir_in(dir)?;
            assert_growth_continues(
                &sources,
                work.path(),
                threads,
                available * MIB,
                release.map(|mib| mib * MIB),
            )
            .with_context(|| {
                format!("{threads} threads with {available} MiB free, release {release:?}")
            })?;
        }
        for (threads, available) in [(2, 110), (4, 114)] {
            let work = tempfile::tempdir_in(dir)?;
            assert_growth_fits_with_peer(&sources, work.path(), threads, available * MIB)
                .with_context(|| {
                    format!("{threads} threads with {available} MiB free throughout")
                })?;
        }
        // An early long record leaves most of the initial batch-volume
        // allowance unused. Returning the decoder copy alone is too small.
        let early = tempfile::tempdir_in(dir)?;
        let (layout, files) =
            fixture_mates(early.path(), "fastq.gz", &[&reads(Some(3))?, &second])?;
        let sources = FastqInputs::capture(layout, &files, sources.limits, &fence)?;
        assert_growth_continues(&sources, early.path(), 2, 96 * MIB, Some(5 * MIB + MIB / 3))
            .context("growth must return unused batch volume near the start of the library")?;
        Ok(())
    }

    fn assert_growth_fits_with_peer(
        sources: &FastqInputs,
        dir: &Path,
        threads: usize,
        available: u64,
    ) -> Result<()> {
        let resources = context(dir, threads as u64)?;
        let capacity = resources.limits().memory_bytes;
        let fence = Fence::never();
        let peer = resources.reserve(
            "peer",
            ResourceRequest::compute(0, capacity - available),
            &fence,
        )?;
        let outputs = (dir.join("trimmed.R1.gz"), dir.join("trimmed.R2.gz"));
        let mut plan = Plan::new(
            sources,
            &outputs.0,
            NativeProcessOptions::for_threads(threads),
            capacity,
        );
        let initial = plan.admit_initial(&resources, &fence)?;
        assert_eq!(plan.options.batch_bytes, COMPACT_BATCH_BYTES);
        let result = attempt(
            &plan,
            (&outputs.0, Some(&outputs.1)),
            initial,
            resources.timeout(),
            &fence,
        )?;
        let ControlFlow::Continue(processed) = result else {
            anyhow::bail!("preprocessing required a retry while the peer held memory");
        };
        assert_eq!(processed.observed.fragments, 12_000);
        assert!(processed.processing.snapshot().requested.memory_bytes <= available);
        peer.release()?;
        Ok(())
    }

    fn assert_growth_continues(
        sources: &FastqInputs,
        dir: &Path,
        threads: usize,
        available: u64,
        release: Option<u64>,
    ) -> Result<()> {
        let resources = context(dir, 2)?;
        let capacity = resources.limits().memory_bytes;
        let outputs = (dir.join("trimmed.R1.gz"), dir.join("trimmed.R2.gz"));
        let mut plan = Plan::new(
            sources,
            &outputs.0,
            NativeProcessOptions::for_threads(threads),
            capacity,
        );
        let fence = Fence::never();
        let peer = resources.reserve(
            "peer",
            ResourceRequest::compute(0, capacity - available),
            &fence,
        )?;
        let initial = plan.admit_initial(&resources, &fence)?;
        assert!(threads == 1 || initial.0.batches > 1);
        let id = initial.1.snapshot().reservation_id.clone();
        let live = Mutex::new((0_u64, Some(peer), false));
        let probe = || {
            let (peak, peer, acquired_cpu) = &mut *live.lock().unwrap();
            if let Some(held) = peer
                && let Some(engine) = resources
                    .pool()
                    .snapshot()?
                    .reservations
                    .into_iter()
                    .find(|claim| claim.reservation_id == id)
            {
                let current = engine.requested.memory_bytes;
                *peak = (*peak).max(current);
                if release.is_some_and(|bytes| *peak - current >= bytes) || *acquired_cpu {
                    drop(peer.take());
                } else if release.is_none()
                    && engine.requested.cpu_threads == u64::from(threads > 1)
                {
                    // Force the reader to wait for CPU as well as memory before resuming.
                    let request = ResourceRequest::compute(
                        resources.limits().cpu_threads - engine.requested.cpu_threads,
                        held.snapshot().requested.memory_bytes,
                    );
                    assert!(held.try_resize(request)?.is_none());
                    *acquired_cpu = true;
                }
            }
            Ok(())
        };
        let result = attempt(
            &plan,
            (&outputs.0, Some(&outputs.1)),
            initial,
            resources.timeout(),
            &Fence::with_interval(&probe, Duration::from_millis(10)),
        )?;
        let ControlFlow::Continue(processed) = result else {
            anyhow::bail!("preprocessing could not finish with the original readers");
        };
        assert_eq!(processed.observed.fragments, 12_000);
        if threads > 1 {
            let report: serde_json::Value = serde_json::from_str(&processed.result.json_report)?;
            assert_eq!(report["execution"]["batch_window"]["final_limit"], 1);
        }
        assert_eq!(
            processed.processing.snapshot().requested.memory_bytes,
            processed.estimate.memory_bytes,
        );
        assert_eq!(
            processed.processing.snapshot().requested.cpu_threads,
            threads as u64
        );
        let (_, peer, acquired_cpu) = live.into_inner().unwrap();
        assert!(peer.is_none());
        assert_eq!(acquired_cpu, release.is_none());
        Ok(())
    }

    #[test]
    fn preprocessing_starts_with_one_batch_while_a_wider_claim_is_blocked() -> Result<()> {
        let root = tempfile::tempdir()?;
        let dir = root.path();
        let fence = Fence::never();
        let reads =
            format!("@read\n{}\n+\n{}\n", "ACGT".repeat(25), "I".repeat(100)).repeat(12_000);
        let (layout, files) = fixture_mates(dir, "fastq", &[&reads; 2])?;
        let sources = FastqInputs::fixture(layout, &files)?;
        let resources = context(dir, 2)?;
        let capacity = resources.limits().memory_bytes;
        let options = NativeProcessOptions::for_threads(2);
        let first = dir.join("R1.gz");
        let second = dir.join("R2.gz");
        let mut plan = Plan::new(&sources, &first, options, capacity);
        plan.options = compact(plan.options);
        let encoded = sources.encoded_bytes();
        let mut envelope = plan.initial_envelope(encoded);
        envelope.normalized = envelope.normalized.min(encoded);
        let wide = plan
            .estimate(envelope, options.max_in_flight_batches, None)?
            .memory_bytes;
        let narrow = plan.estimate(envelope, 1, None)?.memory_bytes;
        assert!(narrow < wide && wide < capacity);
        let available = narrow + (wide - narrow) / 2;
        let blocker = resources.reserve(
            "peer",
            ResourceRequest::compute(0, capacity - available),
            &fence,
        )?;
        let run = |r1: &Path, r2: &Path| {
            process(&sources, (r1, Some(r2)), options, &resources, 0, &fence)
        };
        let constrained = run(&first, &second)?;
        assert_eq!(constrained.observed.fragments, 12_000);
        assert!(constrained.processing.snapshot().requested.memory_bytes <= available);
        drop(blocker);
        drop(constrained.processing);

        let control = (dir.join("control-R1.gz"), dir.join("control-R2.gz"));
        let roomy = run(&control.0, &control.1)?;
        for (narrow, wide) in [(first, control.0), (second, control.1)] {
            assert_eq!(fs::read(narrow)?, fs::read(wide)?);
        }
        let qc = |result: &fasterp::NativeProcessResult| -> Result<Value> {
            let mut report: Map<String, Value> = serde_json::from_str(&result.json_report)?;
            report.remove("execution");
            Ok(Value::Object(report))
        };
        assert_eq!(qc(&constrained.result)?, qc(&roomy.result)?);
        Ok(())
    }
}
