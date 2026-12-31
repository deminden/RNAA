//! Decoded request bounds for one mapping/EM invocation plus its shared graph.
use super::QuantIndexPlan;
use crate::fastq::{
    FastqInputs, MAX_FRAGMENTS, PACKED_SEQUENCE_PREALLOCATION, StreamingBounds,
    mapper_batch_records, packed_sequence_capacity,
};
use anyhow::{Context, Result, bail};
use kallistors::pseudoalign::{MatchCacheAllocation, MatchCacheSize};
use rnaa_storage::{
    error::Condition,
    resources::{PoolLimits, ResourceRequest},
};
use std::path::Path;
/// A match cache that runs get also when memory is short.
const SMALL_CACHE_BYTES: usize = 64 * 1024 * 1024;
const MIB: u128 = 1024 * 1024;
/// Whole mebibytes, the unit of `resources.memory_mb`, rounded up.
fn megabytes(bytes: u128) -> u128 {
    bytes.div_ceil(MIB)
}
const RESTORED_CACHE_BYTES: u128 = 8 * MIB;
pub(super) const MAX_PACKED_SEQUENCE_BYTES: u64 = u32::MAX as u64;

#[derive(Clone, Debug, serde::Serialize)]
pub(super) struct QuantResources {
    pub model: &'static str,
    pub index_loading_bytes: u64,
    pub index_loading_reservation_bytes: u64,
    pub index_resident_bytes: u64,
    pub run_memory_bytes: u64,
    pub match_cache_bytes: u64,
    pub runtime_cache_bytes: u64,
    pub annotation_pair_cache_bytes: u64,
    pub fragments_upper: u64,
    pub ec_classes_upper: u64,
    pub ec_members_upper: u64,
    /// Classes this depth is expected to reach at most, from measurements.
    pub ec_classes_expected: u64,
    /// Memory of the index and one run if every possible class occurred.
    pub worst_case_bytes: u64,
    /// The largest single part of the run's estimate.
    pub largest_term: MemoryTerm,
    pub staging_bytes: u64,
    pub output_bytes: u64,
    pub threads: usize,
}
#[derive(Clone, Copy, Debug, serde::Serialize)]
pub(super) struct MemoryTerm {
    pub name: &'static str,
    pub bytes: u64,
}

/// Equivalence classes that a library of this size is expected to stay below.
///
/// New classes become rare with depth. Against all 670,670 GENCODE v50
/// transcripts, four human libraries reached 0.10-0.19 million classes at
/// 1 million pairs, 0.6-0.7 million at 16 million and 0.8 million at 36
/// million. This is 2-3 times as many. Beyond that depth hardly any are new:
/// counting 93 million pairs took less than 0.2 GB above the loaded index.
fn expected_classes(fragments: u64) -> u64 {
    fragments.min((400.0 * (fragments.min(36_000_000) as f64).sqrt()) as u64)
}

/// Memory for that many classes. The same measurements used about 340 bytes
/// for each class, with its 23 members on average, from counting through EM.
fn expected_class_bytes(classes: u64, workers: u128, cardinality: u64) -> u128 {
    u128::from(classes) * (512 + workers * 32 + 16 * u128::from(cardinality.min(32)))
}

fn subset_bound(targets: u64, card: u64, fragments: u64) -> u64 {
    let (mut choose, mut sum) = (1_u128, 0_u128);
    for k in 1..=targets.min(card) {
        choose = choose * u128::from(targets - k + 1) / u128::from(k);
        sum += choose;
        if sum >= u128::from(fragments) {
            return fragments;
        }
    }
    sum as u64
}

/// The engine's tables of reads and list pairs it has met, up to 224 MiB.
const REPEATED_READS_BYTES: u128 = 224 * MIB;

/// Whether a run is large enough for repeated reads to repay those tables.
/// They save time only and do not change what is counted.
pub(super) fn reuses_repeated_reads(inputs: &FastqInputs) -> bool {
    inputs.encoded_bytes() >= 64 * 1024 * 1024
}

pub(super) fn paired_record_trace(paired: bool, threads: usize) -> bool {
    paired && threads <= 1 && std::env::var_os("KALLISTORS_PAIRED_FINAL_TRACE").is_some()
}

fn packed_memory(
    paired: bool,
    bounds: StreamingBounds,
    threads: usize,
    decoded_bytes: [u64; 2],
) -> Result<u128> {
    let mates = if paired { 2 } else { 1 };
    let batch = u128::from(mapper_batch_records(paired));
    let fragments = u128::from(bounds.max_fragments);
    // The parser preallocates these bytes. Include the temporary newline
    // appended by its slow path before the sequence is trimmed.
    let initial = batch * u128::from(PACKED_SEQUENCE_PREALLOCATION);
    let library_batches = fragments.div_ceil(batch);
    let mut batch_bytes = 0;
    let mut library_bytes = 0;
    let mut largest_reallocation = 0;
    for (mate, decoded) in decoded_bytes.into_iter().take(mates).enumerate() {
        let sequence = bounds.max_mate_sequence_bytes[mate] as u128;
        let span = fragments.min(batch) * sequence;
        // A packed base also has a quality byte in the decoded stream.
        let span = span
            .min(u128::from(bounds.max_mate_packed_bytes[mate]))
            .min(u128::from(
                bounds.decoded_bytes[mate].map_or(u64::MAX, |bytes| bytes / 2),
            ));
        if span > u128::from(MAX_PACKED_SEQUENCE_BYTES) {
            bail!(
                "quant FASTQ batch exceeds the engine's 32-bit sequence span; shorter read batches require engine support"
            );
        }
        let growth = bounds.max_mate_packed_growth_bytes[mate].map_or(u128::MAX, u128::from);
        let storage = packed_sequence_capacity(initial, span, sequence >= initial);
        let storage = initial + (storage - initial).min(growth);
        if storage > initial {
            largest_reallocation = largest_reallocation.max(storage / 2);
        }
        let records_bytes = batch * 32;
        batch_bytes += storage + records_bytes;
        // An enlarged arena must hold at least `initial` sequence bytes,
        // even if the temporary LF triggered its growth. Across disjoint
        // batches each of those bytes has a corresponding quality byte.
        let enlarged = library_batches.min(u128::from(decoded) / (2 * initial));
        let empty_batch = initial + records_bytes;
        // All nonempty batches cover disjoint records, including the one
        // being filled. The producer can also allocate an empty EOF batch
        // or briefly hold the old sequence arena during a reallocation.
        // Vec grows by at least a factor of two and the record list is fixed.
        library_bytes += library_batches * empty_batch
            + (enlarged * (storage - initial)).min(growth)
            + empty_batch.max(storage / 2);
    }
    if threads <= 1 {
        // The diagnostics path uses full records rather than packed sequences
        // and keeps its previous allowance.
        if paired_record_trace(paired, threads) {
            return Ok(2 * batch_bytes);
        }
        // Serial counting finishes the batch (or pair of batches) before
        // reading the next one. Only one sequence arena can reallocate.
        return Ok(batch_bytes + largest_reallocation);
    }
    let workers = threads as u128;
    if !paired {
        return Ok(((workers + 5) * batch_bytes).min(library_bytes));
    }

    const SAMPLING_BYTES: u128 = 8 * MIB;
    // Each mate reaches the mapper only after its own length lower bound is
    // checked. A short read on one side does not shorten both sides of a pair.
    let min_pair_bytes = bounds
        .min_mate_sequence_bytes
        .map(|length| length.max(1) as u128 + 1)
        .into_iter()
        .sum::<u128>();
    let records = fragments.min(SAMPLING_BYTES.div_ceil(min_pair_bytes));
    let max_batches = (records.div_ceil(batch) + 1).min(library_batches);
    // A job holds a contiguous read interval. Charge two boundary batches in
    // full, and bound growth of interior batches by the combined 8 MiB window.
    let interior =
        (records / batch) * (mates as u128 * (initial + batch * 32)) + 2 * SAMPLING_BYTES;
    let job = (max_batches * batch_bytes).min(2 * batch_bytes + interior);
    // In addition to active worker jobs, the dispatcher retains one pending
    // window. Further jobs built from its current pair share those buffers.
    // Extra batches cover that pair, the queues and producer reallocations.
    Ok(((workers + 5) * max_batches * batch_bytes)
        .min((workers + 1) * job + 5 * batch_bytes)
        .min(library_bytes))
}

fn allow_packed_growth(
    mut bounds: StreamingBounds,
    ceiling: StreamingBounds,
    batch_records: u64,
) -> StreamingBounds {
    // Charge space for two packed buffer doublings before competing streams
    // start. Cover one batch beyond the fragment estimate from encoded bytes.
    bounds.max_fragments = bounds
        .max_fragments
        .saturating_add(batch_records)
        .min(ceiling.max_fragments);
    for mate in 0..2 {
        let sequence = ceiling.max_mate_sequence_bytes[mate]
            .min((4 * PACKED_SEQUENCE_PREALLOCATION - 1) as usize);
        bounds.max_mate_sequence_bytes[mate] = sequence;
        bounds.max_mate_packed_bytes[mate] =
            (batch_records * sequence as u64).min(ceiling.max_mate_packed_bytes[mate]);
        bounds.max_mate_packed_growth_bytes[mate] = None;
    }
    bounds
}

fn input_bounds(input: &FastqInputs, batch_records: u64) -> (StreamingBounds, StreamingBounds) {
    let paired = input.paired();
    let decoded = input.mate_decoded_bytes_upper();
    let record = input.mate_record_bytes_upper();
    let max_sequence = record.map(|bytes| {
        usize::try_from(bytes / 2)
            .unwrap_or(usize::MAX)
            .min(input.limits.max_line_bytes)
            .max(1)
    });
    let ceiling = StreamingBounds {
        min_mate_sequence_bytes: [1; 2],
        max_mate_sequence_bytes: max_sequence,
        max_fragments: input.fragments_upper().clamp(1, MAX_FRAGMENTS),
        decoded_bytes: decoded.map(Some),
        max_mate_record_bytes: record,
        max_mate_packed_bytes: decoded.map(|bytes| (bytes / 2).min(MAX_PACKED_SEQUENCE_BYTES)),
        max_mate_packed_growth_bytes: [None; 2],
    };
    // Start near the encoded-size estimate, with space for one usual batch.
    let fragments = input.encoded_bytes().div_ceil(128).max(batch_records);
    let typical = StreamingBounds::typical(paired, fragments);
    let max_sequence =
        std::array::from_fn(|mate| typical.max_mate_sequence_bytes[mate].min(max_sequence[mate]));
    let packed = max_sequence.map(|length| batch_records * length as u64);
    let usual = StreamingBounds {
        // The first shorter read on each mate grows the sampling
        // window before that read enters a mapper batch.
        min_mate_sequence_bytes: if paired {
            max_sequence
        } else {
            typical.min_mate_sequence_bytes
        },
        max_mate_sequence_bytes: max_sequence,
        max_fragments: fragments.min(ceiling.max_fragments),
        max_mate_record_bytes: record.map(|bytes| bytes.min(4096)),
        max_mate_packed_bytes: packed,
        max_mate_packed_growth_bytes: packed
            .map(|span| (span < batch_records * PACKED_SEQUENCE_PREALLOCATION).then_some(0)),
        ..ceiling
    };
    (usual, ceiling)
}

impl QuantResources {
    pub fn for_stream(
        index: &QuantIndexPlan,
        input: &FastqInputs,
        cache: MatchCacheAllocation,
        limits: PoolLimits,
        live_memory: Option<u64>,
    ) -> Result<(Self, StreamingBounds, MatchCacheAllocation)> {
        let threads = cache.workers();
        let capacity = limits.memory_bytes;
        let cpu_slots = (limits.cpu_threads / threads.max(1) as u64).max(1);
        let batch_records = mapper_batch_records(input.paired());
        let (usual, ceiling) = input_bounds(input, batch_records);
        let widened = allow_packed_growth(usual, ceiling, batch_records);
        let estimate_for = |bounds, cache: MatchCacheAllocation| {
            Self::streaming_estimate(index, input, threads, cache.total_bytes() as u64, bounds)
        };
        let fit = |bounds, cache, memory| {
            estimate_for(bounds, cache)
                .map_or(Ok(cache), |estimate| estimate.fit_cache(cache, memory))
        };
        let memory = live_memory.unwrap_or(capacity).min(capacity);
        // A run may turn out to be larger than its first reads say. A large cache only makes
        // it faster, so it does not take the room for that.
        let is_roomy = cache.total_bytes() <= SMALL_CACHE_BYTES
            || estimate_for(widened, cache)
                .is_ok_and(|estimate| estimate.resident_fits(memory / 4 * 3));
        let cache = if is_roomy {
            cache
        } else {
            MatchCacheSize::from_bytes(SMALL_CACHE_BYTES as u64)?.allocation(threads)?
        };
        let fitted = fit(usual, cache, capacity)?;
        let cache = if fitted != cache || cpu_slots == 1 || memory < capacity {
            // Keep room for packed read growth when the cache is constrained
            // or the run is starting beside an existing memory claim.
            let smaller = fit(widened, fitted, memory)?;
            let fit_limit = if cpu_slots > 1 && fitted == cache {
                memory
            } else {
                capacity
            };
            if estimate_for(widened, smaller)
                .is_ok_and(|estimate| estimate.resident_fits(fit_limit))
            {
                smaller
            } else {
                fitted
            }
        } else {
            cache
        };
        let estimate_bounds = |bounds| {
            let estimate = estimate_for(bounds, cache).ok()?;
            estimate
                .resident_fits(capacity)
                .then_some((estimate, bounds, cache))
        };
        let typical = estimate_bounds(usual);
        let startup = typical
            .as_ref()
            .filter(|_| cpu_slots > 1)
            .and_then(|(estimate, _, _)| {
                let slots = |estimate: &Self| {
                    cpu_slots
                        .min((capacity - estimate.index_resident_bytes) / estimate.run_memory_bytes)
                };
                estimate_bounds(widened).filter(|(wider, _, _)| slots(wider) < slots(estimate))
            })
            .or(typical);
        // Preserve the conventional allowance when bounding all possible read lengths
        // would consume more memory and reduce concurrent mapping throughput.
        let initial = estimate_bounds(ceiling)
            .filter(|(estimate, _, _)| {
                startup
                    .as_ref()
                    .is_none_or(|(usual, _, _)| estimate.run_memory_bytes <= usual.run_memory_bytes)
            })
            .or(startup)
            .or_else(|| {
                // Start with one parser batch and its initial sequence buffers.
                let batch = StreamingBounds {
                    max_fragments: batch_records.min(ceiling.max_fragments),
                    ..usual
                };
                estimate_bounds(StreamingBounds {
                    max_mate_packed_bytes: batch
                        .max_mate_packed_bytes
                        .map(|bytes| bytes.min(batch_records * PACKED_SEQUENCE_PREALLOCATION - 1)),
                    ..batch
                })
            });
        if let Some(initial) = initial {
            return Ok(initial);
        }
        // A nominal batch can overstate the requirements for a tiny library.
        // This is the shape of one minimal record per mate, including a
        // missing final newline. Exact sizing cannot lower the resident cost.
        let smallest = StreamingBounds {
            max_mate_sequence_bytes: [1; 2],
            max_fragments: 1,
            max_mate_record_bytes: ceiling.max_mate_record_bytes.map(|bytes| bytes.min(7)),
            max_mate_packed_bytes: [1; 2],
            ..ceiling
        };
        let estimate =
            Self::streaming_estimate(index, input, threads, cache.total_bytes() as u64, smallest)?;
        estimate.check_resident_memory(capacity)?;
        Ok((estimate, smallest, cache))
    }

    fn fit_cache(
        &self,
        configured: MatchCacheAllocation,
        capacity: u64,
    ) -> Result<MatchCacheAllocation> {
        // A smaller lookup table preserves space for streaming records. The
        // scoped mapper still restores its default table on exit.
        let non_cache = self.run_memory_bytes - self.runtime_cache_bytes;
        let available = capacity
            .saturating_sub(self.index_resident_bytes)
            .saturating_sub(non_cache);
        let floor = RESTORED_CACHE_BYTES * configured.workers() as u128;
        let limit = u128::from(available).max(floor);
        if limit >= configured.total_bytes() as u128 {
            return Ok(configured);
        }
        Ok(MatchCacheSize::from_bytes(u64::try_from(limit)?)?.allocation(configured.workers())?)
    }

    pub fn resident_fits(&self, capacity: u64) -> bool {
        self.index_resident_bytes
            .checked_add(self.run_memory_bytes)
            .is_some_and(|bytes| bytes <= capacity)
    }

    pub(super) fn check_resident_memory(&self, capacity: u64) -> Result<()> {
        let required = u128::from(self.index_resident_bytes) + u128::from(self.run_memory_bytes);
        if required > u128::from(capacity) {
            return Err(rnaa_storage::error::needs(Condition::ResourceRefused.with_message(format_args!(
                "quantification needs about {} MB, above the limit of {} MB (resources.memory_mb): {} MB for the index and {} MB for this run, of which {} MB for {}",
                megabytes(required),
                megabytes(capacity.into()),
                megabytes(self.index_resident_bytes.into()),
                megabytes(self.run_memory_bytes.into()),
                megabytes(self.largest_term.bytes.into()),
                self.largest_term.name,
            )), rnaa_storage::error::Need::Resource("memory")));
        }
        Ok(())
    }

    /// Whether real memory must be watched because the bound does not fit.
    pub(super) fn exceeds_in_worst_case(&self, capacity: u64) -> bool {
        self.worst_case_bytes > capacity
    }

    pub(super) fn decoder_record_bytes(inputs: &FastqInputs, bounds: StreamingBounds) -> [u64; 2] {
        let limit = (inputs.limits.max_line_bytes as u64).saturating_mul(4);
        bounds.max_mate_record_bytes.map(|bytes| bytes.min(limit))
    }

    pub(super) fn streaming_estimate(
        index: &QuantIndexPlan,
        inputs: &FastqInputs,
        threads: usize,
        cache_bytes: u64,
        bounds: StreamingBounds,
    ) -> Result<Self> {
        if bounds.max_fragments > MAX_FRAGMENTS {
            bail!("quant run exceeds the engine's 32-bit EC counter limit");
        }
        let workers = threads.max(1) as u128;
        let targets = u128::from(index.transcripts);
        let card = if index.has_shade_names {
            index.transcripts
        } else {
            index.max_ec_cardinality.min(index.transcripts)
        };
        let mut classes = subset_bound(index.transcripts, card, bounds.max_fragments)
            .min(index.intersection_classes_upper());
        if !index.has_shade_names {
            classes = classes.min(
                index
                    .transcripts
                    .saturating_add(index.non_single_subset_classes_upper),
            );
        }
        let mut members = u128::from(classes) * u128::from(card);
        if !index.has_shade_names {
            members = members.min(
                u128::from(index.transcripts) + u128::from(index.non_single_subset_members_upper),
            );
        }
        let sequence = bounds
            .max_mate_sequence_bytes
            .into_iter()
            .max()
            .unwrap_or(1) as u128;
        let paired = inputs.paired();
        let packed = packed_memory(paired, bounds, threads, inputs.mate_decoded_bytes_upper())?;
        // Each input contributes to at most one worker's key list. Pool keys and
        // merged ECs also coexist; EM keeps sparse edge/weight/transpose arrays.
        let worker_classes = (u128::from(classes) * workers).min(u128::from(bounds.max_fragments));
        let every_class = (worker_classes + u128::from(classes) * 3) * 256 + members * 160;
        // The bound multiplies possible classes by the largest one and reaches
        // terabytes for deep human libraries, so reserve what depth implies.
        // `streaming` checks real memory when the bound itself does not fit.
        let ec_classes_expected = expected_classes(bounds.max_fragments).min(classes);
        let ec = every_class.min(expected_class_bytes(ec_classes_expected, workers, card));
        // Small budgets restore the engine's default 8 MiB TLS table on scope
        // exit. Dedicated mapper-thread teardown is part of the guarded lifetime.
        let runtime_cache = u128::from(cache_bytes).max(workers * RESTORED_CACHE_BYTES);
        let pairs = index.annotation_pair_cache_bytes(workers);
        let scratch = sequence * workers * (u128::from(card) * 16 + 128);
        let inventory = u128::from(inputs.witness_json_bytes()) * 8;
        // Mapping owns one coordinator and at most two producer threads in
        // addition to its workers. EM reuses their allowance after they exit.
        // Keep 6 MiB per worker for fixed runtime data and allocator overhead.
        // Packed reads, caches, and EC storage have separate terms.
        let threads_bytes = (workers + u128::from(threads > 1) * (2 + u128::from(paired)))
            * u128::from(super::worker_stack_bytes())
            + workers * 6 * MIB;
        let decoder =
            crate::fastq::normalizer_memory(
                paired,
                Self::decoder_record_bytes(inputs, bounds),
                bounds.max_mate_sequence_bytes,
            ) + crate::fastq::parallel_gzip_memory(paired, threads, super::worker_stack_bytes());
        let mut terms = [
            ("match cache", runtime_cache + pairs),
            (
                "repeated reads",
                if reuses_repeated_reads(inputs) {
                    REPEATED_READS_BYTES
                } else {
                    0
                },
            ),
            ("worker threads", threads_bytes + scratch),
            ("FASTQ decoding", decoder),
            ("reads being mapped", packed),
            ("equivalence classes", ec),
            (
                "transcripts",
                index.run_kmer_filter_bytes(threads)
                    + index.orientation_memory_bytes()
                    + targets * 1024,
            ),
        ];
        // Mapping releases its caches and reads before the classes are written, with a
        // second set of their lists, and before the samples are drawn.
        let classes_expected = u128::from(ec_classes_expected);
        let samples = super::bootstraps::memory_bytes(
            (index.bootstraps, index.keep_bootstraps),
            targets,
            classes_expected,
        );
        let samples = samples.max(classes_expected * 256);
        let released = terms[..4].iter().map(|(_, bytes)| bytes).sum::<u128>();
        terms[4].1 = terms[4].1.max(samples.saturating_sub(released));
        let memory = terms.iter().map(|(_, bytes)| bytes).sum::<u128>();
        let (name, bytes) = terms
            .into_iter()
            .max_by_key(|(_, bytes)| *bytes)
            .expect("memory estimate has terms");
        let largest_term = MemoryTerm {
            name,
            bytes: u64::try_from(bytes).context("quant run memory estimate overflows")?,
        };
        // The canonical writer owns encoded numeric arrays, UTF-8 identifier
        // bytes and offsets alongside the engine result. Names need a separate
        // allowance: one long ID must not hide behind a per-target estimate.
        let memory = memory + inventory + u128::from(index.transcript_name_bytes) * 4;
        // Only the already captured FASTQ inventory sits alongside the loader's
        // estimate. That estimate includes the fixed process allowance.
        let index_loading = u128::from(index.load_memory_bytes(threads)?) + inventory;
        // The index lease outlives every mapper and its output writer. Keep
        // the process allowance there so overlapping runs charge it once.
        let index_resident =
            u128::from(index.resident_estimate_bytes) + super::PROCESS_MEMORY_BYTES;
        // The first run cannot allocate mapping state until loading has ended.
        // Admit the larger phase plus its retained setup, not the sum of both
        // peaks. The run's unused allowance supports the load temporarily.
        let loading_claim = index_loading.max(index_resident + memory) - memory;
        // The classes compress to a few bytes each.
        let output = classes_expected * 64
            + 64 * MIB
            + u128::from(index.transcript_name_bytes) * 12
            + targets * 4096
            + inventory;
        Ok(Self {
            model: "kallistors-streaming-mapping-em-v4",
            index_loading_bytes: u64::try_from(index_loading)
                .context("quant cold index memory estimate overflows")?,
            index_loading_reservation_bytes: u64::try_from(loading_claim)
                .context("quant loading reservation overflows")?,
            index_resident_bytes: u64::try_from(index_resident)
                .context("quant resident index memory estimate overflows")?,
            run_memory_bytes: u64::try_from(memory)
                .context("quant run memory estimate overflows")?,
            match_cache_bytes: cache_bytes,
            runtime_cache_bytes: u64::try_from(runtime_cache)?,
            annotation_pair_cache_bytes: u64::try_from(pairs)?,
            fragments_upper: bounds.max_fragments,
            ec_classes_upper: classes,
            ec_members_upper: u64::try_from(members)
                .context("quant EC member estimate overflows")?,
            ec_classes_expected,
            worst_case_bytes: u64::try_from(index_resident + memory - ec + every_class)
                .unwrap_or(u64::MAX),
            largest_term,
            staging_bytes: 0,
            output_bytes: u64::try_from(output).context("quant output estimate overflows")?,
            threads: threads.max(1),
        })
    }
    pub fn index_request(&self, loading: bool) -> ResourceRequest {
        ResourceRequest::compute(
            0,
            if loading {
                self.index_loading_reservation_bytes
            } else {
                self.index_resident_bytes
            },
        )
    }
    pub fn run_request(&self, output: &Path) -> ResourceRequest {
        ResourceRequest::on_disk(
            self.threads as u64,
            self.run_memory_bytes,
            output.into(),
            self.output_bytes,
        )
    }
}

#[cfg(test)]
mod tests;
