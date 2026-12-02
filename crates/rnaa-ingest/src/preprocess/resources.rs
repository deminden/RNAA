//! Structural payload estimates and capped metadata writes for native defaults.
use crate::fastq::{FastqInputs, FastqSummary};
use anyhow::{Context, Result};
use fasterp::NativeProcessOptions;
use rnaa_storage::{
    Fence, ManifestArtifact,
    error::{Condition, condition},
    resources::{ResourceAdmissionError, ResourceRequest},
};
use std::path::Path;
const MIB: u64 = 1024 * 1024;
const GZIP_EXPANSION_DENOMINATOR: u128 = 4;
pub(super) const MIN_NORMALIZED_RECORD_BYTES: u64 = 8;
pub(super) const BATCH_BYTES_PER_INPUT_BYTE: u64 = 8;
pub(super) const COMPRESSED_OUTPUT_BUFFER_BYTES: usize = 64 * 1024;

#[derive(Debug, serde::Serialize)]
pub(super) struct Estimate {
    pub memory_bytes: u64,
    pub staging_bytes: u64,
    pub read_output_bytes: u64,
    pub metadata_bytes: u64,
    pub native_threads: usize,
    pub model: &'static str,
}
impl Estimate {
    #[cfg(test)]
    pub fn new(
        s: &FastqSummary,
        inputs: &FastqInputs,
        options: NativeProcessOptions,
    ) -> Result<Self> {
        Self::for_stream(
            s,
            inputs,
            options,
            s.normalized_bytes()?,
            [s.min_record_bytes; 2],
            [0, 1].map(|mate| s.max_mate_record(mate)),
            None,
        )
    }

    pub(super) fn for_stream(
        s: &FastqSummary,
        inputs: &FastqInputs,
        options: NativeProcessOptions,
        normalized_limit: u64,
        min_records: [u64; 2],
        decoder_record_bytes: [u64; 2],
        paused_mate: Option<usize>,
    ) -> Result<Self> {
        let mates = if s.paired { 2 } else { 1 };
        let record_bytes = [0, 1].map(|mate| s.max_mate_record(mate).saturating_add(1));
        let sequence_bytes = [s.max_mate_length(0), s.max_mate_length(1)];
        let normalized = s.normalized_per_mate().map(u128::from);
        let total = u128::from(normalized_limit).min(normalized[..mates].iter().sum());
        // CRLF may remove four bytes per record. Use the smaller normalized
        // denominator conservatively; no payload estimate uses compressed size.
        let min_records = min_records
            .map(|bytes| u128::from(bytes.saturating_sub(4).max(MIN_NORMALIZED_RECORD_BYTES)));
        let min_fragment_bytes = min_records[..mates].iter().sum::<u128>();
        let fragments = u128::from(s.fragments);
        let batch_records_limit = options.max_batch_records as u128;
        // A full batch consumes at least the byte target or one minimum-size
        // fragment for every slot in the record limit.
        let bytes_for_record_limit = min_fragment_bytes.saturating_mul(batch_records_limit);
        let min_batch_bytes = (options.batch_bytes as u128).min(bytes_for_record_limit);
        let batches = total.div_ceil(min_batch_bytes).max(1);
        let window = if options.threads > 1 {
            (options.max_in_flight_batches as u128).min(batches)
        } else {
            1
        };
        // The producer starts the final record of a batch below the target
        // byte count. Each mate can cross that target by one record, and a
        // record-limited batch can be smaller still. Serial keeps one record.
        // The first mate to reach the byte target closes a parallel batch.
        // Both mates share its record-count bound, including the final pair.
        let batch_records = if options.threads > 1 {
            let largest_minimum = min_records[..mates].iter().copied().max().unwrap();
            (options.batch_bytes as u128)
                .div_ceil(largest_minimum)
                .min(batch_records_limit)
        } else {
            1
        }
        .min(fragments);
        let mut batch_bytes = 0_u128;
        for (&record, &mate_bytes) in record_bytes[..mates].iter().zip(&normalized) {
            let record = u128::from(record);
            batch_bytes += (batch_records * record)
                .min(options.batch_bytes as u128 + record)
                .min(total.min(mate_bytes));
        }
        // Each in-flight batch owns a different interval of the decoded input.
        // Only the producer's current batch can hold an unmatched first mate.
        let live_bytes = (window * batch_bytes).min(total);
        let partial_pair = s.paired && live_bytes % min_fragment_bytes >= min_records[0];
        let mates = mates as u128;
        let live_records = (mates * (live_bytes / min_fragment_bytes) + u128::from(partial_pair))
            .min(mates * (window * batch_records).min(fragments));
        let payload = if s.paired && options.threads > 1 {
            // Both mates share one output buffer. Oversized records are
            // written from the batch they already occupy.
            let writer_bytes = u128::from(record_bytes[0].max(record_bytes[1]))
                .min(fasterp::NATIVE_PAIRED_OUTPUT_BUFFER_BYTES as u128)
                .max(1024);
            // Include both old and new Vec allocations during growth, offsets,
            // result pieces and per-batch statistics.
            3 * (live_bytes + writer_bytes) + live_records * 320 + window * 8192
        } else {
            live_bytes * u128::from(BATCH_BYTES_PER_INPUT_BYTE) + live_records * 256
        };
        // Native reports have fixed summary fields. Allow for output paths,
        // execution metadata and pretty encoding of the input witnesses.
        let metadata = u128::from(MIB) + u128::from(inputs.witness_json_bytes()) * 4;
        // A consumed refill releases large descriptions. Sequence and quality
        // buffers can retain their previous high-water capacities.
        let decoder_record_bytes = std::array::from_fn(|mate| {
            decoder_record_bytes[mate]
                .max((sequence_bytes[mate] as u64).saturating_mul(2))
                .saturating_add(1)
        });
        // A refill waiting for admission holds its current lines and fixed
        // input buffers. It has no reallocation or normalized copy in flight.
        let decoder_memory =
            crate::fastq::normalizer_memory(s.paired, decoder_record_bytes, sequence_bytes)
                - paused_mate.map_or(0, |mate| u128::from(decoder_record_bytes[mate]));
        let memory = payload
            + metadata * 4
            + 64 * MIB as u128
            + decoder_memory
            + mates * (MIB as u128 + COMPRESSED_OUTPUT_BUFFER_BYTES as u128) // gzip encoder and compressed buffer
            + (options.threads as u128 + 2) * 2 * MIB as u128;
        // Reserve for incompressible input and the gzip framing of each mate.
        // Deflate can emit fixed codes and block headers for expanded data.
        let read_output = total + total.div_ceil(GZIP_EXPANSION_DENOMINATOR) + mates * 64 * 1024;
        Ok(Self {
            memory_bytes: u64::try_from(memory)
                .context("preprocessing memory estimate overflows")?,
            staging_bytes: 0,
            read_output_bytes: u64::try_from(read_output)?,
            metadata_bytes: u64::try_from(metadata)
                .context("preprocessing metadata estimate overflows")?,
            native_threads: options.threads,
            model: "fasterp-native-streaming-v1",
        })
    }
    pub fn request(&self, output: &Path, pending_output: u64) -> Result<ResourceRequest> {
        Ok(ResourceRequest::on_disk(
            self.native_threads as u64,
            self.memory_bytes,
            output.into(),
            self.metadata_bytes
                .checked_add(pending_output)
                .context("preprocessing output estimate overflows")?,
        ))
    }
}
pub(super) fn write_metadata(
    kind: &str,
    path: &Path,
    value: &impl serde::Serialize,
    remaining: &mut u64,
    fence: &Fence<'_>,
) -> Result<ManifestArtifact> {
    let witness = ManifestArtifact::write_json_checked(kind, path, value, Some(*remaining), fence)
        .map_err(|error| {
            if condition(&error) == Some(Condition::ResourceRefused) {
                ResourceAdmissionError::new(
                    error.context("preprocessing metadata exceeds its reserved byte promise"),
                )
                .into()
            } else {
                error
            }
        })?;
    *remaining -= witness.bytes;
    Ok(witness)
}

#[cfg(test)]
mod tests;
