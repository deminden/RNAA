//! Bounded FASTQ validation and read streams for complete lane groups.
#[cfg(test)]
mod admission_tests;
mod layout;
mod live;
mod member_worker;
mod member_writer;
mod members;
mod plan;
mod reader;
mod stream;
mod verified_copy;
use anyhow::{Context, Result, anyhow};
pub(crate) use live::{Link, LiveReader, LiveWriter, Written, pipe};
pub(crate) use member_writer::MemberWriter;
pub(crate) use plan::FastqInputs;
pub(crate) use plan::GroupReads;
pub(crate) use reader::{probe_decoded_lane_bytes, visit_records};
use rnaa_storage::{
    Fence, LibraryLayout, ManifestArtifact,
    config::QuantConfig,
    error::{Condition, tag},
    generations::GenerationMetadataPlan,
    manifest::VerifiedArtifactReader,
    resources::ResourceRequest,
};
use std::{
    path::Path,
    time::{Duration, Instant},
};
pub(crate) use stream::{
    CheckedFastq, DecodeBudget, GrowthRefused, MAX_FRAGMENTS, MateObservation, ScratchRelease,
    ShapeAdmission, StreamingBounds,
};
pub(crate) use verified_copy::stage_download_group;

// Kallistors 0.6 packs each mate separately, with no reset between lanes.
pub(crate) const fn mapper_batch_records(paired: bool) -> u64 {
    if paired { 6000 } else { 4096 }
}

pub(crate) const PACKED_SEQUENCE_PREALLOCATION: u64 = 300;

pub(crate) fn packed_sequence_capacity(initial: u128, bases: u128, large_append: bool) -> u128 {
    // The slow parser can append a trailing LF before truncating it.
    let needed = bases + 1;
    if needed <= 2 * initial || !large_append {
        initial * needed.div_ceil(initial).next_power_of_two()
    } else {
        // A large append can grow directly to a non-doubling capacity.
        needed * 2
    }
}

#[derive(Default)]
struct PackedBatch {
    bases: u64,
    growth_bytes: u64,
    large_append: bool,
}

/// Mapping threads from which size-tagged gzip members decode in parallel.
/// Below this, one decoding thread per mate keeps ahead of the mapper.
const PARALLEL_GZIP_THREADS: usize = 2;

pub(crate) fn parallel_gzip(mapping_threads: usize) -> bool {
    mapping_threads >= PARALLEL_GZIP_THREADS
}

/// Member buffers and thread stacks when gzip members decode in parallel.
/// Charged for every input, since members are found while decoding.
pub(crate) fn parallel_gzip_memory(paired: bool, mapping_threads: usize, stack_bytes: u64) -> u128 {
    if parallel_gzip(mapping_threads) {
        (1 + u128::from(paired))
            * (u128::from(members::BUFFER_BYTES) + u128::from(members::THREADS * stack_bytes))
    } else {
        0
    }
}

/// Scratch for retained line capacities, refill copies, and the decoder per mate.
pub(crate) fn normalizer_memory(
    paired: bool,
    record_bytes: [u64; 2],
    sequence_bytes: [usize; 2],
) -> u128 {
    let mates = if paired { 2 } else { 1 };
    record_bytes[..mates]
        .iter()
        .enumerate()
        .map(|(mate, &bytes)| {
            let bytes = u128::from(bytes);
            let by_record = u128::from(NORMALIZER_BYTES_PER_RECORD_BYTE) * bytes;
            // Descriptions and separators release large allocations after
            // each record. Sequence and quality can each retain twice the
            // prior sequence length, including CRLF. Three full record lengths
            // cover the current lines and either a reallocation or a refill.
            let retained = 4 * (sequence_bytes[mate] as u128 + 2);
            by_record.min(3 * bytes + retained) + 512 * 1024
        })
        .sum()
}

// Retained sequence and quality capacity takes at most two record lengths.
// The current record can add two. Allow one more for the allocation being
// replaced while reading a line or the new output allocation while copying.
// The fixed allowance covers retained metadata, refill space and decoding.
pub(crate) const NORMALIZER_BYTES_PER_RECORD_BYTE: u64 = 5;

/// Round genuine growth up to reduce pool transactions for successive records.
pub(crate) fn grow_bound(current: u64, required: u64, limit: u64) -> u64 {
    if required > current {
        current.saturating_mul(2).max(required).min(limit)
    } else {
        current
    }
}

/// Retain the sequence and quality lines, and avoid frequent small releases.
pub(crate) fn reduced_scratch(reserved: u64, sequence: u64, last: Option<Instant>) -> Option<u64> {
    let retained = sequence.saturating_mul(2).max(4096);
    (reserved.saturating_sub(retained) >= 1024 * 1024
        && last.is_none_or(|last| last.elapsed() >= Duration::from_secs(1)))
    .then_some(retained)
}

const INPUT_BASE_BYTES: u64 = 16 * 1024 * 1024;
pub(crate) const CAPTURE_PROCESS_BYTES: u64 =
    GenerationMetadataPlan::PROCESS_MEMORY_BYTES - INPUT_BASE_BYTES;

pub(crate) fn capture_request<'a>(
    paths: impl IntoIterator<Item = &'a Path>,
) -> Result<ResourceRequest> {
    // The base covers digest buffers and the explicitly bounded index
    // intersection scan. Lane and inventory storage grow with the names.
    let inventory = paths
        .into_iter()
        .map(|path| 16 * 1024 + path.as_os_str().len() as u128 * 8)
        .sum::<u128>();
    Ok(ResourceRequest::compute(
        1,
        u64::try_from(u128::from(INPUT_BASE_BYTES + CAPTURE_PROCESS_BYTES) + inventory)
            .context("FASTQ capture memory estimate overflows")?,
    ))
}

pub(crate) fn scan_memory_bytes(limits: [FastqLimits; 2], paired: bool) -> Result<u64> {
    // Each mate retains four line buffers with up to twice the observed capacity.
    let lines =
        limits[0].max_line_bytes as u128 + u128::from(paired) * limits[1].max_line_bytes as u128;
    u64::try_from(u128::from(INPUT_BASE_BYTES) + 8 * lines)
        .context("FASTQ preflight memory estimate overflows")
}

#[derive(Debug, Clone, Copy)]
pub struct FastqLimits {
    pub max_line_bytes: usize,
    pub max_decoded_bytes: Option<u64>,
}
impl Default for FastqLimits {
    fn default() -> Self {
        Self {
            max_line_bytes: 1024 * 1024,
            max_decoded_bytes: None,
        }
    }
}
impl TryFrom<&QuantConfig> for FastqLimits {
    type Error = anyhow::Error;
    fn try_from(config: &QuantConfig) -> Result<Self> {
        Ok(Self {
            max_line_bytes: config.fastq_max_line_bytes()?,
            max_decoded_bytes: config.fastq_max_decoded_bytes()?,
        })
    }
}
impl FastqLimits {
    fn check_line_length(self, length: usize) -> Result<()> {
        if length > self.max_line_bytes {
            return Err(Condition::ResourceRefused.with_message(format_args!(
                "FASTQ line exceeds max_line_bytes={}",
                self.max_line_bytes
            )));
        }
        Ok(())
    }

    pub(crate) fn bounded_by_lane(self, decoded_lane_bytes: u64) -> Self {
        let bound = decoded_lane_bytes
            .min(self.max_decoded_bytes.unwrap_or(u64::MAX))
            .max(1);
        Self {
            max_line_bytes: (self.max_line_bytes as u64).min(bound) as usize,
            ..self
        }
    }

    fn validate(self) -> Result<()> {
        if self.max_line_bytes == 0 || self.max_line_bytes >= isize::MAX as usize {
            return Err(tag(
                anyhow!("FASTQ line limit must be positive and addressable"),
                Condition::InvalidConfiguration,
            ));
        }
        Ok(())
    }
}

pub(crate) fn valid_bases_and_quality(sequence: &[u8], quality: &[u8]) -> bool {
    !sequence.is_empty()
        && sequence.len() == quality.len()
        && sequence.is_ascii()
        && quality.iter().all(|byte| (33..=126).contains(byte))
}

fn decoded_limit_exceeded(limit: u64) -> anyhow::Error {
    Condition::ResourceRefused.with_message(format_args!(
        "decoded FASTQ group exceeds its byte limit {limit}"
    ))
}

#[derive(Debug, Clone, Default, PartialEq, Eq, serde::Serialize)]
pub struct FastqSummary {
    pub lanes: usize,
    pub paired: bool,
    pub fragments: u64,
    pub read_records: u64,
    pub decoded_bytes: u64,
    pub r1_normalized_bytes: u64,
    pub r2_normalized_bytes: u64,
    pub max_line_bytes: usize,
    pub max_record_bytes: u64,
    pub min_record_bytes: u64,
    pub max_sequence_bytes: usize,
    pub min_sequence_bytes: usize,
    #[serde(skip)]
    pub(crate) total_sequence_bytes: u64,
    #[serde(skip)]
    pub(crate) min_mate_sequence_bytes: [usize; 2],
    #[serde(skip)]
    pub(crate) max_mate_sequence_bytes: [usize; 2],
    #[serde(skip)]
    pub(crate) max_mate_record_bytes: [u64; 2],
    #[serde(skip)]
    pub(crate) max_mate_packed_bytes: [u64; 2],
    #[serde(skip)]
    pub(crate) mate_packed_growth_bytes: [Option<u64>; 2],
}
impl FastqSummary {
    fn add_decoded_bytes(&mut self, bytes: u64) -> Result<()> {
        self.decoded_bytes = self
            .decoded_bytes
            .checked_add(bytes)
            .context("decoded FASTQ byte count overflows")?;
        Ok(())
    }

    fn note_normalized(&mut self, mate: usize, bytes: u64) -> Result<()> {
        let total = if mate == 0 {
            &mut self.r1_normalized_bytes
        } else {
            &mut self.r2_normalized_bytes
        };
        *total = total
            .checked_add(bytes)
            .context("normalized FASTQ byte count overflows")?;
        Ok(())
    }

    fn note_packed(
        &mut self,
        mate: usize,
        length: usize,
        batch_records: u64,
        batch: &mut PackedBatch,
    ) -> Result<()> {
        if self.fragments.is_multiple_of(batch_records) {
            *batch = PackedBatch::default();
        }
        batch.bases = batch
            .bases
            .checked_add(length as u64)
            .context("packed FASTQ sequence byte count overflows")?;
        self.max_mate_packed_bytes[mate] = self.max_mate_packed_bytes[mate].max(batch.bases);
        let initial = batch_records * PACKED_SEQUENCE_PREALLOCATION;
        let total = self.mate_packed_growth_bytes[mate].get_or_insert(0);
        if batch.bases >= initial {
            batch.large_append |= length as u64 >= initial;
            let bound =
                packed_sequence_capacity(initial.into(), batch.bases.into(), batch.large_append);
            let growth = u64::try_from(bound - u128::from(initial))?;
            *total = total
                .checked_add(growth - batch.growth_bytes)
                .context("packed FASTQ capacity overflows")?;
            batch.growth_bytes = growth;
        }
        Ok(())
    }

    #[cfg(test)]
    pub(crate) fn max_mate_record(&self, mate: usize) -> u64 {
        match self.max_mate_record_bytes[mate] {
            0 => self.max_record_bytes,
            bytes => bytes,
        }
    }

    #[cfg(test)]
    pub(crate) fn max_mate_length(&self, mate: usize) -> usize {
        match self.max_mate_sequence_bytes[mate] {
            0 => self.max_sequence_bytes,
            length => length,
        }
    }

    pub fn normalized_bytes(&self) -> Result<u64> {
        self.r1_normalized_bytes
            .checked_add(self.r2_normalized_bytes)
            .context("normalized FASTQ byte count overflows")
    }
}

/// Validate the complete lane group and capture digests of the encoded bytes.
pub fn validate_fastqs(
    layout: LibraryLayout,
    files: &[ManifestArtifact],
    fence: &Fence<'_>,
) -> Result<Vec<ManifestArtifact>> {
    fence.poll()?;
    let layout = layout::inspect(layout, files)?;
    let mut witnesses = Vec::with_capacity(files.len());
    plan::scan_with(
        &layout,
        [FastqLimits::default(); 2],
        fence,
        |index| {
            let file = &files[index];
            let path = file.path();
            let reader = VerifiedArtifactReader::capture_checked(&file.kind, path, None, fence)?;
            Ok((path, reader))
        },
        |witness| witnesses.push(witness),
    )?;
    witnesses.sort_by(|left, right| Path::new(&left.path).cmp(Path::new(&right.path)));
    Ok(witnesses)
}

/// Verify lane membership and pairing without opening a decoder.
pub fn validate_fastq_layout(layout: LibraryLayout, files: &[ManifestArtifact]) -> Result<()> {
    layout::inspect(layout, files).map(|_| ())
}

#[cfg(test)]
use std::{
    fs,
    io::{Read, Write},
};
#[cfg(test)]
pub(crate) fn fixture_file(
    path: std::path::PathBuf,
    kind: rnaa_storage::ArtifactKind,
    bytes: impl AsRef<[u8]>,
) -> Result<ManifestArtifact> {
    let bytes = bytes.as_ref();
    fs::write(&path, bytes)?;
    Ok(ManifestArtifact {
        kind: kind.as_str().into(),
        path: path.display().to_string(),
        bytes: bytes.len() as u64,
        checksum_type: "none".into(),
        checksum: String::new(),
    })
}

#[cfg(test)]
pub(crate) fn fixture_mates(
    root: &Path,
    suffix: &str,
    reads: &[impl AsRef<[u8]>],
) -> Result<(LibraryLayout, Vec<ManifestArtifact>)> {
    let layout = match reads {
        [_] => LibraryLayout::Single,
        [_, _] => LibraryLayout::Paired,
        _ => anyhow::bail!("FASTQ fixture requires one or two mates"),
    };
    let files = reads
        .iter()
        .zip(layout.raw_fastq_roles())
        .enumerate()
        .map(|(mate, (reads, &kind))| {
            fixture_file(
                root.join(format!("reads_R{}.{suffix}", mate + 1)),
                kind,
                reads,
            )
        })
        .collect::<Result<_>>()?;
    Ok((layout, files))
}

#[cfg(test)]
pub(crate) fn gzip_fixture(bytes: impl AsRef<[u8]>) -> Result<Vec<u8>> {
    let mut encoder = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
    encoder.write_all(bytes.as_ref())?;
    Ok(encoder.finish()?)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rnaa_storage::{ArtifactKind, Fence, error::condition};
    fn file(root: &Path, name: &str, kind: ArtifactKind, records: &str) -> ManifestArtifact {
        fixture_file(root.join(name), kind, records).unwrap()
    }
    fn read_lanes(
        layout: LibraryLayout,
        files: &[ManifestArtifact],
    ) -> Result<(String, Option<String>)> {
        let fence = Fence::never();
        let sources = FastqInputs::fixture(layout, files)?;
        let budget = DecodeBudget::new(None);
        let mode = StreamingBounds::unlimited(sources.paired());
        let mut first = CheckedFastq::new(&sources, 0, mode, &budget, &fence);
        let mut second = sources
            .paired()
            .then(|| CheckedFastq::new(&sources, 1, mode, &budget, &fence));
        let mut r1 = String::new();
        first.read_to_string(&mut r1)?;
        let r2 = second
            .as_mut()
            .map(|reader| {
                let mut read = String::new();
                reader.read_to_string(&mut read).map(|_| read)
            })
            .transpose()?;
        first.finish(second)?;
        Ok((r1, r2))
    }

    #[test]
    fn consumes_all_single_end_lanes_with_missing_final_newline() {
        let root = tempfile::tempdir().unwrap();
        let a = file(
            root.path(),
            "a.fastq",
            ArtifactKind::FastqSingle,
            "@a\nACGT\n+\nIIII",
        );
        let b = file(
            root.path(),
            "b.fastq",
            ArtifactKind::FastqSingle,
            "@b\nTGCA\n+\nIIII\n",
        );
        let (reads, mate) = read_lanes(LibraryLayout::Single, &[b, a]).unwrap();
        assert!(mate.is_none());
        assert_eq!(reads, "@a\nACGT\n+\nIIII\n@b\nTGCA\n+\nIIII\n");
    }
    #[test]
    fn matches_paired_lanes_and_consumes_all_mates() {
        let root = tempfile::tempdir().unwrap();
        let mut files = Vec::new();
        for lane in [2, 1] {
            for (mate, kind) in [(1, ArtifactKind::FastqR1), (2, ArtifactKind::FastqR2)] {
                files.push(file(
                    root.path(),
                    &format!("L{lane}_R{mate}.fastq"),
                    kind,
                    &format!("@read{lane}/{mate}\nACGT\n+\nIIII\n"),
                ));
            }
        }
        let (first, second) = read_lanes(LibraryLayout::Paired, &files).unwrap();
        for data in [first, second.unwrap()] {
            assert!(data.find("@read1").unwrap() < data.find("@read2").unwrap());
        }
    }
    #[test]
    fn rejects_missing_mates_duplicate_inputs_and_wrong_layout() {
        let root = tempfile::tempdir().unwrap();
        let a = file(
            root.path(),
            "R1.fastq",
            ArtifactKind::FastqR1,
            "@a/1\nACGT\n+\nIIII\n",
        );
        for (layout, files) in [
            (LibraryLayout::Paired, vec![a.clone()]),
            (LibraryLayout::Single, vec![a.clone()]),
            (LibraryLayout::Single, vec![a.clone(), a]),
        ] {
            let error = validate_fastqs(layout, &files, &Fence::never()).unwrap_err();
            assert_eq!(condition(&error), Some(Condition::InvalidInput));
        }
    }
    #[test]
    fn rejects_unequal_counts_mismatched_ids_and_truncated_reads() {
        let root = tempfile::tempdir().unwrap();
        let a = file(
            root.path(),
            "R1.fastq",
            ArtifactKind::FastqR1,
            "@a/1/1\nACGT\n+\nIIII\n",
        );
        for content in [
            "@b/2\nACGT\n+\nIIII\n",
            "@a/2\nACGT\n+\nIIII\n",
            "@a/1/2\nACGT\n+\nIIII\n@b/2\nACGT\n+\nIIII\n",
            "@a/1/2\nACGT\n+\n",
        ] {
            let b = file(root.path(), "R2.fastq", ArtifactKind::FastqR2, content);
            let error = validate_fastqs(LibraryLayout::Paired, &[a.clone(), b], &Fence::never())
                .unwrap_err();
            assert_eq!(condition(&error), Some(Condition::InvalidInput));
        }
        let b = file(
            root.path(),
            "R2.fastq",
            ArtifactKind::FastqR2,
            "@a/1/2\r\nACGT\r\n+\r\nIIII\r\n",
        );
        assert_eq!(
            validate_fastqs(LibraryLayout::Paired, &[a, b], &Fence::never())
                .unwrap()
                .len(),
            2
        );
    }
    #[test]
    fn reads_concatenated_gzip_members() {
        use rnaa_runtime::sha256::{Digest, Sha256};
        let root = tempfile::tempdir().unwrap();
        let a = file(root.path(), "reads.gz", ArtifactKind::FastqSingle, "");
        let mut bytes = Vec::new();
        for id in ["a", "b"] {
            bytes.extend(gzip_fixture(format!("@{id}\nACGT\n+\nIIII\n")).unwrap());
        }
        fs::write(&a.path, &bytes).unwrap();
        let witnesses = validate_fastqs(LibraryLayout::Single, &[a], &Fence::never()).unwrap();
        assert_eq!(witnesses[0].bytes, bytes.len() as u64);
        assert_eq!(witnesses[0].checksum, hex::encode(Sha256::digest(&bytes)));
    }
}
