use super::{FastqLimits, FastqSummary, layout, live::LiveReader, reader};
use crate::joined::{JoinedMates, MateBlocks, Mismatch, header_mate};
use anyhow::{Context, Result};
use rnaa_storage::{
    ArtifactKind, Fence, LibraryLayout, ManifestArtifact,
    error::{Condition, condition},
    manifest::VerifiedArtifactReader,
};
use std::{
    io::{self, BufRead, Read},
    path::Path,
    sync::Mutex,
};

#[derive(Debug)]
pub(crate) struct FastqInputs {
    pub(super) layout: layout::Layout,
    pub(crate) limits: FastqLimits,
    witnesses: Vec<ManifestArtifact>,
    witness_json_bytes: u64,
    encoded_bytes: u64,
    decoded_bytes: [u64; 2],
    max_decoded_lane_bytes: [u64; 2],
    /// Reads that come from memory, and can be read once.
    live: Option<Mutex<Vec<Option<LiveReader>>>>,
}

/// Encoded bytes for each read or pair, by which files are judged.
const ENCODED_BYTES_PER_FRAGMENT: u64 = 128;

pub(super) enum LaneReader<'a> {
    File(Box<reader::Decoded<VerifiedArtifactReader<'a>>>),
    Live(LiveReader),
}

impl LaneReader<'_> {
    /// Check that a file was read as it was captured.
    pub fn finish(self) -> Result<()> {
        match self {
            Self::File(input) => input.into_inner().finish(),
            Self::Live(_) => Ok(()),
        }
    }
}

impl Read for LaneReader<'_> {
    fn read(&mut self, bytes: &mut [u8]) -> io::Result<usize> {
        match self {
            Self::File(input) => input.read(bytes),
            Self::Live(input) => input.read(bytes),
        }
    }
}

impl BufRead for LaneReader<'_> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        match self {
            Self::File(input) => input.fill_buf(),
            Self::Live(input) => input.fill_buf(),
        }
    }

    fn consume(&mut self, bytes: usize) {
        match self {
            Self::File(input) => input.consume(bytes),
            Self::Live(input) => input.consume(bytes),
        }
    }
}

impl FastqInputs {
    #[cfg(test)]
    pub(crate) fn fixture(layout: LibraryLayout, files: &[ManifestArtifact]) -> Result<Self> {
        Self::capture(layout, files, FastqLimits::default(), &Fence::never())
    }

    #[cfg(test)]
    pub(crate) fn capture(
        layout: LibraryLayout,
        files: &[ManifestArtifact],
        limits: FastqLimits,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let inputs = files
            .iter()
            .map(|file| ManifestArtifact::snapshot_checked(&file.kind, file.path(), fence))
            .collect::<Result<Vec<_>>>()?;
        Self::from_witnesses(layout, limits, inputs, fence)
    }

    pub(crate) fn from_witnesses(
        layout: LibraryLayout,
        limits: FastqLimits,
        witnesses: Vec<ManifestArtifact>,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        limits.validate()?;
        fence.poll()?;
        let layout = layout::inspect(layout, &witnesses)?;
        let mut encoded_bytes = 0_u64;
        let mut decoded_bytes = [0_u64; 2];
        let mut max_decoded_lane_bytes = [0_u64; 2];
        for lane in &layout.lanes {
            for (mate, index) in [Some(lane.first), lane.second].into_iter().enumerate() {
                let Some(index) = index else { continue };
                let witness = &witnesses[index];
                fence.poll()?;
                let lane_bytes = reader::probe_decoded_lane_bytes(
                    &Path::new(&witness.path).canonicalize()?,
                    witness.bytes,
                    fence,
                )?;
                encoded_bytes = encoded_bytes
                    .checked_add(witness.bytes)
                    .context("FASTQ input size overflows")?;
                decoded_bytes[mate] = decoded_bytes[mate].saturating_add(lane_bytes);
                max_decoded_lane_bytes[mate] = max_decoded_lane_bytes[mate].max(lane_bytes);
            }
        }
        let witness_json_bytes = rnaa_runtime::json::json_size_checked(&witnesses, fence)?;
        Ok(Self {
            layout,
            limits,
            witnesses,
            witness_json_bytes,
            encoded_bytes,
            decoded_bytes,
            max_decoded_lane_bytes,
            live: None,
        })
    }

    /// Reads of one or two mates from memory: at most `fragments`, and `text_bytes` of text
    /// for each mate.
    pub(crate) fn live(
        readers: Vec<LiveReader>,
        limits: FastqLimits,
        fragments: u64,
        text_bytes: u64,
    ) -> Result<Self> {
        limits.validate()?;
        let paired = readers.len() == 2;
        let kinds: &[_] = if paired {
            &[ArtifactKind::FastqTrimmedR1, ArtifactKind::FastqTrimmedR2]
        } else {
            &[ArtifactKind::FastqTrimmedSingle]
        };
        let name = |kind: &ArtifactKind| {
            let path = format!("{} in memory", kind.as_str());
            ManifestArtifact::from_sha256(kind.as_str(), Path::new(&path), String::new(), 0)
        };
        Ok(Self {
            layout: layout::Layout {
                lanes: vec![layout::Lane {
                    first: 0,
                    second: paired.then_some(1),
                }],
            },
            limits,
            witnesses: kinds.iter().map(name).collect(),
            witness_json_bytes: 1024,
            encoded_bytes: fragments.saturating_mul(ENCODED_BYTES_PER_FRAGMENT),
            decoded_bytes: [text_bytes, if paired { text_bytes } else { 0 }],
            max_decoded_lane_bytes: [text_bytes; 2],
            live: Some(Mutex::new(readers.into_iter().map(Some).collect())),
        })
    }

    #[cfg(test)]
    pub(crate) fn inspect(&self, fence: &Fence<'_>) -> Result<FastqSummary> {
        use super::{CheckedFastq, DecodeBudget, StreamingBounds, mapper_batch_records};
        let budget = DecodeBudget::new(self.limits.max_decoded_bytes);
        let bounds = StreamingBounds::unlimited(self.paired());
        let consume = |mate| -> Result<_> {
            let mut reader = CheckedFastq::new(self, mate, bounds, &budget, fence)
                .with_shape_admission(mapper_batch_records(self.paired()), None);
            if let Err(error) = std::io::copy(&mut reader, &mut std::io::sink()) {
                return Err(reader.take_input_error().unwrap_or_else(|| error.into()));
            }
            Ok(reader)
        };
        let first = consume(0)?;
        let second = self.paired().then(|| consume(1)).transpose()?;
        first.finish(second)
    }

    pub(super) fn open<'a>(
        &'a self,
        index: usize,
        parallel_gzip: bool,
        fence: &'a Fence<'a>,
    ) -> Result<(&'a Path, LaneReader<'a>)> {
        let witness = &self.witnesses[index];
        if let Some(live) = &self.live {
            let reader = live.lock().expect("live reads")[index].take();
            // A repetition needs files.
            let reader = reader.context("reads in memory can be read only once")?;
            return Ok((Path::new(&witness.path), LaneReader::Live(reader)));
        }
        let reader = reader::Decoded::open(witness.reader_checked(fence)?, parallel_gzip)?;
        Ok((Path::new(&witness.path), LaneReader::File(Box::new(reader))))
    }

    pub(crate) fn inputs(&self) -> &[ManifestArtifact] {
        &self.witnesses
    }

    pub(crate) fn into_inputs(self) -> Vec<ManifestArtifact> {
        self.witnesses
    }

    pub(crate) fn witness_json_bytes(&self) -> u64 {
        self.witness_json_bytes
    }

    pub(crate) fn paired(&self) -> bool {
        self.layout.lanes[0].second.is_some()
    }

    pub(crate) fn encoded_bytes(&self) -> u64 {
        self.encoded_bytes
    }

    pub(crate) fn decoded_bytes_upper(&self) -> u64 {
        self.decoded_bytes[0]
            .saturating_add(self.decoded_bytes[1])
            .min(self.limits.max_decoded_bytes.unwrap_or(u64::MAX))
    }

    pub(crate) fn mate_decoded_bytes_upper(&self) -> [u64; 2] {
        self.decoded_bytes
            .map(|bytes| bytes.min(self.limits.max_decoded_bytes.unwrap_or(u64::MAX)))
    }

    pub(crate) fn fragments_upper(&self) -> u64 {
        let paired = self.paired();
        let [first, second] = self.mate_decoded_bytes_upper();
        let mate_bytes = if paired { first.min(second) } else { first };
        // Even without a final newline, a record takes at least seven decoded bytes.
        (mate_bytes / 7).min(self.decoded_bytes_upper() / (7 * (1 + u64::from(paired))))
    }

    pub(super) fn decoded_lane_bytes_upper(&self, mate: usize) -> u64 {
        self.max_decoded_lane_bytes[mate]
    }

    pub(crate) fn mate_record_bytes_upper(&self) -> [u64; 2] {
        // Records end within a physical lane.
        let record_limit = (self.limits.max_line_bytes as u64)
            .saturating_mul(4)
            .min(self.limits.max_decoded_bytes.unwrap_or(u64::MAX));
        self.max_decoded_lane_bytes
            .map(|bytes| bytes.min(record_limit))
    }

    pub(crate) fn verify_sources(&self, fence: &Fence<'_>) -> Result<()> {
        if self.live.is_some() {
            return Ok(());
        }
        for input in &self.witnesses {
            input.require_current(
                fence,
                format_args!("FASTQ source changed after input capture: {}", input.path),
            )?;
        }
        Ok(())
    }

    /// A parser can stop before authenticating EOF. Check the source after a
    /// failure so malformed replacement bytes still report an input change.
    pub(crate) fn recheck_on_failure<T>(&self, result: Result<T>, fence: &Fence<'_>) -> Result<T> {
        if let Err(error) = &result
            && !matches!(
                condition(error),
                Some(Condition::Cancelled | Condition::InputChanged)
            )
        {
            self.verify_sources(fence)?;
        }
        result
    }
}

/// What the reads of a FASTQ group look like.
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct GroupReads {
    pub paired: bool,
    /// Reads, or pairs.
    pub records: u64,
    /// Of the reads of each mate.
    pub bases: [u64; 2],
    /// The pattern of joined mates, if a single file has it.
    pub joined: Option<JoinedMates>,
    /// A single file has reads of both mates, by their names.
    pub both_mates: bool,
}

pub(super) fn scan_with<'a>(
    layout: &layout::Layout,
    limits: [FastqLimits; 2],
    fence: &Fence<'_>,
    mut source: impl FnMut(usize) -> Result<(&'a Path, VerifiedArtifactReader<'a>)>,
    mut record_witness: impl FnMut(ManifestArtifact),
) -> Result<GroupReads> {
    let mut open = |index| {
        let (path, reader) = source(index)?;
        Ok::<_, anyhow::Error>((path, reader::Decoded::open(reader, false)?))
    };
    let mut summary = FastqSummary {
        lanes: layout.lanes.len(),
        paired: layout.lanes[0].second.is_some(),
        min_record_bytes: u64::MAX,
        ..Default::default()
    };
    let mut first_record = reader::Record::default();
    let mut second_record = reader::Record::default();
    // A single file can hold both mates of a paired run, one after the other.
    let mut mates = (layout.lanes.len() == 1 && !summary.paired).then(MateBlocks::default);
    let mut reads = GroupReads {
        paired: summary.paired,
        ..Default::default()
    };
    for lane in &layout.lanes {
        fence.poll()?;
        let (path, mut a) = open(lane.first)?;
        let mut b = lane
            .second
            .map(&mut open)
            .transpose()?
            .map(|(_, reader)| reader);
        let mut nonempty = false;
        loop {
            let before = summary.total_sequence_bytes;
            let left = first_record
                .inspect(&mut a, limits[0], &mut summary, fence, |header| {
                    if let Some(blocks) = &mut mates
                        && let Err(mismatch) = blocks.push(header_mate(header))
                    {
                        reads.both_mates |= !matches!(mismatch, Mismatch::Unlabelled(_));
                        mates = None;
                    }
                })
                .with_context(|| format!("invalid FASTQ {}", path.display()))?
                .then_some(&first_record);
            let between = summary.total_sequence_bytes;
            reads.bases[0] += between - before;
            let right = b
                .as_mut()
                .map(|reader| second_record.inspect(reader, limits[1], &mut summary, fence, |_| ()))
                .transpose()?
                .unwrap_or(false)
                .then_some(&second_record);
            reads.bases[1] += summary.total_sequence_bytes - between;
            match (left, right) {
                (None, None) => break,
                (Some(a), b) if !summary.paired || b.is_some() => {
                    if b.is_some_and(|b| a.lines[0] != b.lines[0]) {
                        return Err(Condition::InvalidInput
                            .with_message("paired FASTQ read identifiers differ"));
                    }
                    nonempty = true;
                    reads.records += 1;
                }
                _ => {
                    return Err(Condition::InvalidInput
                        .with_message("paired FASTQ lane contains unequal mate counts"));
                }
            }
        }
        if !nonempty {
            return Err(Condition::InvalidInput.with_message(format_args!(
                "FASTQ lane {} contains no reads",
                path.display()
            )));
        }
        for reader in std::iter::once(a).chain(b) {
            record_witness(reader.into_inner().finish_witness()?);
        }
    }
    fence.poll()?;
    if let Some(blocks) = mates {
        reads.both_mates |= blocks.switched();
        reads.joined = blocks.joined();
    }
    Ok(reads)
}
