use super::{FastqLimits, FastqSummary, layout, reader};
use anyhow::{Context, Result, anyhow};
use rnaa_storage::{
    Fence, LibraryLayout, ManifestArtifact,
    error::{Condition, condition, tag},
    manifest::VerifiedArtifactReader,
    model::VerifiedFile,
};
use std::{collections::BTreeMap, io::BufRead, path::Path};

#[derive(Debug)]
pub(crate) struct FastqInputs {
    pub(super) layout: layout::Layout,
    pub(crate) limits: FastqLimits,
    witnesses: Vec<ManifestArtifact>,
    witnesses_by_path: Vec<usize>,
    witness_json_bytes: u64,
    encoded_bytes: u64,
    decoded_bytes: [u64; 2],
    max_decoded_lane_bytes: [u64; 2],
}

impl FastqInputs {
    #[cfg(test)]
    pub(crate) fn fixture(layout: LibraryLayout, files: &[VerifiedFile]) -> Result<Self> {
        Self::capture(layout, files, FastqLimits::default(), &Fence::never())
    }

    #[cfg(test)]
    pub(crate) fn capture(
        layout: LibraryLayout,
        files: &[VerifiedFile],
        limits: FastqLimits,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let inputs = files
            .iter()
            .map(|file| {
                ManifestArtifact::snapshot_checked(file.artifact_kind.as_str(), &file.path, fence)
            })
            .collect::<Result<Vec<_>>>()?;
        Self::from_witnesses(layout, files, limits, &inputs, fence)
    }

    pub(crate) fn from_witnesses(
        layout: LibraryLayout,
        files: &[VerifiedFile],
        limits: FastqLimits,
        inputs: &[ManifestArtifact],
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let mut selected = BTreeMap::new();
        for input in inputs {
            fence.poll()?;
            selected
                .entry((Path::new(&input.path), input.kind.as_str()))
                .or_insert(input);
        }
        limits.validate()?;
        fence.poll()?;
        let layout = layout::inspect(layout, files)?;
        let mut witnesses = Vec::with_capacity(files.len());
        let mut encoded_bytes = 0_u64;
        let mut decoded_bytes = [0_u64; 2];
        let mut max_decoded_lane_bytes = [0_u64; 2];
        for file in files {
            let witness = selected
                .get(&(file.path.as_path(), file.artifact_kind.as_str()))
                .ok_or_else(|| {
                    Condition::InputChanged.with_message(format_args!(
                        "FASTQ is absent from the selected request: {}",
                        file.path.display()
                    ))
                })?;
            // The decoder authenticates this witness through EOF. The prefix
            // probes only the codec for a decoded-size bound.
            let magic = reader::probe_prefix(&file.path.canonicalize()?, witness.bytes, fence)?;
            encoded_bytes = encoded_bytes
                .checked_add(witness.bytes)
                .context("FASTQ input size overflows")?;
            let lane_bytes = reader::decoded_lane_bytes(witness.bytes, magic);
            let mate = usize::from(matches!(
                file.artifact_kind,
                rnaa_storage::ArtifactKind::FastqR2 | rnaa_storage::ArtifactKind::FastqTrimmedR2
            ));
            decoded_bytes[mate] = decoded_bytes[mate].saturating_add(lane_bytes);
            max_decoded_lane_bytes[mate] = max_decoded_lane_bytes[mate].max(lane_bytes);
            witnesses.push((*witness).clone());
        }
        let witness_json_bytes = rnaa_runtime::json::json_size_checked(&witnesses, fence)?;
        // Keep the producer's witness order for manifests and index lane opens by path.
        let mut witnesses_by_path: Vec<_> = (0..witnesses.len()).collect();
        witnesses_by_path.sort_unstable_by_key(|&index| Path::new(&witnesses[index].path));
        Ok(Self {
            layout,
            limits,
            witnesses,
            witnesses_by_path,
            witness_json_bytes,
            encoded_bytes,
            decoded_bytes,
            max_decoded_lane_bytes,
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
        &self,
        path: &Path,
        fence: &'a Fence<'a>,
    ) -> Result<reader::Decoded<VerifiedArtifactReader<'a>>> {
        let position = self
            .witnesses_by_path
            .binary_search_by(|&index| Path::new(&self.witnesses[index].path).cmp(path))
            .ok()
            .context("FASTQ lane lacks a captured input witness")?;
        let witness = &self.witnesses[self.witnesses_by_path[position]];
        reader::Decoded::open(witness.reader_checked(fence)?)
    }

    pub(crate) fn inputs(&self) -> &[ManifestArtifact] {
        &self.witnesses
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
        for input in &self.witnesses {
            if !input.matches_file_checked(fence)? {
                return Err(tag(
                    anyhow!("FASTQ source changed after input capture: {}", input.path),
                    Condition::InputChanged,
                ));
            }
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

pub(super) fn scan_with<R: BufRead>(
    layout: &layout::Layout,
    limits: [FastqLimits; 2],
    fence: &Fence<'_>,
    mut open: impl FnMut(&Path) -> Result<R>,
    mut finish: impl FnMut(R) -> Result<()>,
) -> Result<()> {
    let mut summary = FastqSummary {
        lanes: layout.lanes.len(),
        paired: layout.lanes[0].second.is_some(),
        min_record_bytes: u64::MAX,
        ..Default::default()
    };
    let mut first_record = reader::Record::default();
    let mut second_record = reader::Record::default();
    for lane in &layout.lanes {
        fence.poll()?;
        let mut a = open(&lane.first)?;
        let mut b = lane.second.as_deref().map(&mut open).transpose()?;
        let mut nonempty = false;
        loop {
            let left = first_record
                .inspect(&mut a, limits[0], &mut summary, fence)
                .with_context(|| format!("invalid FASTQ {}", lane.first.display()))?
                .then_some(&first_record);
            let right = b
                .as_mut()
                .map(|reader| second_record.inspect(reader, limits[1], &mut summary, fence))
                .transpose()?
                .unwrap_or(false)
                .then_some(&second_record);
            match (left, right) {
                (None, None) => break,
                (Some(a), b) if !summary.paired || b.is_some() => {
                    if b.is_some_and(|b| a.lines[0] != b.lines[0]) {
                        return Err(tag(
                            anyhow!("paired FASTQ read identifiers differ"),
                            Condition::InvalidInput,
                        ));
                    }
                    nonempty = true;
                }
                _ => {
                    return Err(tag(
                        anyhow!("paired FASTQ lane contains unequal mate counts"),
                        Condition::InvalidInput,
                    ));
                }
            }
        }
        if !nonempty {
            return Err(tag(
                anyhow!("FASTQ lane {} contains no reads", lane.first.display()),
                Condition::InvalidInput,
            ));
        }
        finish(a)?;
        if let Some(b) = b {
            finish(b)?;
        }
    }
    fence.poll()
}
