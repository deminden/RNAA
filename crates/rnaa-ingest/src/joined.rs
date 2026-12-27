//! Runs whose two mates are stored one after the other in one read stream.
use crate::layout::BY_HAND;
use anyhow::Result;
use rnaa_storage::{
    Database, LibraryLayout, RunRecord,
    error::Condition,
    layout::{LayoutAdvice, LayoutChange, LayoutEvidence, LayoutMismatch, LayoutRule},
};
use std::fmt;

/// All reads of one mate, followed by as many reads of the other mate.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize)]
pub(crate) struct JoinedMates {
    pattern: &'static str,
    /// The mate in the first block, 1 or 2.
    pub first_block_mate: u8,
    pub reads_per_mate: u64,
}

impl JoinedMates {
    pub const NAME: &str = "joined mates";

    /// Mates of the two blocks in stream order, counted from zero.
    pub fn block_mates(self) -> [usize; 2] {
        if self.first_block_mate == 1 {
            [0, 1]
        } else {
            [1, 0]
        }
    }

    /// Say what the data is and which choices it leaves.
    pub fn refusal(self, run: &str, evidence: LayoutEvidence) -> anyhow::Error {
        LayoutMismatch {
            message: format!(
                "{run} has {self}, although it is declared PAIRED. The data does not record which reads form a pair. Choose a library_layout for this run: PAIRED_JOINED pairs the reads by their order and checks the result, SINGLE counts each mate as a fragment of its own. For this, {BY_HAND}"
            ),
            advice: LayoutAdvice {
                evidence,
                suggested_layout: Some(LibraryLayout::PairedJoined),
            },
            rule: Some(LayoutRule::JoinedMates),
        }
        .into_error()
    }
}

impl fmt::Display for JoinedMates {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let first = self.first_block_mate;
        write!(
            f,
            "{}: its reads are one stream with {} reads of mate {first}, then {} of mate {}",
            Self::NAME,
            self.reads_per_mate,
            self.reads_per_mate,
            3 - first
        )
    }
}

#[derive(Debug, Clone, Copy)]
struct Block {
    label: u64,
    reads: u64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Mismatch {
    /// This record does not say which mate it is.
    Unlabelled(u64),
    /// The mate changes a second time at this record.
    SecondSwitch(u64),
    /// The second block grew past the first one.
    LongerSecond(u64),
}

/// Follows the mate label of each read. A label is a number that is smaller for
/// mate 1: the segment of an SRA spot, or 1 and 2 in a FASTQ header.
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct MateBlocks {
    first: Option<Block>,
    second: Option<Block>,
    records: u64,
}

impl MateBlocks {
    /// Add a read and return its block, and its number within the block from one.
    pub fn push(&mut self, label: Option<u64>) -> Result<(usize, u64), Mismatch> {
        self.records += 1;
        let label = label.ok_or(Mismatch::Unlabelled(self.records))?;
        let Some(first) = &mut self.first else {
            self.first = Some(Block { label, reads: 1 });
            return Ok((0, 1));
        };
        let Some(second) = &mut self.second else {
            if first.label == label {
                first.reads += 1;
                return Ok((0, first.reads));
            }
            self.second = Some(Block { label, reads: 1 });
            return Ok((1, 1));
        };
        if second.label != label {
            return Err(Mismatch::SecondSwitch(self.records));
        }
        if second.reads == first.reads {
            return Err(Mismatch::LongerSecond(first.reads));
        }
        second.reads += 1;
        Ok((1, second.reads))
    }

    pub fn switched(&self) -> bool {
        self.second.is_some()
    }

    /// The pattern, if the complete stream has it.
    pub fn joined(&self) -> Option<JoinedMates> {
        let (first, second) = (self.first?, self.second?);
        (first.reads == second.reads).then_some(JoinedMates {
            pattern: JoinedMates::NAME,
            first_block_mate: if first.label < second.label { 1 } else { 2 },
            reads_per_mate: first.reads,
        })
    }

    /// Require the pattern in a complete stream.
    pub fn require(&self) -> Result<JoinedMates> {
        self.joined().ok_or_else(|| {
            let reads = |block: Option<Block>| block.map_or(0, |block| block.reads);
            refuse(format_args!(
                "its blocks have {} and {} reads",
                reads(self.first),
                reads(self.second)
            ))
        })
    }
}

impl From<Mismatch> for anyhow::Error {
    fn from(mismatch: Mismatch) -> Self {
        match mismatch {
            Mismatch::Unlabelled(record) => refuse(format_args!(
                "read {record} has no mate label (/1 or /2) in its name"
            )),
            Mismatch::SecondSwitch(record) => refuse(format_args!(
                "the mate changes more than once, again at read {record}"
            )),
            Mismatch::LongerSecond(first) => refuse(format_args!(
                "its second block has more than the {first} reads of the first"
            )),
        }
    }
}

fn refuse(reason: fmt::Arguments<'_>) -> anyhow::Error {
    Condition::InvalidInput.with_message(format_args!(
        "the reads do not consist of joined mates, which are two equal blocks with one mate each: {reason}"
    ))
}

/// The mate in a FASTQ header, from the suffix `/1` or `/2` of the read name.
/// ENA puts its own name first and the original one after it.
pub(crate) fn header_mate(header: &[u8]) -> Option<u64> {
    header
        .split(u8::is_ascii_whitespace)
        .filter(|token| !token.is_empty())
        .take(2)
        .find_map(|token| match token {
            [.., b'/', mate @ (b'1' | b'2')] => Some(u64::from(mate - b'0')),
            _ => None,
        })
}

/// What a run's layout was declared to be, what its reads show and what was used.
#[derive(Debug, Clone, serde::Serialize)]
pub(crate) struct Library {
    pub declared_layout: String,
    pub layout_used: &'static str,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub detected: Option<JoinedMates>,
    #[serde(flatten)]
    pub taken_from_reads: Option<Facts>,
}

/// Why RNAA did not use the declared layout.
#[derive(Debug, Clone, serde::Serialize)]
pub(crate) struct Facts {
    rule: LayoutRule,
    reads_per_spot: Option<u32>,
    mean_read_lengths: Vec<f64>,
}

impl From<&LayoutChange> for Facts {
    fn from(change: &LayoutChange) -> Self {
        Self {
            rule: change.rule,
            reads_per_spot: change.evidence.reads_per_spot,
            mean_read_lengths: change.evidence.mean_read_lengths.clone(),
        }
    }
}

impl Library {
    /// `None` for a run that has its declared layout and no joined mates.
    pub fn new(
        db: &Database,
        run: &RunRecord,
        detected: Option<JoinedMates>,
        change: Option<&LayoutChange>,
    ) -> Result<Option<Self>> {
        if detected.is_none() && change.is_none() {
            return Ok(None);
        }
        Ok(Some(Self {
            declared_layout: db
                .run_metadata_value(&run.run_accession, RunRecord::DECLARED_LAYOUT)?
                .unwrap_or_else(|| run.library_layout.to_string()),
            layout_used: run.library_layout.as_str(),
            detected,
            taken_from_reads: change.map(Facts::from),
        }))
    }
}

/// Joined mates that are counted as single reads give two fragments per pair.
pub(crate) fn warn_single(run: &str, joined: JoinedMates) {
    tracing::warn!(
        run,
        "{joined}. As SINGLE, each fragment is counted twice and strand-specific counts have no meaning; library_layout = PAIRED_JOINED pairs the reads"
    );
}

/// Reads of both mates that cannot be paired, used as single reads.
pub(crate) fn warn_mixed(run: &str) {
    tracing::warn!(
        run,
        "its reads are stored in two places of the spots, as mates 1 and 2 are, but not in two equal blocks. Each is counted as a fragment of its own, and strand-specific counts have no meaning"
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    fn blocks(labels: &[u64]) -> Result<MateBlocks, Mismatch> {
        let mut blocks = MateBlocks::default();
        for &label in labels {
            blocks.push((label != 0).then_some(label))?;
        }
        Ok(blocks)
    }

    #[test]
    fn only_two_equal_labelled_blocks_are_joined_mates() {
        for (labels, mate) in [([1, 1, 2, 2], 1), ([2, 2, 1, 1], 2)] {
            let joined = blocks(&labels).unwrap().require().unwrap();
            assert_eq!((joined.first_block_mate, joined.reads_per_mate), (mate, 2));
            assert_eq!(joined.block_mates()[0] + 1, usize::from(mate));
        }
        for (labels, reason) in [
            (&[1, 1, 2][..], "blocks have 2 and 1 reads"),
            (&[1, 1], "blocks have 2 and 0 reads"),
            (&[], "blocks have 0 and 0 reads"),
        ] {
            let error = blocks(labels).unwrap().require().unwrap_err().to_string();
            assert!(error.contains(reason), "{error}");
        }
        assert_eq!(blocks(&[1, 2, 2]).unwrap_err(), Mismatch::LongerSecond(1));
        assert_eq!(
            blocks(&[1, 1, 2, 1]).unwrap_err(),
            Mismatch::SecondSwitch(4)
        );
        assert_eq!(blocks(&[1, 0]).unwrap_err(), Mismatch::Unlabelled(2));
    }

    #[test]
    fn mate_labels_come_from_either_name_in_a_header() {
        for (header, mate) in [
            ("@SRR12513944.1 1/1\n", Some(1)),
            ("@SRR12513951.61515353 61515353/2\r\n", Some(2)),
            ("@CL100/2 comment", Some(2)),
            ("@SRR1.1 HWI:1:2 length=100/1", None),
            ("@SRR1.1", None),
            ("@SRR1.1 1/3", None),
        ] {
            assert_eq!(header_mate(header.as_bytes()), mate, "{header}");
        }
    }
}
