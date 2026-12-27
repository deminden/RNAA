//! Library layouts that disagree with the reads, and layouts taken from the reads.
use crate::LibraryLayout;
use serde::{Deserialize, Serialize};

/// `SINGLE`, `PAIRED` or `PAIRED_JOINED`, as in metadata tables.
mod name {
    use super::LibraryLayout;
    use serde::{Deserialize, Deserializer, Serializer, de::Error};

    pub fn serialize<S: Serializer>(
        layout: &LibraryLayout,
        serializer: S,
    ) -> Result<S::Ok, S::Error> {
        serializer.serialize_str(layout.as_str())
    }

    pub fn deserialize<'de, D: Deserializer<'de>>(
        deserializer: D,
    ) -> Result<LibraryLayout, D::Error> {
        let name = String::deserialize(deserializer)?;
        name.parse().map_err(D::Error::custom)
    }
}

/// The declared layout and what the reads look like.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LayoutEvidence {
    #[serde(with = "name")]
    pub declared_layout: LibraryLayout,
    /// Biological reads. Reads that an archive marks as technical do not count.
    pub reads_per_spot: Option<u32>,
    /// In bases, for each biological read of a spot.
    pub mean_read_lengths: Vec<f64>,
}

// Means of finite counts, so there is no NaN.
impl Eq for LayoutEvidence {}

impl LayoutEvidence {
    pub fn new(declared: LibraryLayout) -> Self {
        Self {
            declared_layout: declared,
            reads_per_spot: None,
            mean_read_lengths: Vec::new(),
        }
    }

    /// Reads of one spot, from the number and the bases of each of them.
    pub fn with_reads(mut self, reads: impl IntoIterator<Item = (u64, u64)>) -> Self {
        let mean =
            |(reads, bases): (u64, u64)| (bases as f64 / reads.max(1) as f64 * 10.0).round() / 10.0;
        self.mean_read_lengths = reads.into_iter().map(mean).collect();
        self.reads_per_spot = Some(self.mean_read_lengths.len() as u32);
        self
    }

    /// Whether the second read is long enough to be the other mate of the first.
    /// Barcodes, molecular identifiers and index reads are shorter.
    pub fn similar_lengths(&self) -> bool {
        let lengths = self.mean_read_lengths.iter().copied();
        let shorter = lengths.clone().fold(f64::INFINITY, f64::min);
        shorter >= MIN_MATE_BASES && shorter >= MIN_MATE_SHARE * lengths.fold(0.0, f64::max)
    }
}

/// Shortest mean length of a cDNA mate, in bases.
const MIN_MATE_BASES: f64 = 30.0;
/// and relative to the other mate.
const MIN_MATE_SHARE: f64 = 0.6;

impl std::fmt::Display for LayoutEvidence {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "declared {}", self.declared_layout)?;
        if let Some(reads) = self.reads_per_spot {
            let plural = if reads == 1 { "" } else { "s" };
            write!(f, ", {reads} read{plural} per spot")?;
        }
        if !self.mean_read_lengths.is_empty() {
            let lengths = self.mean_read_lengths.iter().map(f64::to_string);
            let lengths = lengths.collect::<Vec<_>>().join(" and ");
            write!(f, ", mean length {lengths}")?;
        }
        Ok(())
    }
}

/// Why a run is not used with its declared layout.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum LayoutRule {
    /// `SINGLE`, but each spot of the archive has two similar biological reads.
    TwoReadsPerSpot,
    /// `PAIRED`, but each spot of the archive has one read and nothing shows joined mates.
    OneReadPerSpot,
    /// `PAIRED`, with all reads of one mate before those of the other.
    JoinedMates,
    /// `SINGLE`, but there is a FASTQ file for each mate.
    TwoFastqFiles,
    /// `PAIRED`, but there is one FASTQ file without joined mates.
    OneFastqFile,
}

impl std::fmt::Display for LayoutRule {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::TwoReadsPerSpot => "two similar reads per spot in the archive",
            Self::OneReadPerSpot => "one read per spot in the archive",
            Self::JoinedMates => "joined mates in one read stream",
            Self::TwoFastqFiles => "one FASTQ file for each mate",
            Self::OneFastqFile => "one FASTQ file without joined mates",
        })
    }
}

/// A layout that RNAA took from the reads, because `extract.layout_mismatch` allows it.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct LayoutChange {
    pub rule: LayoutRule,
    #[serde(flatten)]
    pub evidence: LayoutEvidence,
}

/// What a run needs that failed because of its layout.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct LayoutAdvice {
    #[serde(flatten)]
    pub evidence: LayoutEvidence,
    /// `None` if no layout suits the reads.
    #[serde(with = "optional_name")]
    pub suggested_layout: Option<LibraryLayout>,
}

mod optional_name {
    use super::LibraryLayout;
    use serde::{Deserialize, Deserializer, Serialize, Serializer, de::Error};

    pub fn serialize<S: Serializer>(
        layout: &Option<LibraryLayout>,
        serializer: S,
    ) -> Result<S::Ok, S::Error> {
        layout.map(LibraryLayout::as_str).serialize(serializer)
    }

    pub fn deserialize<'de, D: Deserializer<'de>>(
        deserializer: D,
    ) -> Result<Option<LibraryLayout>, D::Error> {
        let name = Option::<String>::deserialize(deserializer)?;
        name.map(|name| name.parse().map_err(D::Error::custom))
            .transpose()
    }
}

/// The declared layout does not fit the reads.
#[derive(Debug, thiserror::Error)]
#[error("{message}")]
pub struct LayoutMismatch {
    pub message: String,
    pub advice: LayoutAdvice,
    /// The rule that would give the suggested layout.
    pub rule: Option<LayoutRule>,
}

impl LayoutMismatch {
    /// An error that names `library_layout` as the setting to change.
    pub fn into_error(self) -> anyhow::Error {
        use crate::error::{Condition, Need, needs, tag};
        let error = tag(anyhow::Error::new(self), Condition::InvalidInput);
        needs(error, Need::Setting("library_layout"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::error::{Condition, Failure, FailureClass, condition};

    fn reads(lengths: &[u64]) -> LayoutEvidence {
        LayoutEvidence::new(LibraryLayout::Single)
            .with_reads(lengths.iter().map(|length| (10, 10 * length)))
    }

    #[test]
    fn only_long_and_similar_reads_can_be_mates() {
        for (lengths, similar) in [
            ([121, 136], true),
            ([150, 150], true),
            ([90, 150], true),
            ([89, 150], false),
            ([100, 8], false),
            ([28, 91], false),
            ([29, 30], false),
        ] {
            assert_eq!(reads(&lengths).similar_lengths(), similar, "{lengths:?}");
        }
    }

    #[test]
    fn a_mismatch_keeps_its_facts_in_the_recorded_failure() -> anyhow::Result<()> {
        let evidence = LayoutEvidence::new(LibraryLayout::Single).with_reads([(3, 364), (3, 408)]);
        assert_eq!(
            evidence.to_string(),
            "declared SINGLE, 2 reads per spot, mean length 121.3 and 136"
        );
        let error = LayoutMismatch {
            message: "two reads".into(),
            advice: LayoutAdvice {
                evidence,
                suggested_layout: Some(LibraryLayout::Paired),
            },
            rule: Some(LayoutRule::TwoReadsPerSpot),
        }
        .into_error()
        .context("extraction failed");
        assert_eq!(condition(&error), Some(Condition::InvalidInput));
        let failure = Failure::of(&error);
        assert_eq!(failure.class, FailureClass::NeedsSetting);
        let json = serde_json::to_value(&failure)?;
        assert_eq!(
            json["layout"],
            serde_json::json!({
                "declared_layout": "SINGLE", "reads_per_spot": 2,
                "mean_read_lengths": [121.3, 136.0], "suggested_layout": "PAIRED"
            })
        );
        assert_eq!(serde_json::from_value::<Failure>(json)?, failure);
        Ok(())
    }
}
