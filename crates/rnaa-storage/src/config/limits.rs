//! What counts must reach before they are analysed.
use serde::{Deserialize, Serialize};

/// `[qc]`. Technical runs of one biological sample are added up for an analysis, so that
/// the limits are asked of their sum.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct CountLimits {
    /// Fragments (read pairs or single reads) that map to the reference.
    pub min_mapped_fragments: u64,
    /// Mapped part of all fragments that were left after trimming, from 0 to 1.
    pub min_mapped_share: f64,
    /// Ask them of each run instead. A run that fails is left out of its sample.
    pub each_run: bool,
}

impl CountLimits {
    pub fn is_default(&self) -> bool {
        *self == Self::default()
    }

    /// Whether any counts can fail.
    pub fn are_set(&self) -> bool {
        self.min_mapped_fragments > 0 || self.min_mapped_share > 0.0
    }

    pub fn validate(&self) -> anyhow::Result<()> {
        if !(0.0..=1.0).contains(&self.min_mapped_share) {
            anyhow::bail!("qc.min_mapped_share must be from 0 to 1");
        }
        Ok(())
    }
}
