//! In-memory DESeq2 fitting and result policies over the pinned engine.

#[cfg(feature = "kernels")]
pub mod fitting;
#[cfg(feature = "kernels")]
pub mod results;
pub mod stagewise;
pub mod warnings;

use serde::{Deserialize, Serialize};

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, clap::ValueEnum)]
#[serde(rename_all = "kebab-case")]
pub enum LfcAlternative {
    #[default]
    GreaterAbs,
    LessAbs,
    Greater,
    Less,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct WaldThreshold {
    pub log2_fold_change: f64,
    #[serde(default)]
    pub alternative: LfcAlternative,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, clap::ValueEnum)]
#[serde(rename_all = "lowercase")]
pub enum LfcShrinkage {
    Ashr,
}
