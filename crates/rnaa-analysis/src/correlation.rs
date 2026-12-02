//! Correlation method names and feature-gated numerical routines.
#[cfg(feature = "kernels")]
mod kernels;
#[cfg(feature = "kernels")]
pub use kernels::Prepared;
#[cfg(feature = "kernels")]
pub mod statistics;
#[cfg(feature = "kernels")]
pub mod top_k;

use anyhow::{Result, anyhow};
use serde::{Deserialize, Serialize};
use std::{
    fmt::{Display, Formatter},
    str::FromStr,
};

#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq, clap::ValueEnum)]
pub enum CorrelationMethod {
    Pearson,
    Spearman,
    Kendall,
    Bicor,
    Hellcor,
    GaussianRank,
    Dcor,
    Xi,
}

impl Display for CorrelationMethod {
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        let value = clap::ValueEnum::to_possible_value(self).ok_or(std::fmt::Error)?;
        f.write_str(value.get_name())
    }
}

impl FromStr for CorrelationMethod {
    type Err = anyhow::Error;

    fn from_str(value: &str) -> Result<Self> {
        clap::ValueEnum::from_str(value, true)
            .map_err(|_| anyhow!("unsupported correlation method: {value}"))
    }
}
