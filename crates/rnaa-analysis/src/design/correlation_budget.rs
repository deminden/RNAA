//! Bound native formula expansion before allocating terms or numerical designs.
mod names;
mod syntax;
use crate::metadata::FrozenMetadata;
use anyhow::{Context, Result, bail};
use rnaa_runtime::{Fence, error::Condition, json::json_size_checked};

#[derive(Debug, Clone, Copy)]
pub struct CorrelationModelLimits {
    pub max_expansion_bytes: u64,
}
impl Default for CorrelationModelLimits {
    fn default() -> Self {
        Self {
            max_expansion_bytes: 1024 * 1024 * 1024,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize)]
pub struct ModelExpansionEstimate {
    pub terms_bound: u64,
    pub columns_bound: u64,
    /// Maximum bytes in one coefficient name, including a full frame interaction.
    pub coefficient_name_bytes_bound: u64,
    pub memory_bytes: u64,
}

impl CorrelationModelLimits {
    pub fn from_mebibytes(max_memory_mb: usize) -> Result<Self> {
        let bytes = u64::try_from(max_memory_mb)?
            .checked_mul(1024 * 1024)
            .context("model memory limit overflow")?;
        if bytes == 0 {
            bail!("model memory limit must be positive");
        }
        Ok(Self {
            max_expansion_bytes: bytes,
        })
    }
    /// A source/depth contract also protects the native parser's recursion.
    pub fn validate_source(&self, formula: &str) -> Result<()> {
        if self.max_expansion_bytes == 0 {
            bail!("model expansion limit must be positive");
        }
        syntax::validate_source(formula)
    }

    /// An upper bound, not a second scientific formula interpreter. Subtractions,
    /// duplicates and redundant coding are deliberately not simplified. The
    /// pinned engine remains the syntax/semantics validator and actual builder.
    pub fn preflight(
        &self,
        formula: &str,
        metadata: &FrozenMetadata,
        samples: usize,
        fence: &Fence<'_>,
    ) -> Result<ModelExpansionEstimate> {
        self.validate_source(formula)?;
        fence.poll()?;
        let (dimensions, names) =
            syntax::bound(formula, metadata, self.max_expansion_bytes as u128, fence)?;
        let columns = dimensions
            .columns
            .checked_add(1)
            .context("model bound overflow")?;
        let terms = dimensions
            .terms
            .checked_add(1)
            .context("model bound overflow")?;
        let metadata_bytes = json_size_checked(metadata, fence)? as u128;
        let source_bytes = formula.len() as u128;
        let calculate = || -> Option<u128> {
            (4096_u128)
                .checked_add(metadata_bytes.checked_mul(32)?)?
                .checked_add((samples as u128).checked_mul(columns)?.checked_mul(128)?)?
                .checked_add(columns.checked_mul(columns)?.checked_mul(64)?)?
                .checked_add(
                    terms
                        .checked_mul(source_bytes.checked_add(128)?)?
                        .checked_mul(32)?,
                )?
                .checked_add(columns.checked_mul(names)?.checked_mul(8)?)
        };
        let bytes = calculate().context("model expansion estimate overflow")?;
        if bytes > self.max_expansion_bytes as u128 {
            return Err(Condition::ResourceRefused.with_message(format_args!(
                "model expansion estimate {bytes} bytes exceeds its {} byte limit; simplify the formula or raise the configured model memory allowance",
                self.max_expansion_bytes
            )));
        }
        Ok(ModelExpansionEstimate {
            terms_bound: terms.try_into().context("model term bound overflow")?,
            columns_bound: columns.try_into().context("model column bound overflow")?,
            coefficient_name_bytes_bound: names
                .try_into()
                .context("correlation coefficient name bound overflow")?,
            memory_bytes: bytes.try_into().context("model byte bound overflow")?,
        })
    }
}

#[cfg(test)]
mod tests;
