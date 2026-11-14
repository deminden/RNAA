//! Plan native expansion without keeping decoded tables across admission waits.
use super::{CorrelationModelInputPlan, read};
use crate::design::{CorrelationModelLimits, ModelExpansionEstimate, PreparedDesign};
use crate::matrix_source::MatrixSource;
use anyhow::{Context, Result, bail};
use rnaa_core::{
    metadata::{FrozenMetadata, MetadataConfig},
    util::json_pretty_encoding_checked,
};

#[derive(Debug, Clone, PartialEq, Eq, serde::Serialize)]
pub struct CorrelationModelPreparationPlan {
    inputs: CorrelationModelInputPlan,
    configuration: String,
    expansion: ModelExpansionEstimate,
}
impl CorrelationModelPreparationPlan {
    pub fn input_plan(&self) -> &CorrelationModelInputPlan {
        &self.inputs
    }
    /// Caller must admit inputs.input_memory_bytes() plus configuration memory.
    /// All decoded planning data is released before this scalar plan returns.
    pub fn capture_checked(
        inputs: &CorrelationModelInputPlan,
        formula: &str,
        schema: &MetadataConfig,
        limits: CorrelationModelLimits,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Self> {
        Self::capture_read_source_checked(
            inputs,
            MatrixSource::Original(&inputs.matrix),
            formula,
            schema,
            limits,
            check,
        )
    }
    pub fn capture_read_source_checked(
        inputs: &CorrelationModelInputPlan,
        source: MatrixSource<'_>,
        formula: &str,
        schema: &MetadataConfig,
        limits: CorrelationModelLimits,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Self> {
        inputs.verify_read_source(source)?;
        let mut work = source.inspection_request()?;
        work.memory_bytes = work
            .memory_bytes
            .checked_add(inputs.input_memory_bytes())
            .context("correlation planning and decoder memory overflow")?;
        source.validate_work(work)?;
        limits.validate_source(formula)?;
        let remaining = limits
            .max_expansion_bytes
            .checked_sub(inputs.input_memory_bytes())
            .context("correlation model inputs exceed their declared memory allowance")?;
        let samples = read::read_samples_source(source, inputs.header, check)?;
        let metadata = read::read_metadata(&inputs.metadata, inputs.table, check)?;
        let (headers, rows) = super::super::residualize::model_table(&samples, &metadata)?;
        check()?;
        let frozen = FrozenMetadata::resolve(&headers, &rows, formula, schema)?;
        let expansion = CorrelationModelLimits {
            max_expansion_bytes: remaining,
        }
        .preflight(formula, &frozen, samples.len(), check)?;
        inputs.verify_sources_checked(check)?;
        source.verify(check)?;
        Ok(Self {
            inputs: inputs.clone(),
            configuration: json_pretty_encoding_checked(&(formula, schema), check)?.sha256,
            expansion,
        })
    }
    pub fn expansion(&self) -> ModelExpansionEstimate {
        self.expansion
    }
    pub fn input_memory_bytes(&self) -> u64 {
        self.inputs.input_memory_bytes()
    }
    pub fn prepare_checked(
        &self,
        formula: &str,
        schema: &MetadataConfig,
        check: &impl Fn() -> Result<()>,
    ) -> Result<PreparedDesign> {
        self.prepare_read_source_checked(
            MatrixSource::Original(&self.inputs.matrix),
            formula,
            schema,
            check,
        )
    }
    pub fn prepare_read_source_checked(
        &self,
        source: MatrixSource<'_>,
        formula: &str,
        schema: &MetadataConfig,
        check: &impl Fn() -> Result<()>,
    ) -> Result<PreparedDesign> {
        if json_pretty_encoding_checked(&(formula, schema), check)?.sha256 != self.configuration {
            bail!("correlation model configuration changed after preparation planning");
        }
        let maximum = self
            .input_memory_bytes()
            .checked_add(self.expansion.memory_bytes)
            .context("correlation model preparation estimate overflow")?;
        super::prepare_residualization_read_source_with_plan_checked(
            &self.inputs,
            source,
            formula,
            schema,
            CorrelationModelLimits {
                max_expansion_bytes: maximum,
            },
            check,
        )
    }
}
