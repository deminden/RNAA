//! Plan native expansion without keeping decoded tables across admission waits.
use super::{CorrelationModelInputPlan, read};
use anyhow::{Context, Result};
use rnaa_analysis::design::{CorrelationModelLimits, ModelExpansionEstimate};
use rnaa_storage::{
    Fence,
    error::Condition,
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
    pub fn capture_checked(
        inputs: &CorrelationModelInputPlan,
        formula: &str,
        schema: &MetadataConfig,
        limits: CorrelationModelLimits,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        limits.validate_source(formula)?;
        let remaining = limits
            .max_expansion_bytes
            .checked_sub(inputs.input_memory_bytes())
            .context("correlation model inputs exceed their declared memory allowance")?;
        let read::ModelTable {
            samples,
            headers,
            rows,
        } = read::read_model(inputs, fence)?;
        fence.poll()?;
        let frozen = FrozenMetadata::resolve(&headers, &rows, formula, schema)?;
        let expansion = CorrelationModelLimits {
            max_expansion_bytes: remaining,
        }
        .preflight(formula, &frozen, samples.len(), fence)?;
        inputs.verify_sources_checked(fence)?;
        Ok(Self {
            inputs: inputs.clone(),
            configuration: json_pretty_encoding_checked(&(formula, schema), fence)?.sha256,
            expansion,
        })
    }
    pub fn expansion(&self) -> ModelExpansionEstimate {
        self.expansion
    }
    pub fn input_memory_bytes(&self) -> u64 {
        self.inputs.input_memory_bytes()
    }
    pub(crate) fn admitted_limits(
        &self,
        formula: &str,
        schema: &MetadataConfig,
        fence: &Fence<'_>,
    ) -> Result<CorrelationModelLimits> {
        if json_pretty_encoding_checked(&(formula, schema), fence)?.sha256 != self.configuration {
            return Err(Condition::InputChanged.with_message(
                "correlation model configuration changed after preparation planning",
            ));
        }
        let maximum = self
            .input_memory_bytes()
            .checked_add(self.expansion.memory_bytes)
            .context("correlation model preparation estimate overflow")?;
        Ok(CorrelationModelLimits {
            max_expansion_bytes: maximum,
        })
    }
}
