//! Witness and bound model inputs before allocating headers or metadata tables.
mod plan;
mod prepare;
mod read;
mod table;
pub use table::{CorrelationHeaderPlan, MetadataInputPlan};
pub const CORRELATION_INPUT_CONTRACT_VERSION: u32 = 1;
pub use plan::{
    CorrelationModelInputPlan, preflight_model_inputs_checked,
    preflight_model_inputs_read_source_checked,
};
pub use prepare::CorrelationModelPreparationPlan;
pub(super) use read::load_samplesheet;
pub use read::{
    prepare_residualization_read_source_with_plan_checked,
    prepare_residualization_with_plan_checked, read_correlation_samples_checked,
};

#[cfg(test)]
mod tests;
