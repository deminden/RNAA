//! Witness and bound model inputs before allocating headers or metadata tables.
mod plan;
mod prepare;
mod read;
mod table;
pub use table::{CorrelationHeaderPlan, MetadataInputPlan};
pub const CORRELATION_INPUT_CONTRACT_VERSION: u32 = 1;
pub use plan::{CorrelationModelInputPlan, preflight_model_inputs};
pub use prepare::CorrelationModelPreparationPlan;
pub use read::prepare_residualization;

#[cfg(test)]
mod tests;
