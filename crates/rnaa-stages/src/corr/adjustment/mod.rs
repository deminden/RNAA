//! Adjustment consumes an already frozen design under an explicit input/output plan.
mod plan;
mod run;
pub use plan::{AdjustmentPlan, preflight_adjustment};
pub use run::adjust_matrix;
#[cfg(test)]
mod tests;
