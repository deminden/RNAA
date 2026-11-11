//! Adjustment consumes an already frozen design under an explicit input/output plan.
mod plan;
mod run;
pub use plan::{AdjustmentPlan, preflight_adjustment_checked};
pub use run::adjust_matrix_with_plan_checked;
#[cfg(test)]
mod tests;
