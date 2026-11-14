//! Adjustment consumes an already frozen design under an explicit input/output plan.
mod plan;
mod run;
pub use plan::{
    AdjustmentPlan, preflight_adjustment_checked, preflight_adjustment_read_source_checked,
    preflight_adjustment_source_checked,
};
pub use run::{adjust_matrix_read_source_with_plan_checked, adjust_matrix_with_plan_checked};
#[cfg(test)]
mod tests;
