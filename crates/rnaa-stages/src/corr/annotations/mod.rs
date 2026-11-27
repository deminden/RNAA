//! Bounded, content-verified correlation sidecars retain original TSV semantics.
mod plan;
pub(super) use plan::InputTable;
mod read;
#[cfg(test)]
mod tests;
mod write;
use super::io_budget::OutputBudget;
use anyhow::{Context, Result};
pub use plan::{CorrelationAnnotationPlan, preflight_correlation_annotations_checked};
use rnaa_storage::{Fence, model::StageOutput};

/// The caller retains its resource claim through completion or failure.
pub fn annotate_correlation_with_plan_checked(
    plan: &CorrelationAnnotationPlan,
    fence: &Fence<'_>,
) -> Result<Vec<StageOutput>> {
    fence.poll()?;
    let annotations = read::load(&plan.annotation, fence).with_context(|| {
        format!(
            "failed to read gene annotation {}",
            plan.annotation.source.path
        )
    })?;
    let budget = OutputBudget::new(plan.output_bytes(), "correlation annotation");
    let mut outputs = Vec::new();
    for table in &plan.targets {
        fence.poll()?;
        write::annotate(table, &annotations, &budget, fence)?;
        outputs.push((table.artifact_kind, table.output.clone()));
    }
    for input in
        std::iter::once(&plan.annotation).chain(plan.targets.iter().map(|target| &target.input))
    {
        input.source.require_current(
            fence,
            "correlation annotation input changed during execution",
        )?;
    }
    fence.poll()?;
    Ok(outputs)
}
