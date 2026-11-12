//! Bounded, content-verified correlation sidecars retain original TSV semantics.
mod plan;
pub(super) use plan::InputTable;
mod read;
#[cfg(test)]
mod tests;
mod write;
use super::io_budget::OutputBudget;
use anyhow::{Context, Result, bail};
pub use plan::{CorrelationAnnotationPlan, preflight_correlation_annotations_checked};
use std::path::PathBuf;

/// The caller retains its resource claim through completion or failure.
pub fn annotate_correlation_with_plan_checked(
    plan: &CorrelationAnnotationPlan,
    check: &(impl Fn() -> Result<()> + Sync),
) -> Result<Vec<PathBuf>> {
    check()?;
    let annotations = read::load(&plan.annotation, check).with_context(|| {
        format!(
            "failed to read gene annotation {}",
            plan.annotation.source.path
        )
    })?;
    let budget = OutputBudget::new(plan.output_bytes(), "correlation annotation");
    let mut outputs = Vec::new();
    for table in &plan.targets {
        check()?;
        write::annotate(table, &annotations, &budget, check)?;
        outputs.push(table.output.clone());
    }
    for input in
        std::iter::once(&plan.annotation).chain(plan.targets.iter().map(|target| &target.input))
    {
        if !input.source.matches_file_checked(check)? {
            bail!("correlation annotation input changed during execution");
        }
    }
    check()?;
    Ok(outputs)
}
