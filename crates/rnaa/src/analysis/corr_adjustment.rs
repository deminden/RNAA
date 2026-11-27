//! Adjustment inspects and executes under independent shared reservations.
use crate::context::{ProjectCtx, StageCtx};
use anyhow::{Context, Result};
use rnaa_stages::matrix_io::MatrixReadAdmission;
use rnaa_stages::{
    analysis_request::FrozenCorrelationRequest,
    corr::{adjust_matrix, preflight_adjustment},
};
use rnaa_storage::{error::Condition, resources::ResourceRequest};
use std::path::{Path, PathBuf};

pub(super) fn adjust(
    ctx: StageCtx<'_>,
    matrix: &Path,
    sheet: &Path,
    frozen: &FrozenCorrelationRequest,
    resident_bytes: u64,
) -> Result<(PathBuf, Option<usize>)> {
    let StageCtx {
        project: ProjectCtx { paths, db, config },
        resources,
        fence,
    } = ctx;
    let schema = &config.metadata;
    // The matrix inspection and adjustment plans each include process memory.
    let request_memory = frozen.decoded_memory_bytes();
    let overhead = request_memory
        .checked_add(resident_bytes)
        .context("adjustment overhead overflow")?;
    let (inspection, matrix_source) = super::inputs::admit_matrix_inspection(
        ctx,
        MatrixReadAdmission::capture(matrix)?,
        "adjust-inspect",
        "MATRIX",
        overhead,
        "adjustment inspection memory overflow",
    )?;
    let plan = {
        let request = frozen.load_checked(fence)?;
        let model = request.correlation_design();
        let plan = preflight_adjustment(&matrix_source, sheet, model, schema, fence)?;
        if plan.genes() < 2 {
            return Err(Condition::InvalidInput
                .with_message("correlation requires at least two genes and two samples"));
        }
        plan.verify_metadata_witness(&request.inputs)?;
        if !request.correlation_selects_genes() {
            let matrices = request.inputs.iter().filter(|input| input.kind == "MATRIX");
            let expected = rnaa_runtime::at_most_one(matrices, || {
                anyhow::anyhow!("correlation request has ambiguous matrix witnesses")
            })?
            .context("correlation request is missing its matrix witness")?;
            plan.verify_matrix_witness(expected)?;
        }
        plan
    };
    let memory = plan
        .memory_bytes()
        .checked_add(overhead)
        .context("adjustment execution memory overflow")?;
    let details = serde_json::json!({
        "model":"correlation-adjustment-v1", "memory_bytes":memory,
        "request_memory_bytes":request_memory,
        "matrix_output_bytes":plan.matrix_output_bytes(), "model_output_bytes":plan.model_output_bytes(),
        "output_bytes":plan.output_bytes(),
    });
    db.append_event(
        "corr",
        None,
        "adjustment resources planned",
        details.clone(),
    )?;
    drop(inspection);
    let _adjustment = resources
        .reserve(
            "adjust",
            ResourceRequest::on_disk(1, memory, paths.corr_dir.clone(), plan.output_bytes()),
            fence,
        )
        .context("correlation adjustment admission failed")?;
    db.append_event("corr", None, "adjustment resources admitted", details)?;
    let request = frozen.load_checked(fence)?;
    let design = request.correlation_design();
    let adjusted = adjust_matrix(&plan, design, schema, paths, fence)?;
    let degrees = design
        .map(|design| {
            rnaa_analysis::correlation::statistics::degrees_of_freedom(
                design.samples.len(),
                Some(design),
            )
        })
        .transpose()?;
    fence.poll()?;
    Ok((adjusted, degrees))
}

#[cfg(test)]
mod tests;
