//! Adjustment inspects and executes under independent shared reservations.
use anyhow::{Context, Result};
use rnaa_core::{
    AdjustedMatrix, Database, ProjectPaths,
    metadata::MetadataConfig,
    resources::{DiskRequest, ExecutionResources, ResourceRequest},
};
use rnaa_stages::{
    analysis_request::{AnalysisRequest, CorrOptions},
    corr::{adjust_matrix_with_plan_checked, preflight_adjustment_checked},
};
use std::path::Path;

pub(super) fn adjust(
    resources: &ExecutionResources,
    matrix: &Path,
    sheet: &Path,
    request: &AnalysisRequest<CorrOptions>,
    schema: &MetadataConfig,
    paths: &ProjectPaths,
    db: &Database,
) -> Result<AdjustedMatrix> {
    let inspection = resources.reserve(
        "adjust-inspect",
        ResourceRequest {
            cpu_threads: 1,
            memory_bytes: 64 * 1024 * 1024,
            disks: vec![],
        },
        &|| db.check_job(),
    )?;
    let model = request.correlation_design();
    let plan = preflight_adjustment_checked(matrix, sheet, model, schema, &|| db.check_job())?;
    plan.verify_metadata_witness(&request.inputs)?;
    if !request.correlation_selects_genes() {
        let mut matrices = request.inputs.iter().filter(|input| input.kind == "MATRIX");
        let expected = matrices
            .next()
            .context("correlation request is missing its matrix witness")?;
        if matrices.next().is_some() {
            anyhow::bail!("correlation request has ambiguous matrix witnesses");
        }
        plan.verify_matrix_witness(expected)?;
    }
    db.append_event("corr", None, "adjustment resources planned", serde_json::json!({
        "model":"correlation-adjustment-v1", "memory_bytes":plan.memory_bytes(),
        "matrix_output_bytes":plan.matrix_output_bytes(), "model_output_bytes":plan.model_output_bytes(),
        "output_bytes":plan.output_bytes(),
    }))?;
    drop(inspection);
    let _adjustment = resources
        .reserve(
            "adjust",
            ResourceRequest {
                cpu_threads: 1,
                memory_bytes: plan.memory_bytes(),
                disks: vec![DiskRequest {
                    path: paths.corr_dir.clone(),
                    bytes: plan.output_bytes(),
                }],
            },
            &|| db.check_job(),
        )
        .context("correlation adjustment admission failed")?;
    db.append_event("corr", None, "adjustment resources admitted", serde_json::json!({
        "model":"correlation-adjustment-v1", "memory_bytes":plan.memory_bytes(),
        "matrix_output_bytes":plan.matrix_output_bytes(), "model_output_bytes":plan.model_output_bytes(),
        "output_bytes":plan.output_bytes(),
    }))?;
    let mut adjusted =
        adjust_matrix_with_plan_checked(&plan, model, schema, paths, &|| db.check_job())?;
    // Later stages consume by path. Release the ID allocations before their
    // reservation, rather than carrying them into the next admission wait.
    adjusted.genes = Vec::new();
    adjusted.samples = Vec::new();
    Ok(adjusted)
}

#[cfg(test)]
mod tests;
