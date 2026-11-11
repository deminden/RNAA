//! Correlation output-mode parsing. Gene selection is an admitted stage.
use anyhow::{Context, Result, bail};
use rnaa_core::model::OutputMode;
use rnaa_core::{
    Database, ManifestArtifact, ProjectPaths,
    resources::{DiskRequest, ExecutionResources, ResourceRequest},
};
use rnaa_stages::corr::{
    GeneSelectionPlan, preflight_gene_selection_checked, select_genes_with_plan_checked,
};
use std::path::{Path, PathBuf};

pub(crate) fn parse_output_mode(spec: &str) -> Result<OutputMode> {
    let normalized = spec.trim().to_ascii_lowercase();
    if normalized == "dense" {
        return Ok(OutputMode::Dense);
    }
    if let Some(value) = normalized.strip_prefix("edges:topk=") {
        let k = value
            .parse::<usize>()
            .with_context(|| format!("invalid topk value in output spec '{spec}'"))?;
        return Ok(OutputMode::TopK { k: k.max(1) });
    }
    if let Some(value) = normalized.strip_prefix("edges:threshold=") {
        let min_abs_r = value
            .parse::<f64>()
            .with_context(|| format!("invalid threshold value in output spec '{spec}'"))?;
        return Ok(OutputMode::Threshold { min_abs_r });
    }
    bail!(
        "unsupported output spec '{}'; expected dense | edges:topk=N | edges:threshold=R",
        spec
    )
}

pub(crate) fn materialize_geneset_matrix(
    paths: &ProjectPaths,
    input_matrix: &Path,
    geneset: &str,
    resources: &ExecutionResources,
    db: &Database,
    inputs: &[ManifestArtifact],
) -> Result<PathBuf> {
    if !GeneSelectionPlan::needed(geneset) {
        return Ok(input_matrix.to_path_buf());
    }
    let inspection = resources.reserve(
        "selection-inspect",
        ResourceRequest {
            cpu_threads: 1,
            memory_bytes: 64 * 1024 * 1024,
            disks: vec![],
        },
        &|| db.check_job(),
    )?;
    let plan = preflight_gene_selection_checked(input_matrix, geneset, &|| db.check_job())?
        .context("gene selection requires a plan")?;
    plan.verify_input_witnesses(inputs)?;
    db.append_event("corr", None, "selection resources planned", serde_json::json!({
        "model":"correlation-selection-v1", "memory_bytes":plan.memory_bytes(), "output_bytes":plan.output_bytes(),
    }))?;
    drop(inspection);
    let output = paths.corr_dir.join("selected_matrix.tsv");
    let _selection = resources
        .reserve(
            "select",
            ResourceRequest {
                cpu_threads: 1,
                memory_bytes: plan.memory_bytes(),
                disks: if plan.output_bytes() == 0 {
                    vec![]
                } else {
                    vec![DiskRequest {
                        path: paths.corr_dir.clone(),
                        bytes: plan.output_bytes(),
                    }]
                },
            },
            &|| db.check_job(),
        )
        .context("correlation selection admission failed")?;
    db.append_event("corr", None, "selection resources admitted", serde_json::json!({
        "model":"correlation-selection-v1", "memory_bytes":plan.memory_bytes(), "output_bytes":plan.output_bytes(),
    }))?;
    // The execution parser enforces the admitted shape before allocation and
    // verifies the actual consumed matrix/gene-file witnesses before output.
    select_genes_with_plan_checked(&plan, geneset, &output, &|| db.check_job())
}

#[cfg(test)]
mod tests;
