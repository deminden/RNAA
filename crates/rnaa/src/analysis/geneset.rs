//! Correlation output-mode parsing. Gene selection is an admitted stage.
use anyhow::{Context, Result, bail};
use rnaa_core::model::OutputMode;
use rnaa_core::{
    Database, ManifestArtifact, ProjectPaths,
    resources::{DiskRequest, ExecutionResources, ResourceRequest},
};
use rnaa_stages::corr::{
    GeneSelectionPlan, preflight_gene_selection_annotated_checked, select_genes_with_plan_checked,
};
use rnaa_stages::matrix_io::{self, MatrixReadAdmission};
use std::path::{Path, PathBuf};
mod converted;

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
) -> Result<(PathBuf, Option<ManifestArtifact>)> {
    if !GeneSelectionPlan::needed(geneset) {
        return Ok((input_matrix.to_path_buf(), None));
    }
    if let Some(selected) =
        converted::try_select(paths, input_matrix, geneset, resources, db, inputs)?
    {
        return Ok(selected);
    }
    let admission = MatrixReadAdmission::capture(input_matrix)?;
    let inspection = resources.reserve("selection-inspect", admission.request()?, &|| {
        db.check_job()
    })?;
    let source = admission.snapshot_checked("MATRIX", &|| db.check_job())?;
    let annotation = if geneset.trim().starts_with("biotype:") {
        let mut sources = inputs.iter().filter(|input| input.kind == "ANNOTATION");
        let source = sources.next();
        if sources.next().is_some() {
            bail!("biotype selection has ambiguous annotation witnesses");
        }
        source
    } else {
        None
    };
    let plan = preflight_gene_selection_annotated_checked(&source, annotation, geneset, &|| {
        db.check_job()
    })?
    .context("gene selection requires a plan")?;
    plan.verify_input_witnesses(inputs)?;
    db.append_event("corr", None, "selection resources planned", serde_json::json!({
        "model":"correlation-selection-v1", "memory_bytes":plan.memory_bytes(), "output_bytes":plan.output_bytes(),
    }))?;
    drop(inspection);
    let output = paths.corr_dir.join("selected_matrix.h5");
    let _selection = resources
        .reserve(
            "select",
            ResourceRequest {
                cpu_threads: 1,
                memory_bytes: plan.memory_bytes(),
                disks: {
                    let mut disks = matrix_io::scratch_disks(plan.matrix_input());
                    if plan.output_bytes() > 0 {
                        disks.push(DiskRequest {
                            path: paths.corr_dir.clone(),
                            bytes: plan.output_bytes(),
                        });
                    }
                    disks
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
    let selected = select_genes_with_plan_checked(&plan, geneset, &output, &|| db.check_job())?;
    let witness = (selected == output)
        .then(|| {
            ManifestArtifact::snapshot_checked("SELECTED_MATRIX", &selected, || db.check_job())
        })
        .transpose()?;
    Ok((selected, witness))
}

#[cfg(test)]
mod tests;
