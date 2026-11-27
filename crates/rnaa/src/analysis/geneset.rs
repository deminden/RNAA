//! Admit gene selection and bind its output to the correlation run.
use crate::context::{ProjectCtx, StageCtx};
use anyhow::{Context, Result, anyhow};
use rnaa_stages::corr::{preflight_gene_selection, select_genes};
use rnaa_stages::matrix_io::MatrixReadAdmission;
use rnaa_storage::{
    ManifestArtifact, config::ParsedSpec, generations::Generation, model::GeneSet,
    resources::ResourceRequest,
};
use std::path::{Path, PathBuf};

pub(crate) fn materialize_geneset_matrix(
    ctx: StageCtx<'_>,
    input_matrix: &Path,
    geneset: &ParsedSpec<GeneSet>,
    inputs: &[ManifestArtifact],
    generation: Option<&Generation>,
    resident_bytes: u64,
) -> Result<(PathBuf, Option<ManifestArtifact>)> {
    if matches!(geneset.value(), GeneSet::All) {
        return Ok((input_matrix.to_path_buf(), None));
    }
    let StageCtx {
        project: ProjectCtx { paths, db, .. },
        resources,
        fence,
    } = ctx;
    let (inspection, source) = super::inputs::admit_matrix_inspection(
        ctx,
        MatrixReadAdmission::capture(input_matrix)?,
        "selection-inspect",
        "MATRIX",
        resident_bytes,
        "gene selection inspection memory overflow",
    )?;
    let annotation = if matches!(geneset.value(), GeneSet::Biotype(_)) {
        let sources = inputs.iter().filter(|input| input.kind == "ANNOTATION");
        rnaa_runtime::at_most_one(sources, || {
            anyhow!("biotype selection has ambiguous annotation witnesses")
        })?
    } else {
        None
    };
    let plan = preflight_gene_selection(&source, annotation, geneset, fence)?
        .context("gene selection requires a plan")?;
    plan.verify_input_witnesses(inputs)?;
    let memory = plan
        .memory_bytes()
        .checked_add(resident_bytes)
        .context("gene selection memory overflow")?;
    let details = serde_json::json!({
        "model":"correlation-selection-v1", "memory_bytes":memory, "output_bytes":plan.output_bytes(),
    });
    db.append_event("corr", None, "selection resources planned", details.clone())?;
    drop(inspection);
    let output = paths.corr_dir.join("selected_matrix.h5");
    let request = match plan.output_bytes() {
        0 => ResourceRequest::compute(1, memory),
        bytes => ResourceRequest::on_disk(1, memory, paths.corr_dir.clone(), bytes),
    };
    let _selection = resources
        .reserve("select", request, fence)
        .context("correlation selection admission failed")?;
    db.append_event("corr", None, "selection resources admitted", details)?;
    // The execution parser enforces the admitted shape before allocation and
    // verifies the actual consumed matrix/gene-file witnesses before output.
    let selected = select_genes(&plan, &output, fence)?;
    if selected == output
        && let Some(generation) = generation
    {
        generation.protect_payload_files([selected.as_path()], fence)?;
    }
    let witness = (selected == output)
        .then(|| ManifestArtifact::snapshot_checked("SELECTED_MATRIX", &selected, fence))
        .transpose()?;
    Ok((selected, witness))
}

#[cfg(test)]
mod tests;
