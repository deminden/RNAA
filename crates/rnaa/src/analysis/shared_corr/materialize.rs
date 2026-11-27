//! Rebuild local metadata and provenance around copied correlation science.
use super::*;
use anyhow::bail;
use rnaa_stages::analysis_request::{AnalysisRequest, CorrOptions, required_input};
use rnaa_stages::corr::ProducedTables;
use rnaa_storage::{ManifestArtifact, model::ArtifactKind, util::write_json_pretty_fenced};

pub(in crate::analysis) fn materialize(
    ctx: StageCtx<'_>,
    source: &SharedResult,
    admission: &CopyAdmission,
    copy: CopyRequest<'_, CorrOptions>,
    contract: &Contract,
    payload: &std::path::Path,
) -> Result<ProducedTables> {
    let ProjectCtx { paths, db, config } = ctx.project;
    let fence = ctx.fence;
    let request = copy.request;
    let layout = SourcePaths::new(source);
    let directory = paths.corr_project_dir(db.project_id());
    std::fs::create_dir_all(&directory)?;
    let source_data = contract.data_outputs(&layout.corr, &source.head().subject);
    let mut outputs: Vec<_> = contract
        .data_outputs(&paths.corr_dir, db.project_id())
        .collect();
    let mut witnesses = Vec::new();
    for ((_, from), (_, to)) in source_data.zip(&outputs) {
        witnesses.push(source.copy_path(&from, to, fence)?);
    }
    if let Some(selected) = layout.selected(source) {
        let mut selected = source.copy_path(
            std::path::Path::new(&selected.path),
            &paths.corr_dir.join("selected_matrix.h5"),
            fence,
        )?;
        selected.kind = "SELECTED_MATRIX".into();
        witnesses.push(selected);
    }
    if contract.residualize {
        let model = request
            .correlation_design()
            .context("shared residualization requires its frozen model")?;
        if model.purpose != rnaa_stages::design::Purpose::Correlation
            || model.formula != config.corr.model
        {
            bail!("shared residualization model differs from current settings");
        }
        let path = paths.corr_dir.join("model_design.json");
        write_json_pretty_fenced(
            &path,
            &model.contract_view(&config.metadata),
            Some(admission.cap),
            fence,
        )?;
        outputs.push((ArtifactKind::Manifest, path));
    }
    if contract.modules {
        let module = module_manifest(
            ctx, source, &layout, request, admission, payload, &witnesses,
        )?;
        outputs.push((ArtifactKind::Manifest, module.path.clone().into()));
        witnesses.push(module);
    }
    let mut manifest = super::super::reuse::shared_receipt(
        source,
        &layout.manifest,
        &payload.join("support/shared_corr_source.json"),
        "SHARED_CORR_SOURCE",
        db.project_id(),
        fence,
    )?;
    manifest.output_artifacts.clear();
    manifest.notes=vec!["Verified complete correlation science reused across projects. Current local metadata/schema and input lineage authorize publication; threads, limits and resource_estimate describe the producer. The shared_result origin and sealed source receipt preserve original execution observations.".into()];
    let path = paths.manifest_path("corr", db.project_id());
    std::fs::create_dir_all(
        path.parent()
            .context("correlation manifest has no directory")?,
    )?;
    witnesses.push(copy.publish_manifest(ctx, source, admission, manifest, &path)?);
    outputs.push((ArtifactKind::Manifest, path));
    Ok(ProducedTables { outputs, witnesses })
}
/// The module manifest re-issued for this project around copied tables.
fn module_manifest(
    ctx: StageCtx<'_>,
    source: &SharedResult,
    layout: &SourcePaths,
    request: &AnalysisRequest<CorrOptions>,
    admission: &CopyAdmission,
    payload: &std::path::Path,
    witnesses: &[ManifestArtifact],
) -> Result<ManifestArtifact> {
    let ProjectCtx { paths, db, .. } = ctx.project;
    let fence = ctx.fence;
    let directory = paths.corr_project_dir(db.project_id());
    let original = layout.directory.join("module_fgsea_manifest.json");
    let mut manifest = super::super::reuse::shared_receipt(
        source,
        &original,
        &payload.join("support/shared_module_source.json"),
        "SHARED_CORR_SOURCE",
        db.project_id(),
        fence,
    )?;
    let copied = |kind: &str, path: &std::path::Path| {
        let mut file = witnesses
            .iter()
            .find(|file| std::path::Path::new(&file.path) == path)
            .with_context(|| format!("shared module output was not copied: {}", path.display()))?
            .clone();
        file.kind = kind.into();
        Ok::<_, anyhow::Error>(file)
    };
    manifest.input_artifacts = vec![
        copied(
            "ADJUSTED_MATRIX",
            &paths.corr_dir.join("adjusted_matrix.h5"),
        )?,
        required_input(&request.inputs, "PATHWAYS")?.clone(),
    ];
    manifest.output_artifacts = rnaa_stages::corr::MODULE_TABLES
        .into_iter()
        .map(|(_, name)| copied("MODULE_GSEA_OUTPUT", &directory.join(name)))
        .collect::<Result<_>>()?;
    manifest.notes=vec!["Verified complete module tables reused across projects. Inputs and output witnesses are current local evidence; threads, limits, admission and numerical diagnostics are producer observations retained with the sealed source receipt.".into()];
    let path = directory.join("module_fgsea_manifest.json");
    admission.write_manifest(ArtifactKind::Manifest.as_str(), &path, &manifest, fence)
}
