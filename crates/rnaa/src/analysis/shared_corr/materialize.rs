//! Rebuild local metadata and provenance around copied correlation science.
use super::*;
use rnaa_core::{
    ManifestArtifact, StageManifest,
    util::{now_rfc3339, write_json_pretty_checked},
};
use serde_json::{Value, json};

pub(in crate::analysis) fn materialize(
    ctx: crate::context::StageCtx<'_>,
    source: &SharedResult,
    admission: &CopyAdmission,
    frozen: &FrozenCorrelationRequest,
    contract: &Contract,
    payload: &std::path::Path,
) -> Result<(Vec<PathBuf>, Vec<ManifestArtifact>)> {
    let crate::context::StageCtx { paths, db, config } = ctx;
    let request = frozen.load_checked(&|| db.check_job())?;
    request.verify_current_settings(db)?;
    request.verify_inputs_checked(&|| db.check_job())?;
    source.verify_current()?;
    let layout = SourcePaths::new(source);
    let directory = paths.corr_project_dir(db.project_id());
    std::fs::create_dir_all(&directory)?;
    let source_data = contract.data(&layout.corr, &source.head().subject);
    let mut outputs = contract.data(&paths.corr_dir, db.project_id());
    let mut witnesses = Vec::new();
    for (from, to) in source_data.iter().zip(&outputs) {
        source.copy_path(from, to)?;
        let mut witness = source.artifact_path(from)?.clone();
        witness.path = to.display().to_string();
        witnesses.push(witness);
    }
    if let Some(mut selected) = layout.selected(source) {
        source.copy_sealed_file(
            std::path::Path::new(&selected.path),
            &paths.corr_dir.join("selected_matrix.h5"),
        )?;
        selected.path = paths
            .corr_dir
            .join("selected_matrix.h5")
            .display()
            .to_string();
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
        write_json_pretty_checked(
            &path,
            &model.contract_view(&config.metadata),
            Some(admission.cap),
            &|| db.check_job(),
        )?;
        outputs.push(path);
    }
    if contract.modules {
        outputs.push(module_manifest(
            ctx, source, &layout, &request, admission, payload,
        )?);
    }
    let (mut manifest, origin) = receipt(
        source,
        &layout.manifest,
        "shared_corr_source.json",
        payload,
        db,
    )?;
    manifest.id = db.project_id().into();
    manifest.started_at = now_rfc3339();
    manifest.finished_at = now_rfc3339();
    manifest.parameters["execution"] = json!("shared_result_reuse");
    manifest.parameters["shared_result"] = origin;
    manifest.parameters["resource_execution"] =
        serde_json::to_value(admission._reservation.snapshot())?;
    manifest.input_artifacts = request.inputs.clone();
    manifest.output_artifacts.clear();
    manifest.notes=vec!["Verified complete correlation science reused across projects. Current local metadata/schema and input lineage authorize publication; threads, limits and resource_estimate describe the producer. The shared_result origin and sealed source receipt preserve original execution observations.".into()];
    let path = paths.manifest_path("corr", db.project_id());
    std::fs::create_dir_all(
        path.parent()
            .context("correlation manifest has no directory")?,
    )?;
    write_json_pretty_checked(&path, &manifest, Some(admission.cap), &|| db.check_job())?;
    outputs.push(path);
    request.verify_current_settings(db)?;
    request.verify_inputs_checked(&|| db.check_job())?;
    source.verify_current()?;
    db.append_event(
        "corr",
        None,
        "complete scientific correlation result reused across projects",
        json!({"origin":manifest.parameters["shared_result"],"request_sha256":frozen.digest()}),
    )?;
    // The decoded request drops with the copy admission before publication waits.
    Ok((outputs, witnesses))
}
fn receipt(
    source: &SharedResult,
    original: &std::path::Path,
    name: &str,
    payload: &std::path::Path,
    db: &Database,
) -> Result<(StageManifest, Value)> {
    let receipt = payload.join("support").join(name);
    std::fs::create_dir_all(receipt.parent().unwrap())?;
    source.copy_path(original, &receipt)?;
    let manifest: StageManifest = source.read_json(original)?;
    let mut origin = source.origin();
    origin["producer_times"] =
        json!({"started_at":manifest.started_at,"finished_at":manifest.finished_at});
    origin["producer_manifest"] = serde_json::to_value(ManifestArtifact::snapshot_checked(
        "SHARED_CORR_SOURCE",
        &receipt,
        || db.check_job(),
    )?)?;
    Ok((manifest, origin))
}

/// The module manifest re-issued for this project around copied tables.
fn module_manifest(
    ctx: crate::context::StageCtx<'_>,
    source: &SharedResult,
    layout: &SourcePaths,
    request: &rnaa_stages::analysis_request::AnalysisRequest<
        rnaa_stages::analysis_request::CorrOptions,
    >,
    admission: &CopyAdmission,
    payload: &std::path::Path,
) -> Result<PathBuf> {
    let crate::context::StageCtx { paths, db, .. } = ctx;
    let directory = paths.corr_project_dir(db.project_id());
    let original = layout.directory.join("module_fgsea_manifest.json");
    let (mut manifest, origin) =
        receipt(source, &original, "shared_module_source.json", payload, db)?;
    manifest.id = db.project_id().into();
    manifest.started_at = now_rfc3339();
    manifest.finished_at = now_rfc3339();
    manifest.parameters["execution"] = json!("shared_result_reuse");
    manifest.parameters["shared_result"] = origin;
    manifest.input_artifacts = vec![
        ManifestArtifact::snapshot_checked(
            "ADJUSTED_MATRIX",
            &paths.corr_dir.join("adjusted_matrix.h5"),
            || db.check_job(),
        )?,
        request
            .inputs
            .iter()
            .find(|f| f.kind == "PATHWAYS")
            .context("shared modules lack current pathway evidence")?
            .clone(),
    ];
    manifest.output_artifacts = Contract::module_tables()
        .into_iter()
        .map(|name| {
            ManifestArtifact::snapshot_checked("MODULE_GSEA_OUTPUT", &directory.join(name), || {
                db.check_job()
            })
        })
        .collect::<Result<_>>()?;
    manifest.notes=vec!["Verified complete module tables reused across projects. Inputs and output witnesses are current local evidence; threads, limits, admission and numerical diagnostics are producer observations retained with the sealed source receipt.".into()];
    let path = directory.join("module_fgsea_manifest.json");
    write_json_pretty_checked(&path, &manifest, Some(admission.cap), &|| db.check_job())?;
    Ok(path)
}
