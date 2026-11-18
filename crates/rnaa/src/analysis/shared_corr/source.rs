//! Complete-output validation with no decoded source held across phase waits.
use super::*;
use rnaa_core::{StageManifest, fingerprint::StageRequest, shared_store::SharedResultClaim};
use serde_json::Value;
pub(in crate::analysis) fn find(
    claim: &SharedResultClaim,
    frozen: &FrozenCorrelationRequest,
    contract: &Contract,
    db: &Database,
    resources: &ExecutionResources,
) -> Result<Option<SharedResult>> {
    claim.find_mapped(
        db,
        resources,
        &|source| {
            // A CPU-only wait must not retain the foreign metadata prefix.
            // Reconstruct under a complete source + validation bundle as well.
            let token = source.suspend()?;
            let mut claims = resources
                .reserve_bundle(
                    vec![
                        ("shared-corr.source", token.metadata_request()),
                        (
                            "shared-corr.metadata",
                            ResourceRequest {
                                cpu_threads: 1,
                                ..Default::default()
                            },
                        ),
                    ],
                    &|| db.check_job(),
                )?
                .into_iter();
            let source = token.resume(
                claims
                    .next()
                    .context("shared corr metadata claim missing")?,
            )?;
            let validation = claims
                .next()
                .context("shared corr validation claim missing")?;
            let valid = metadata(&source, frozen, contract)?;
            drop(validation);
            if !valid {
                return Ok(None);
            }
            let max = hdf5_paths(&source, contract)
                .iter()
                .try_fold(0u64, |max, path| {
                    Ok::<_, anyhow::Error>(max.max(source.sealed_file(path)?.bytes))
                })?;
            let request = ResourceRequest {
                cpu_threads: 1,
                memory_bytes: BASE
                    .checked_add(max / 64)
                    .context("shared correlation header memory overflow")?,
                disks: vec![DiskRequest {
                    path: std::env::temp_dir(),
                    bytes: max,
                }],
            };
            let token = source.suspend()?;
            let mut claims = resources
                .reserve_bundle(
                    vec![
                        ("shared-corr.source", token.metadata_request()),
                        ("shared-corr.inspect", request),
                    ],
                    &|| db.check_job(),
                )?
                .into_iter();
            let source = token.resume(
                claims
                    .next()
                    .context("shared correlation metadata claim missing")?,
            )?;
            let _header = claims
                .next()
                .context("shared correlation header claim missing")?;
            if !headers(&source, contract, db)? {
                return Ok(None);
            }
            Ok(Some(source))
        },
        &|| Ok(()),
    )
}
fn metadata(
    source: &SharedResult,
    frozen: &FrozenCorrelationRequest,
    contract: &Contract,
) -> Result<bool> {
    let layout = SourcePaths::new(source);
    let manifest: StageManifest = source.read_json(&layout.manifest)?;
    let descriptor: Value = source.read_json(&layout.descriptor)?;
    let saved: StageRequest<Value> =
        serde_json::from_value(manifest.request().cloned().unwrap_or_default())?;
    let described: StageRequest<Value> = serde_json::from_value(descriptor["request"].clone())?;
    if manifest.schema_version != 1
        || manifest.stage != "corr"
        || manifest.id != source.head().subject
        || saved.stage != "corr"
        || saved.digest()? != frozen.digest()
        || described.digest()? != frozen.digest()
        || manifest.request_sha256() != Some(frozen.digest())
        || descriptor["schema_version"] != 1
        || descriptor["request_sha256"] != frozen.digest()
        || descriptor["input_witnesses"] != serde_json::to_value(&manifest.input_artifacts)?
        || manifest.parameters["algorithm_version"]
            != rnaa_stages::corr::CORRELATION_ALGORITHM_VERSION
    {
        return Ok(false);
    }
    let outputs = contract.outputs(
        &layout.corr,
        layout.manifest.clone(),
        &source.head().subject,
    );
    // Earlier producers sealed selection as private auxiliary science. New
    // producers additionally register its typed ownership. Only this exact,
    // authenticated auxiliary file can extend the fixed public output contract.
    let selected_path = layout.corr.join("selected_matrix.h5");
    let registered_selection = source
        .artifacts()
        .iter()
        .filter(|file| std::path::Path::new(&file.path) == selected_path)
        .collect::<Vec<_>>();
    if registered_selection.len() > 1 {
        return Ok(false);
    }
    if let Some(record) = registered_selection.first() {
        let Some(sealed) = layout.selected(source) else {
            return Ok(false);
        };
        if record.kind != rnaa_core::ArtifactKind::SelectedMatrix
            || record.checksum_type != sealed.checksum_type
            || record.checksum != sealed.checksum
            || record.bytes != sealed.bytes
        {
            return Ok(false);
        }
    }
    if source.artifacts().len() != outputs.len() + 1 + registered_selection.len()
        || manifest.output_artifacts.len() != outputs.len() - 1
    {
        return Ok(false);
    }
    for path in &outputs {
        let file = source.artifact_path(path)?;
        if *path != layout.manifest
            && !manifest.output_artifacts.iter().any(|saved| {
                saved.path == file.path
                    && saved.bytes == file.bytes
                    && saved.checksum_type == file.checksum_type
                    && saved.checksum == file.checksum
            })
        {
            return Ok(false);
        }
    }
    let model: Option<rnaa_stages::design::DesignContract> = if contract.residualize {
        Some(source.read_json(&layout.corr.join("model_design.json"))?)
    } else {
        None
    };
    if serde_json::to_value(model.as_ref().map(|m| m.scientific()))?
        != saved.parameters["design_contract"]
    {
        return Ok(false);
    }
    if contract.modules {
        let module: StageManifest =
            source.read_json(&layout.directory.join("module_fgsea_manifest.json"))?;
        if module.schema_version != 1
            || module.stage != "module_gsea"
            || module.id != source.head().subject
            || module.parameters["algorithm_version"] != rnaa_stages::corr::MODULE_ALGORITHM_VERSION
            || module.output_artifacts.len() != Contract::module_tables().len()
        {
            return Ok(false);
        }
        for name in Contract::module_tables() {
            let file = source.artifact_path(&layout.directory.join(name))?;
            if !module.output_artifacts.iter().any(|saved| {
                saved.path == file.path
                    && saved.bytes == file.bytes
                    && saved.checksum == file.checksum
                    && saved.checksum_type == file.checksum_type
            }) {
                return Ok(false);
            }
        }
    }
    Ok(true)
}
fn hdf5_paths(source: &SharedResult, contract: &Contract) -> Vec<PathBuf> {
    let layout = SourcePaths::new(source);
    contract
        .data(&layout.corr, &source.head().subject)
        .into_iter()
        .filter(|path| path.extension().is_some_and(|e| e == "h5"))
        .chain(layout.selected(source).map(|f| PathBuf::from(f.path)))
        .collect()
}
fn headers(source: &SharedResult, contract: &Contract, db: &Database) -> Result<bool> {
    let layout = SourcePaths::new(source);
    let manifest: StageManifest = source.read_json(&layout.manifest)?;
    let model: Option<rnaa_stages::design::DesignContract> = if contract.residualize {
        Some(source.read_json(&layout.corr.join("model_design.json"))?)
    } else {
        None
    };
    let hdf5 = hdf5_paths(source, contract);
    let adjusted = source.artifact_path(&layout.corr.join("adjusted_matrix.h5"))?;
    let reader = rnaa_stages::matrix_io::open_hdf5(adjusted, &|| db.check_job())?;
    let shape = reader.shape();
    if shape.kind != rnaa_formats::matrix_h5::MatrixKind::Expression
        || shape.rows < 2
        || shape.columns < 2
        || manifest.parameters["resource_estimate"]["genes"] != shape.rows
        || manifest.parameters["resource_estimate"]["samples"] != shape.columns
    {
        return Ok(false);
    }
    if let Some(model) = model
        && (shape.columns != model.samples.len() as u64
            || shape.column_id_bytes != model.samples.iter().map(|id| id.len() as u64).sum::<u64>()
            || reader.columns(&|| db.check_job())? != model.samples)
    {
        return Ok(false);
    }
    drop(reader);
    for path in hdf5
        .iter()
        .filter(|p| p.file_name().is_some_and(|n| n == "corr_dense.h5"))
    {
        let reader =
            rnaa_stages::matrix_io::open_hdf5(source.artifact_path(path)?, &|| db.check_job())?;
        let dense = reader.shape();
        if dense.kind != rnaa_formats::matrix_h5::MatrixKind::DenseCorrelation
            || dense.rows != shape.rows
            || dense.columns != shape.rows
        {
            return Ok(false);
        }
    }
    Ok(true)
}
