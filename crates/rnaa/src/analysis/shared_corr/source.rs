//! Complete-output validation under one combined source and HDF5 allowance.
use super::*;
use crate::analysis::reuse::{find_shared_result, matches_outputs, shared_request};
use rnaa_storage::{StageManifest, shared_store::SharedResultClaim};

#[derive(serde::Deserialize)]
struct ManifestVersion {
    algorithm_version: u32,
}

#[derive(serde::Deserialize)]
struct ManifestShape {
    algorithm_version: u32,
    resource_estimate: MatrixDimensions,
}

#[derive(serde::Deserialize)]
struct MatrixDimensions {
    genes: u64,
    samples: u64,
}

pub(in crate::analysis) fn find(
    ctx: StageCtx<'_>,
    claim: &SharedResultClaim,
    contract: &Contract,
) -> Result<Option<SharedResult>> {
    find_shared_result(
        ctx,
        claim,
        ["shared-corr.source", "shared-corr.inspect"],
        |source| hdf5_paths(source, contract, &SourcePaths::new(source)),
        |source| validate(source, contract, ctx.fence),
    )
}
fn validate(
    source: &SharedResult,
    contract: &Contract,
    fence: &rnaa_storage::Fence<'_>,
) -> Result<bool> {
    let layout = SourcePaths::new(source);
    let Some((manifest, saved)) =
        shared_request(source, &layout.manifest, &layout.descriptor, fence)?
    else {
        return Ok(false);
    };
    let Ok(shape) = manifest.decode_parameters::<ManifestShape>() else {
        return Ok(false);
    };
    if shape.algorithm_version != saved.algorithm_version {
        return Ok(false);
    }
    let outputs = contract
        .payloads(&layout.corr, &source.head().subject)
        .collect::<Vec<_>>();
    let selected = layout.selected(source).is_some();
    if selected != source.sealed_file(&layout.selection_path()).is_ok()
        || source.artifacts().len() != outputs.len() + 2 + usize::from(selected)
        || manifest.output_artifacts.len() != outputs.len()
        || !matches_outputs(source, &manifest, outputs)?
    {
        return Ok(false);
    }
    let model: Option<rnaa_stages::design::DesignContract> = if contract.residualize {
        Some(source.read_json(&layout.corr.join("model_design.json"), fence)?)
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
            source.read_json(&layout.directory.join("module_fgsea_manifest.json"), fence)?;
        if module.schema_version != 1
            || module.stage != "module_gsea"
            || module.id != source.head().subject
            || !module
                .decode_parameters::<ManifestVersion>()
                .is_ok_and(|version| {
                    version.algorithm_version == rnaa_stages::corr::MODULE_ALGORITHM_VERSION
                })
            || module.output_artifacts.len() != rnaa_stages::corr::MODULE_TABLES.len()
            || !matches_outputs(
                source,
                &module,
                rnaa_stages::corr::MODULE_TABLES
                    .into_iter()
                    .map(|(_, name)| layout.directory.join(name)),
            )?
        {
            return Ok(false);
        }
    }
    drop(saved);
    drop(manifest);
    headers(
        source,
        contract,
        &layout,
        shape.resource_estimate,
        model.as_ref().map(|m| m.samples.as_slice()),
        fence,
    )
}
fn hdf5_paths(source: &SharedResult, contract: &Contract, layout: &SourcePaths) -> Vec<PathBuf> {
    contract
        .data_outputs(&layout.corr, &source.head().subject)
        .filter(|(kind, _)| {
            matches!(
                kind,
                ArtifactKind::AdjustedMatrix | ArtifactKind::CorrDense | ArtifactKind::CorrEdges
            )
        })
        .map(|(_, path)| path)
        .chain(layout.selected(source).map(|f| PathBuf::from(&f.path)))
        .collect()
}
fn headers(
    source: &SharedResult,
    contract: &Contract,
    layout: &SourcePaths,
    resource_estimate: MatrixDimensions,
    samples: Option<&[String]>,
    fence: &rnaa_storage::Fence<'_>,
) -> Result<bool> {
    let adjusted = source.artifact_path(&layout.corr.join("adjusted_matrix.h5"))?;
    let reader = rnaa_stages::matrix_io::open_hdf5(adjusted, fence).with_context(|| {
        format!(
            "shared adjusted matrix inspection failed for {}",
            adjusted.path
        )
    })?;
    let shape = reader.shape();
    if shape.kind != rnaa_formats::matrix_h5::MatrixKind::Expression
        || shape.rows < 2
        || shape.columns < 2
        || resource_estimate.genes != shape.rows
        || resource_estimate.samples != shape.columns
    {
        return Ok(false);
    }
    if let Some(samples) = samples
        && !reader.columns_match(samples, fence)?
    {
        return Ok(false);
    }
    drop(reader);
    if let Some((_, path)) = contract
        .data_outputs(&layout.corr, &source.head().subject)
        .find(|(kind, _)| *kind == ArtifactKind::CorrDense)
    {
        let reader = rnaa_stages::matrix_io::open_hdf5(source.artifact_path(&path)?, fence)
            .with_context(|| {
                format!(
                    "shared dense matrix inspection failed for {}",
                    path.display()
                )
            })?;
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
