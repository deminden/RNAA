//! Exact metadata and admitted HDF5 validation before adopting a DE source.
use super::*;
use crate::analysis::reuse::{find_shared_result, matches_outputs, shared_request};
use rnaa_stages::deseq2::DeseqManifestIdentity;

pub(in crate::analysis) fn find(
    ctx: StageCtx<'_>,
    claim: &SharedResultClaim,
    data: &[DataOutput],
) -> Result<Option<SharedResult>> {
    find_shared_result(
        ctx,
        claim,
        ["shared-de.source", "shared-de.inspect"],
        |source| {
            let dir = directory(source);
            data.iter().map(move |(_, name)| dir.join(name))
        },
        |source| validate(source, ctx.project.config, data, ctx.fence),
    )
}
fn validate(
    source: &SharedResult,
    config: &ProjectConfig,
    data: &[DataOutput],
    fence: &rnaa_storage::Fence<'_>,
) -> Result<bool> {
    let dir = directory(source);
    let Some((manifest, saved)) = shared_request(
        source,
        &dir.join("deseq2_manifest.json"),
        &dir.join("rnaa_deseq2_request.json"),
        fence,
    )?
    else {
        return Ok(false);
    };
    let Ok(parameters) = manifest.decode_parameters::<DeseqManifestIdentity<'_>>() else {
        return Ok(false);
    };
    if parameters
        != DeseqManifestIdentity::new(
            &config.deseq2,
            config.deseq2.reduced_design_for(&source.head().stage),
            parameters.genes,
        )
        || manifest.tool_versions.get("rsdeseq2").map(String::as_str)
            != Some(rnaa_ingest::engines::RSDESEQ2)
    {
        return Ok(false);
    }
    let model: rnaa_stages::design::DesignContract =
        source.read_json(&dir.join("model_design.json"), fence)?;
    if serde_json::to_value(model.scientific())? != saved.parameters["design_contract"] {
        return Ok(false);
    }
    let metadata_names = ["model_design.json", "sample_metadata.tsv"];
    let declared = data
        .iter()
        .map(|(_, name)| name.as_str())
        .chain(metadata_names)
        .map(|name| dir.join(name));
    if manifest.output_artifacts.len() != data.len() + metadata_names.len()
        || !matches_outputs(source, &manifest, declared)?
    {
        return Ok(false);
    }
    let genes = parameters.genes;
    drop(saved);
    drop(manifest);
    headers(source, &dir, data, genes, &model.samples, fence)
}
fn headers(
    source: &SharedResult,
    dir: &Path,
    data: &[DataOutput],
    genes: u64,
    samples: &[String],
    fence: &rnaa_storage::Fence<'_>,
) -> Result<bool> {
    anyhow::ensure!(genes > 0, "shared DE has no gene count");
    for (kind, name) in data {
        let file = source.artifact_path(&dir.join(name))?;
        if matches!(kind, ArtifactKind::SizeFactors | ArtifactKind::DeTable) {
            let (kind, rows) = if *kind == ArtifactKind::SizeFactors {
                (
                    rnaa_formats::table_h5::TableKind::SizeFactors,
                    samples.len() as u64,
                )
            } else {
                (rnaa_formats::table_h5::TableKind::DeResults, genes)
            };
            if rnaa_stages::analysis_tables::open_table(file, kind, fence)?
                .shape()
                .rows
                != rows
            {
                return Ok(false);
            }
        } else {
            let reader = rnaa_stages::matrix_io::open_hdf5(file, fence)?;
            let shape = reader.shape();
            let kind = if *kind == ArtifactKind::Counts {
                rnaa_formats::matrix_h5::MatrixKind::Counts
            } else {
                rnaa_formats::matrix_h5::MatrixKind::Expression
            };
            if shape.rows != genes || shape.kind != kind || !reader.columns_match(samples, fence)? {
                return Ok(false);
            }
        }
    }
    Ok(true)
}
