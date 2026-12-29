//! Exact metadata and admitted HDF5 validation before adopting a DE source.
use super::*;
use crate::analysis::reuse::find_shared_result;
use rnaa_stages::analysis_tables::{TableFormat, open_table};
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
    let Some((manifest, saved)) =
        output_contract(&dir, data).read_shared::<DeOptions>(source, fence)?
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
            != Some(rnaa_storage::engines::RSDESEQ2)
    {
        return Ok(false);
    }
    let model: rnaa_analysis::design::DesignContract =
        source.read_json(&dir.join("model_design.json"), fence)?;
    if !model.same_model(saved.parameters.design_contract()) {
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
    // The number of tested transcripts is not known here, but is the same in all.
    let mut transcripts = None;
    for (artifact, name) in data {
        let file = source.artifact_path(&dir.join(name))?;
        let matches = match TableFormat::for_native_kind(*artifact) {
            TableFormat::Table(table) => {
                let rows = open_table(file, table, fence)?.shape().rows;
                match artifact {
                    ArtifactKind::SizeFactors => rows == samples.len() as u64,
                    ArtifactKind::TranscriptDeTable => *transcripts.get_or_insert(rows) == rows,
                    _ => rows == genes,
                }
            }
            TableFormat::Matrix { kind, .. } => {
                let reader = rnaa_stages::matrix_io::open_hdf5(file, fence)?;
                let shape = reader.shape();
                let rows = match artifact {
                    ArtifactKind::TranscriptCounts => *transcripts.get_or_insert(shape.rows),
                    _ => genes,
                };
                shape.rows == rows && shape.kind == kind && reader.columns_match(samples, fence)?
            }
            _ => false,
        };
        if !matches {
            return Ok(false);
        }
    }
    Ok(true)
}
