//! Complete foreign DE/normalization results become new local fenced generations.
use super::reuse::{CopyAdmission, OutputContract};
use crate::context::{ProjectCtx, StageCtx};
use anyhow::{Context, Result, bail};
use rnaa_stages::{
    analysis_request::{DeOptions, FrozenAnalysisRequest, required_input},
    corr::MetadataInputPlan,
    deseq2::DeseqInputChecksums,
};
use rnaa_storage::{
    ContrastSpec, ManifestArtifact, ProjectConfig,
    model::{ArtifactKind, StageOutput},
    shared_store::{SharedResult, SharedResultClaim, SharedStore},
};
use std::path::{Path, PathBuf};
mod source;
pub(super) use source::find;

#[derive(serde::Serialize)]
struct ReuseParameters<'a> {
    sample_plan: &'a rnaa_stages::sample_plan::SamplePlan,
    input_checksums: DeseqInputChecksums<'a>,
}

pub(super) type DataOutput = (ArtifactKind, String);
pub(super) const DESCRIPTOR: &str = "rnaa_deseq2_request.json";
pub(super) const MANIFEST: &str = "deseq2_manifest.json";
const METADATA: [(ArtifactKind, &str); 2] = [
    (ArtifactKind::Manifest, "model_design.json"),
    (ArtifactKind::Samplesheet, "sample_metadata.tsv"),
];

pub(super) fn output_contract(directory: &Path, data: &[DataOutput]) -> OutputContract {
    OutputContract {
        descriptor: directory.join(DESCRIPTOR),
        manifest: directory.join(MANIFEST),
        payloads: data
            .iter()
            .map(|(_, name)| name.as_str())
            .chain(METADATA.map(|(_, name)| name))
            .map(|name| directory.join(name))
            .collect(),
    }
}

pub(super) fn data_outputs(
    contrasts: &[ContrastSpec],
    default_lrt: bool,
    unique: bool,
    isoforms: bool,
) -> Result<Vec<DataOutput>> {
    use rnaa_stages::deseq2::{MATRIX_OUTPUTS, UNIQUE_OUTPUTS, contrast_filename};

    let mut outputs = MATRIX_OUTPUTS
        .map(|(kind, name)| (kind, name.to_owned()))
        .to_vec();
    if unique {
        outputs.extend(UNIQUE_OUTPUTS.map(|(kind, name)| (kind, name.to_owned())));
    }
    outputs.extend(
        contrasts
            .iter()
            .map(|contrast| (ArtifactKind::DeTable, contrast_filename(&contrast.name))),
    );
    if isoforms {
        use rnaa_stages::deseq2::isoforms;
        outputs.push((ArtifactKind::TranscriptCounts, isoforms::COUNTS.into()));
        outputs.extend(contrasts.iter().map(|contrast| {
            let name = isoforms::table_name(&contrast.name);
            (ArtifactKind::TranscriptDeTable, name)
        }));
    }
    if default_lrt {
        outputs.push((ArtifactKind::DeTable, contrast_filename("lrt")));
    }
    let mut seen = std::collections::BTreeSet::new();
    for (_, name) in &outputs {
        if Path::new(name).components().count() != 1 || !seen.insert(name) {
            bail!("DE output names must be unique file names");
        }
    }
    Ok(outputs)
}
fn directory(result: &SharedResult) -> PathBuf {
    result
        .head()
        .payload_path
        .join("de")
        .join(&result.head().subject)
}
pub(super) fn admit(
    ctx: StageCtx<'_>,
    source: SharedResult,
    frozen: &FrozenAnalysisRequest<DeOptions>,
    metadata: &MetadataInputPlan,
    data: &[DataOutput],
    store: &SharedStore,
) -> Result<(SharedResult, CopyAdmission)> {
    let sheet = required_input(frozen.inputs(), "SAMPLESHEET")?;
    if !metadata.source().same_file_identity(sheet) {
        return Err(rnaa_storage::error::Condition::InputChanged
            .with_message("shared DE metadata plan differs from its frozen witness"));
    }
    let dir = directory(&source);
    let bytes = super::reuse::artifact_bytes(&source, data.iter().map(|(_, name)| dir.join(name)))?;
    let observations = frozen
        .inputs()
        .iter()
        .filter(|f| matches!(f.kind.as_str(), "SAMPLESHEET" | "SAMPLESHEET_SOURCE"))
        .try_fold(0u64, |n, f| {
            n.checked_add(f.bytes)
                .context("shared DE source metadata overflow")
        })?;
    let original = source.artifact_path(&dir.join(MANIFEST))?.bytes;
    let json_bytes = original
        .checked_add(frozen.descriptor_bytes())
        .and_then(|n| n.checked_add(metadata.output_bytes()))
        .context("shared DE metadata cap overflow")?;
    // The shared source claim already includes the process allowance. The
    // metadata plan covers the samples and the output cap limits streamed writes.
    let memory = original
        .checked_add(frozen.descriptor_bytes())
        .and_then(|n| n.checked_mul(64))
        .and_then(|n| n.checked_add(metadata.memory_bytes()))
        .and_then(|n| n.checked_add(frozen.decoded_memory_bytes()))
        .context("shared DE copy memory overflow")?;
    super::reuse::admit_copy(
        ctx,
        source,
        json_bytes,
        bytes
            .checked_add(observations)
            .context("shared DE disk overflow")?,
        memory,
        Some(store.root()),
    )
}
pub(super) fn materialize(
    ctx: StageCtx<'_>,
    source: &SharedResult,
    admission: &CopyAdmission,
    copy: super::reuse::CopyRequest<'_, DeOptions>,
    metadata: &MetadataInputPlan,
    data: &[DataOutput],
    payload: &Path,
) -> Result<(Vec<StageOutput>, Vec<ManifestArtifact>)> {
    let ProjectCtx { paths, db, config } = ctx.project;
    let fence = ctx.fence;
    let request = copy.request;
    let dir = paths.de_project_dir(db.project_id());
    std::fs::create_dir_all(&dir)?;
    let source_dir = directory(source);
    let mut outputs = Vec::new();
    let mut witnesses = std::collections::BTreeMap::new();
    for (kind, name) in data {
        let target = dir.join(name);
        witnesses.insert(
            target.clone(),
            source.copy_path(&source_dir.join(name), &target, fence)?,
        );
        outputs.push((*kind, target));
    }
    let sheet = required_input(&request.inputs, "SAMPLESHEET")?;
    let table = metadata.for_copy(sheet)?;
    let samples =
        request.write_reused_metadata_checked(&table, config, &dir, admission.cap, fence)?;
    outputs.extend(METADATA.map(|(kind, name)| (kind, dir.join(name))));
    std::fs::create_dir_all(payload.join("support"))?;
    let mut manifest = source.copy_manifest_receipt(
        &source_dir.join(MANIFEST),
        &payload.join("support/shared_de_source.json"),
        "SHARED_DE_SOURCE",
        db.project_id(),
        fence,
    )?;
    manifest.extend_parameters(&ReuseParameters {
        sample_plan: &samples,
        input_checksums: DeseqInputChecksums::from_witnesses(&request.inputs)?,
    })?;
    manifest.notes=vec!["Verified complete normalization/DE science reused from a shared project generation. Current local metadata and input lineage authorize publication; shared_result and its sealed source receipt identify producer fitting observations.".into()];
    let path = dir.join(MANIFEST);
    copy.publish_manifest(ctx, source, admission, manifest, |manifest| {
        request.write_manifest(
            manifest,
            &mut outputs,
            &mut witnesses,
            ("ANALYSIS_MANIFEST", &path),
            Some(admission.cap),
            fence,
        )
    })?;
    Ok((outputs, witnesses.into_values().collect()))
}
