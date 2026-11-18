mod external;
mod index_group;
mod index_plan;
mod input;
mod native;
mod policy;
mod reconcile;
mod resources;
pub use external::{declare_external_quant, external_quant_matches};
pub use index_group::{QuantIndexGroup, QuantIndexStats};
pub use index_plan::QuantIndexPlan;
pub use policy::{
    quant_policy_fingerprint, source_binding_current, verify_quant_catalog, verify_quant_current,
};
pub use reconcile::{
    historical_quant_artifacts, readable_quant_artifacts_with_inputs, reconcile_quant_artifacts,
    reconcile_quant_artifacts_with_inputs,
};
/// One run's verified reads.
#[derive(Clone, Copy)]
pub struct RunReads<'a> {
    pub run: &'a RunRecord,
    pub fastqs: &'a [VerifiedFile],
}

use std::collections::BTreeMap;
use std::fs;
use std::time::{SystemTime, UNIX_EPOCH};

use anyhow::{Context, Result};
use rnaa_core::config::ProjectConfig;
use rnaa_core::manifest::{ManifestArtifact, StageManifest};
use rnaa_core::model::{QuantArtifacts, ReferenceBundle, RunRecord, VerifiedFile};
use rnaa_core::paths::ProjectPaths;
use rnaa_core::traits::Quantifier;
use rnaa_core::util::{compute_sha256, file_size, now_rfc3339, write_json_pretty};
use serde_json::json;

#[derive(Debug, Clone, Default)]
pub struct RustKallistoQuantifier;

impl Quantifier for RustKallistoQuantifier {
    fn quantify(
        &self,
        run: &RunRecord,
        fastqs: &[VerifiedFile],
        reference: &ReferenceBundle,
        paths: &ProjectPaths,
        config: &ProjectConfig,
    ) -> Result<QuantArtifacts> {
        config.quant.validate()?;
        let group = QuantIndexGroup::new(ManifestArtifact::snapshot(
            "REFERENCE_INDEX",
            &reference.kallisto_index_path,
        )?)?;
        group.quantify(run, fastqs, reference, paths, config)
    }
}

#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct QuantSettings {
    layout: rnaa_core::LibraryLayout,
    strand: rnaa_core::config::QuantStrand,
    single_fragment_length: Option<f64>,
    single_fragment_sd: Option<f64>,
    preprocess: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    payload_format: Option<String>,
}

fn quant_request(
    run: &RunRecord,
    reference: &ReferenceBundle,
    config: &ProjectConfig,
    inputs: &[ManifestArtifact],
) -> Result<rnaa_core::fingerprint::StageRequest<QuantSettings>> {
    use rnaa_core::fingerprint::{InputIdentity, StageRequest};
    let single = run.library_layout == rnaa_core::LibraryLayout::Single;
    Ok(StageRequest {
        schema_version: 1,
        stage: "quant".into(),
        algorithm_version: 4,
        engines: BTreeMap::from([
            ("kallistors".into(), crate::engines::KALLISTORS.into()),
            (
                "dependency_lock".into(),
                crate::engines::DEPENDENCY_LOCK_SHA256.into(),
            ),
        ]),
        parameters: QuantSettings {
            layout: run.library_layout,
            strand: config.quant.strand,
            single_fragment_length: single.then_some(config.quant.single_fragment_length),
            single_fragment_sd: single.then_some(config.quant.single_fragment_sd),
            preprocess: config.quant.preprocess,
            payload_format: Some(rnaa_formats::quant_h5::FORMAT.into()),
        },
        inputs: inputs.iter().map(InputIdentity::from).collect(),
        dependencies: BTreeMap::from([(
            "reference_index".into(),
            compute_sha256(&reference.kallisto_index_path)?,
        )]),
    })
}

/// Validate a saved request's own digest, then compare it with the current one.
fn request_matches(
    saved: &serde_json::Value,
    digest: &serde_json::Value,
    expected: &rnaa_core::fingerprint::StageRequest<QuantSettings>,
) -> Result<bool> {
    use rnaa_core::fingerprint::StageRequest;
    let Ok(request) = serde_json::from_value::<StageRequest<serde_json::Value>>(saved.clone())
    else {
        return Ok(false);
    };
    // A typed parse must not silently discard unrecognized top-level fields.
    if serde_json::to_value(&request)? != *saved || request.digest()? != *digest {
        return Ok(false);
    }
    if serde_json::from_value::<QuantSettings>(request.parameters.clone()).is_err() {
        return Ok(false);
    }
    Ok(request.digest()? == expected.digest()?)
}

pub fn quant_request_digest(
    run: &RunRecord,
    reference: &ReferenceBundle,
    config: &ProjectConfig,
    inputs: &[ManifestArtifact],
) -> Result<String> {
    quant_request(run, reference, config, inputs)?.digest()
}

pub fn quant_request_value(
    run: &RunRecord,
    reference: &ReferenceBundle,
    config: &ProjectConfig,
    inputs: &[ManifestArtifact],
) -> Result<rnaa_core::fingerprint::StageRequest<serde_json::Value>> {
    Ok(serde_json::from_value(serde_json::to_value(
        quant_request(run, reference, config, inputs)?,
    )?)?)
}

/// Capture registry inputs before execution. Read digests from payloads rather
/// than trusting potentially obsolete database checksums or sizes.
pub fn snapshot_quant_inputs(inputs: &[VerifiedFile]) -> Result<Vec<ManifestArtifact>> {
    inputs
        .iter()
        .map(|file| ManifestArtifact::snapshot(file.artifact_kind.as_str(), &file.path))
        .collect()
}

pub fn attach_quant_request(
    artifacts: &QuantArtifacts,
    run: &RunRecord,
    reference: &ReferenceBundle,
    config: &ProjectConfig,
    inputs: Vec<ManifestArtifact>,
) -> Result<()> {
    for input in &inputs {
        if !input.matches_file()? {
            anyhow::bail!(
                "quantification input changed while computing: {}",
                input.path
            );
        }
    }
    let mut manifest: StageManifest = serde_json::from_slice(&fs::read(&artifacts.manifest_path)?)?;
    let request = quant_request(run, reference, config, &inputs)?;
    manifest.set_request(&request, &request.digest()?)?;
    // Preserve historical preprocessing provenance when quantification is repeated
    // from retained trimmed reads after the original FASTQs have been removed.
    manifest.parameters["input_lineage"] = serde_json::to_value(&manifest.input_artifacts)?;
    manifest.input_artifacts = inputs;
    write_json_pretty(&artifacts.manifest_path, &manifest)
}
