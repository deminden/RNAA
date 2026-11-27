mod external;
mod index_group;
mod index_plan;
mod native;
mod orientation;
mod policy;
mod reconcile;
mod resources;
pub use external::{declare_external_quant, declare_external_quant_batch, external_quant_matches};
pub use index_group::{QuantIndexGroup, QuantIndexStats};
pub use index_plan::QuantIndexPlan;
pub use policy::{InputPolicy, source_binding_current};
pub use reconcile::{
    CountInputEvidence, historical_quant_matches, read_quant_result, shared_quant_matches,
};

/// A quantification request selects the mapping threads; a consumer checks
/// the selected count input with its recorded sampling settings.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum SamplingThreads {
    Requested,
    Recorded,
}

/// One run's verified reads.
#[derive(Clone, Copy)]
pub struct RunReads<'a> {
    pub run: &'a RunRecord,
    pub fastqs: &'a [VerifiedFile],
}

/// Destination for completed quantification files and their producer manifest.
pub struct QuantDestination<'a> {
    pub paths: &'a ProjectPaths,
    pub generation: &'a Generation,
    pub request: &'a rnaa_storage::fingerprint::StageRequest<serde_json::Value>,
    pub reference_binding: Option<&'a ReferenceSelection>,
    pub inputs: Vec<ManifestArtifact>,
    pub preprocessing_inputs: Vec<ManifestArtifact>,
}

/// Keep the witnesses written into the manifest and the digest of that document.
pub struct ProducedQuant {
    pub artifacts: QuantArtifacts,
    pub outputs: [ManifestArtifact; 3],
    input_artifacts: Vec<ManifestArtifact>,
}

impl ProducedQuant {
    pub fn write(
        artifacts: QuantArtifacts,
        mut manifest: StageManifest,
        reference: Option<&ReferenceSelection>,
        maximum: u64,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let [abundance, stats] = manifest.output_artifacts.as_slice() else {
            anyhow::bail!("quantification requires abundance and run statistics witnesses");
        };
        anyhow::ensure!(
            Path::new(&abundance.path) == artifacts.abundance_h5
                && Path::new(&stats.path) == artifacts.run_info_json
                && abundance.checksum_type == "sha256"
                && stats.checksum_type == "sha256"
                && manifest.schema_version == 1
                && manifest.stage == "quant"
                && manifest.id == artifacts.run_accession,
            "quantification producer manifest has an invalid output contract"
        );
        let [abundance, stats] = [abundance.clone(), stats.clone()];
        #[derive(serde::Serialize)]
        struct Binding<'a> {
            reference_binding: &'a ReferenceSelection,
        }
        if let Some(reference_binding) = reference {
            manifest.extend_parameters(&Binding { reference_binding })?;
        }
        let encoded = rnaa_storage::util::write_json_encoding_fenced(
            &artifacts.manifest_path,
            &manifest,
            maximum,
            rnaa_runtime::json::Layout::Compact,
            fence,
        )?;
        Ok(Self {
            outputs: [
                abundance,
                stats,
                ManifestArtifact::from_sha256(
                    "MANIFEST",
                    &artifacts.manifest_path,
                    encoded.sha256,
                    encoded.bytes,
                ),
            ],
            artifacts,
            input_artifacts: manifest.input_artifacts,
        })
    }

    pub fn input_artifacts(&self) -> &[ManifestArtifact] {
        &self.input_artifacts
    }
}

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;
use std::time::{SystemTime, UNIX_EPOCH};

use anyhow::{Context, Result};
use rnaa_storage::Fence;
use rnaa_storage::config::ProjectConfig;
use rnaa_storage::generations::Generation;
use rnaa_storage::manifest::{ManifestArtifact, StageManifest};
use rnaa_storage::model::{QuantArtifacts, ReferenceBundle, RunRecord, VerifiedFile};
use rnaa_storage::paths::ProjectPaths;
use rnaa_storage::references::ReferenceSelection;
use rnaa_storage::util::now_rfc3339;
use serde_json::json;

const PROCESS_MEMORY_BYTES: u128 = 64 * 1024 * 1024;
const QUANT_ALGORITHM_VERSION: u32 = 5;

#[cfg(test)]
fn build_fixture_index(path: &Path, inputs: &[std::path::PathBuf], k: usize) -> Result<()> {
    kallistors::index::build_index(
        path,
        inputs,
        kallistors::index::IndexBuildOptions {
            k,
            ..Default::default()
        },
    )
    .map_err(|error| anyhow::anyhow!("{error}"))
}

fn worker_stack_bytes() -> u64 {
    std::env::var("RUST_MIN_STACK")
        .ok()
        .and_then(|bytes| bytes.parse::<usize>().ok())
        .unwrap_or_default()
        .max(2 * 1024 * 1024) as u64
}

#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct QuantSettings {
    layout: rnaa_storage::LibraryLayout,
    strand: rnaa_storage::config::QuantStrand,
    single_fragment_length: Option<f64>,
    single_fragment_sd: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    paired_sampling_threads: Option<usize>,
    preprocess: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    payload_format: Option<String>,
}

fn quant_request<'a>(
    run: &RunRecord,
    index_sha256: &str,
    config: &ProjectConfig,
    inputs: impl IntoIterator<Item = &'a ManifestArtifact>,
) -> rnaa_storage::fingerprint::StageRequest<QuantSettings> {
    use rnaa_storage::fingerprint::{InputIdentity, StageRequest};
    let single = run.library_layout == rnaa_storage::LibraryLayout::Single;
    let paired = run.library_layout == rnaa_storage::LibraryLayout::Paired;
    StageRequest::new(
        "quant",
        QUANT_ALGORITHM_VERSION,
        QuantSettings {
            layout: run.library_layout,
            strand: config.quant.strand,
            single_fragment_length: single.then_some(config.quant.single_fragment_length),
            single_fragment_sd: single.then_some(config.quant.single_fragment_sd),
            paired_sampling_threads: paired.then_some(config.quant.threads.max(1)),
            preprocess: config.quant.preprocess,
            payload_format: Some(rnaa_formats::quant_h5::FORMAT.into()),
        },
    )
    .with_engines(crate::engines::kallistors_identity())
    .with_inputs(inputs.into_iter().map(InputIdentity::from).collect())
    .with_dependencies(BTreeMap::from([(
        "reference_index".into(),
        index_sha256.into(),
    )]))
}

pub fn quant_request_value(
    run: &RunRecord,
    index_sha256: &str,
    config: &ProjectConfig,
    inputs: &[ManifestArtifact],
) -> Result<rnaa_storage::fingerprint::StageRequest<serde_json::Value>> {
    Ok(serde_json::from_value(serde_json::to_value(
        quant_request(run, index_sha256, config, inputs),
    )?)?)
}

pub fn quant_request_digest(
    run: &RunRecord,
    index_sha256: &str,
    config: &ProjectConfig,
    inputs: &[ManifestArtifact],
) -> Result<String> {
    quant_request(run, index_sha256, config, inputs).digest()
}

fn bind_quant_request(
    manifest: &mut StageManifest,
    request: &rnaa_storage::fingerprint::StageRequest<serde_json::Value>,
    inputs: Vec<ManifestArtifact>,
    fence: &rnaa_storage::Fence<'_>,
) -> Result<()> {
    use rnaa_storage::fingerprint::InputIdentity;
    if request.stage != "quant"
        || !request
            .inputs
            .iter()
            .cloned()
            .eq(inputs.iter().map(InputIdentity::from))
    {
        anyhow::bail!("quantification request differs from its inputs");
    }
    for input in &inputs {
        if !input.matches_file_checked(fence)? {
            return Err(
                rnaa_storage::error::Condition::InputChanged.with_message(format_args!(
                    "quantification input changed while computing: {}",
                    input.path
                )),
            );
        }
    }
    fence.poll()?;
    manifest.set_request(request, &request.digest()?)?;
    // Preserve historical preprocessing provenance when quantification is repeated
    // from retained trimmed reads after the original FASTQs have been removed.
    #[derive(serde::Serialize)]
    struct InputLineage<'a> {
        input_lineage: &'a [ManifestArtifact],
    }
    let lineage = std::mem::replace(&mut manifest.input_artifacts, inputs);
    manifest.extend_parameters(&InputLineage {
        input_lineage: &lineage,
    })
}
