mod bootstraps;
pub use bootstraps::{Kallisto, write_draws, write_kallisto};
pub mod classes;
pub mod direct;
mod external;
mod index_group;
mod index_plan;
mod native;
pub use native::ASSUMED_FRAGMENTS;
mod orientation;
mod pairing;
mod policy;
mod read_summary;
mod reconcile;
mod resources;
mod unique;
pub use external::{declare_external_quant_batch, external_quant_matches};
pub use index_group::{QuantIndexGroup, QuantIndexStats};
pub use index_plan::QuantIndexPlan;
pub use policy::{InputPolicy, source_binding_current};
pub use reconcile::{CountInputEvidence, read_quant_result, recount_reason, shared_quant_matches};
use rnaa_storage::fingerprint::{InputIdentity, StageRequest};

pub type QuantRequest = StageRequest<QuantSettings>;

/// A quantification request selects the mapping threads; a consumer checks
/// the selected count input with its recorded sampling settings.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum SamplingThreads {
    Requested,
    Recorded,
}

/// Destination for completed quantification files and their producer manifest.
pub struct QuantDestination<'a> {
    pub paths: &'a ProjectPaths,
    pub generation: &'a Generation,
    pub request: &'a QuantRequest,
    pub reference_manifest: &'a Path,
    pub reference_binding: Option<&'a ReferenceSelection>,
    pub inputs: Vec<ManifestArtifact>,
    pub preprocessing_inputs: Vec<ManifestArtifact>,
    /// The extraction whose reads may have been mapped already.
    pub extraction: Option<&'a str>,
}

/// Keep the witnesses written into the manifest and the digest of that document.
pub struct ProducedQuant {
    pub artifacts: QuantArtifacts,
    /// Abundance, run statistics and manifest, then the optional files.
    pub outputs: Vec<ManifestArtifact>,
    input_artifacts: Vec<ManifestArtifact>,
}

/// The kinds of a manifest's optional outputs, or nothing if a file is not one.
fn optional_outputs(
    artifacts: &QuantArtifacts,
    files: &[ManifestArtifact],
) -> Option<BTreeSet<&'static str>> {
    files
        .iter()
        .map(|file| {
            artifacts
                .optional_paths()
                .into_iter()
                .find(|(_, path)| file.path() == *path && file.checksum_type == "sha256")
                .map(|(kind, _)| kind.as_str())
        })
        .collect()
}

impl ProducedQuant {
    pub fn write(
        artifacts: QuantArtifacts,
        mut manifest: StageManifest,
        reference: Option<&ReferenceSelection>,
        maximum: u64,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let [abundance, stats, optional @ ..] = manifest.output_artifacts.as_slice() else {
            anyhow::bail!("quantification requires abundance and run statistics witnesses");
        };
        anyhow::ensure!(
            Path::new(&abundance.path) == artifacts.abundance_h5
                && Path::new(&stats.path) == artifacts.run_info_json
                && abundance.checksum_type == "sha256"
                && stats.checksum_type == "sha256"
                && optional_outputs(&artifacts, optional)
                    .is_some_and(|known| known.len() == optional.len())
                && manifest.matches_identity("quant", &artifacts.run_accession),
            "quantification producer manifest has an invalid output contract"
        );
        let mut outputs = manifest.output_artifacts.clone();
        #[derive(serde::Serialize)]
        struct Binding<'a> {
            reference_binding: &'a ReferenceSelection,
        }
        if let Some(reference_binding) = reference {
            manifest.extend_parameters(&Binding { reference_binding })?;
        }
        let witness = ManifestArtifact::write_json_encoding(
            "MANIFEST",
            &artifacts.manifest_path,
            &manifest,
            maximum,
            rnaa_runtime::json::Layout::Compact,
            fence,
        )?;
        outputs.insert(2, witness);
        Ok(Self {
            outputs,
            artifacts,
            input_artifacts: manifest.input_artifacts,
        })
    }

    pub fn input_artifacts(&self) -> &[ManifestArtifact] {
        &self.input_artifacts
    }
}

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::Path;
use std::time::{SystemTime, UNIX_EPOCH};

use anyhow::{Context, Result};
use rnaa_storage::Fence;
use rnaa_storage::config::ProjectConfig;
use rnaa_storage::generations::Generation;
use rnaa_storage::manifest::{ManifestArtifact, StageManifest};
use rnaa_storage::model::{ArtifactKind, QuantArtifacts, RunRecord};
use rnaa_storage::paths::ProjectPaths;
use rnaa_storage::references::ReferenceSelection;
use rnaa_storage::util::now_rfc3339;
use serde_json::json;

const PROCESS_MEMORY_BYTES: u128 = 64 * 1024 * 1024;
const QUANT_ALGORITHM_VERSION: u32 = 6;
const STRAND_FILTER_VERSION: u32 = 1;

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
pub struct QuantSettings {
    layout: rnaa_storage::LibraryLayout,
    /// The layout is not the declared one, but was taken from the reads. Counts
    /// that were made without a check of the pairs do not answer such a request.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    layout_from_reads: bool,
    strand: rnaa_storage::config::QuantStrand,
    /// How a strand given by the user is applied. RNAA 0.7.1 and earlier did
    /// not filter by library orientation then, and recorded nothing here.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    strand_filter: Option<u32>,
    /// The transcript-to-gene table that unique fragments were counted with.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    unique_counts: Option<String>,
    /// Counts of RNAA before 0.13 have no bootstraps and stay valid.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    bootstraps: Option<bootstraps::Settings>,
    /// Counts stay valid with and without the file of classes.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    classes: bool,
    single_fragment_length: Option<f64>,
    single_fragment_sd: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    paired_sampling_threads: Option<usize>,
    preprocess: bool,
    payload_format: String,
}

/// One setting that counts were made with, and its value in `rnaa.toml`.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct SettingDifference {
    pub key: &'static str,
    pub counts: String,
    pub config: String,
}

impl QuantSettings {
    /// The optional files that come with the counts.
    pub fn optional_outputs(&self) -> Vec<ArtifactKind> {
        let bootstraps = self.bootstraps.as_ref();
        [
            (
                ArtifactKind::QuantUniqueCounts,
                self.unique_counts.is_some(),
            ),
            (ArtifactKind::QuantBootstrapSummary, bootstraps.is_some()),
            (
                ArtifactKind::QuantBootstraps,
                bootstraps.is_some_and(|settings| settings.kept),
            ),
            (ArtifactKind::QuantClasses, self.classes),
        ]
        .into_iter()
        .filter_map(|(kind, present)| present.then_some(kind))
        .collect()
    }

    /// Settings of `rnaa.toml` that differ from the ones these counts used.
    pub fn differences(&self, config: &ProjectConfig) -> Vec<SettingDifference> {
        let strand = |strand: rnaa_storage::config::QuantStrand| {
            serde_json::to_string(&strand).unwrap_or_default()
        };
        let quant = &config.quant;
        let mut found = Vec::new();
        let mut compare = |key, counts: String, config: String| {
            if counts != config {
                found.push(SettingDifference {
                    key,
                    counts,
                    config,
                });
            }
        };
        compare("quant.strand", strand(self.strand), strand(quant.strand));
        compare(
            "quant.preprocess",
            self.preprocess.to_string(),
            quant.preprocess.to_string(),
        );
        for (key, counts, config) in [
            (
                "quant.single_fragment_length",
                self.single_fragment_length,
                quant.single_fragment_length,
            ),
            (
                "quant.single_fragment_sd",
                self.single_fragment_sd,
                quant.single_fragment_sd,
            ),
        ] {
            if let Some(counts) = counts {
                compare(key, counts.to_string(), config.to_string());
            }
        }
        found
    }
}

/// Digests of the reference files that a quantification depends on.
#[derive(Clone, Copy)]
pub struct QuantReference<'a> {
    pub index: &'a str,
    /// The transcript-to-gene table, used only for unique fragments.
    pub mapping: &'a str,
}

impl<'a> From<&'a ReferenceSelection> for QuantReference<'a> {
    fn from(reference: &'a ReferenceSelection) -> Self {
        Self {
            index: &reference.index.checksum,
            mapping: &reference.mapping.checksum,
        }
    }
}

pub fn quant_request<'a>(
    run: &RunRecord,
    reference: QuantReference<'_>,
    config: &ProjectConfig,
    inputs: impl IntoIterator<Item = &'a ManifestArtifact>,
) -> QuantRequest {
    let single = run.library_layout == rnaa_storage::LibraryLayout::Single;
    let paired = run.library_layout.of_reads() == rnaa_storage::LibraryLayout::Paired;
    StageRequest::new(
        "quant",
        QUANT_ALGORITHM_VERSION,
        QuantSettings {
            layout: run.library_layout,
            layout_from_reads: run.layout_change().is_some(),
            strand: config.quant.strand,
            strand_filter: matches!(
                config.quant.strand,
                rnaa_storage::config::QuantStrand::Forward
                    | rnaa_storage::config::QuantStrand::Reverse
            )
            .then_some(STRAND_FILTER_VERSION),
            unique_counts: config
                .quant
                .unique_counts
                .then(|| reference.mapping.to_owned()),
            bootstraps: bootstraps::Settings::of(&config.quant),
            classes: config.quant.keep_classes,
            single_fragment_length: single.then_some(config.quant.single_fragment_length),
            single_fragment_sd: single.then_some(config.quant.single_fragment_sd),
            paired_sampling_threads: paired.then_some(config.quant.sampling_threads()),
            preprocess: config.quant.preprocess,
            payload_format: rnaa_formats::quant_h5::FORMAT.into(),
        },
    )
    .with_engines(crate::engines::kallistors_identity())
    .with_inputs(inputs.into_iter().map(InputIdentity::from).collect())
    .with_dependencies(BTreeMap::from([(
        "reference_index".into(),
        reference.index.into(),
    )]))
}

fn bind_quant_request(
    manifest: &mut StageManifest,
    request: &QuantRequest,
    mapped_in_memory: bool,
    fence: &rnaa_storage::Fence<'_>,
) -> Result<()> {
    let inputs = &manifest.input_artifacts;
    if request.stage != "quant" || !InputIdentity::matches_artifacts(&request.inputs, inputs) {
        anyhow::bail!("quantification request differs from its inputs");
    }
    let files = inputs
        .iter()
        .filter(|input| !(mapped_in_memory && input.is_trimmed_fastq()));
    for input in files {
        input.require_current(
            fence,
            format_args!(
                "quantification input changed while computing: {}",
                input.path
            ),
        )?;
    }
    fence.poll()?;
    manifest.set_request(request, &request.digest()?)
}
