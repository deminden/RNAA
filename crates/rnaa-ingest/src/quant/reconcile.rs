//! Payload/scientific validity is distinct from current physical input admission.
use super::{ProducedQuant, QuantSettings, SamplingThreads, quant_request};
use anyhow::Result;
use rnaa_storage::{
    Fence, ManifestArtifact, ProjectConfig, ProjectPaths, QuantArtifacts, RunRecord, StageManifest,
    VerifiedFile,
    fingerprint::{InputIdentity, RetainedInput, StageRequest},
    generations::VerifiedGenerationReuse,
    shared_store::SharedResult,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    path::Path,
};

pub struct VerifiedQuantResult {
    produced: ProducedQuant,
    request_sha256: String,
    paired_sampling_threads: Option<usize>,
}

pub struct CountInputEvidence<'a> {
    pub binding: Option<&'a [ManifestArtifact]>,
    pub registered: &'a [VerifiedFile],
    pub retained: &'a [RetainedInput],
}

/// Read a count result using the output witnesses already verified by storage.
pub fn read_quant_result<'a>(
    run: &RunRecord,
    paths: &ProjectPaths,
    request_sha256: &str,
    file_witness: impl Fn(&Path) -> Option<&'a ManifestArtifact>,
    fence: &Fence<'_>,
) -> Result<Option<VerifiedQuantResult>> {
    let artifacts = QuantArtifacts::for_run(paths, &run.run_accession);
    let [Some(abundance), Some(stats)] = artifacts.data_paths().map(&file_witness) else {
        return Ok(None);
    };
    let Some(witness) = file_witness(&artifacts.manifest_path) else {
        return Ok(None);
    };
    let Some(manifest) = witness.read_json_checked::<StageManifest>(fence)? else {
        return Ok(None);
    };
    let Some(settings) = manifest_settings(
        &manifest,
        &run.run_accession,
        request_sha256,
        [abundance, stats],
    )?
    else {
        return Ok(None);
    };
    Ok(Some(VerifiedQuantResult {
        produced: ProducedQuant {
            artifacts,
            outputs: [abundance.clone(), stats.clone(), witness.clone()],
            input_artifacts: manifest.input_artifacts,
        },
        request_sha256: request_sha256.into(),
        paired_sampling_threads: settings.paired_sampling_threads,
    }))
}

fn manifest_settings(
    manifest: &StageManifest,
    run: &str,
    request_sha256: &str,
    outputs: [&ManifestArtifact; 2],
) -> Result<Option<QuantSettings>> {
    #[derive(serde::Deserialize)]
    struct Payload<'a> {
        payload_format: &'a str,
    }
    if manifest.schema_version != 1
        || manifest.stage != "quant"
        || manifest.id != run
        || manifest.input_artifacts.is_empty()
        || manifest.request_sha256() != Some(request_sha256)
        || !manifest
            .decode_parameters::<Payload<'_>>()
            .is_ok_and(|p| p.payload_format == rnaa_formats::quant_h5::FORMAT)
        || manifest.output_artifacts.len() != outputs.len()
        || outputs[0].path == outputs[1].path
        || !outputs.into_iter().all(|witness| {
            witness.bytes > 0
                && manifest
                    .output_artifacts
                    .iter()
                    .any(|file| file.same_file_identity(witness))
        })
    {
        return Ok(None);
    }
    Ok(manifest
        .verified_request::<QuantSettings>()?
        .map(|request| request.parameters))
}

pub fn shared_quant_matches(
    source: &SharedResult,
    expected: &StageRequest<serde_json::Value>,
    digest: &str,
    fence: &Fence<'_>,
) -> Result<bool> {
    #[derive(serde::Deserialize)]
    struct Producer<'a> {
        engine: &'a str,
    }
    let manifest = source.manifest(fence)?;
    let [abundance, stats] = QuantArtifacts::DATA_KINDS.map(|kind| source.artifact(kind));
    let outputs = [abundance?, stats?];
    let mut expected_inputs = expected.inputs.clone();
    expected_inputs.sort_unstable();
    Ok(
        manifest_settings(&manifest, &source.head().subject, digest, outputs)?.is_some()
            && manifest
                .decode_parameters::<Producer<'_>>()
                .is_ok_and(|p| p.engine == "kallistors")
            && manifest.tool_versions.get("kallistors") == expected.engines.get("kallistors")
            && manifest
                .input_artifacts
                .iter()
                .all(|input| input.checksum_type == "sha256")
            && InputIdentity::sorted(&manifest.input_artifacts) == expected_inputs,
    )
}

fn scientific_match(
    run: &RunRecord,
    index_digest: &str,
    config: &ProjectConfig,
    result: &VerifiedQuantResult,
    inputs: &[ManifestArtifact],
    sampling: SamplingThreads,
) -> Result<bool> {
    let consumed = result.input_artifacts();
    let originals_omitted = consumed.iter().all(|input| !input.is_raw_fastq())
        && consumed
            .iter()
            .any(|input| input.kind.starts_with("FASTQ_TRIMMED_"));
    // Additional originals are provenance observations whose ancestry the caller
    // verifies through the immutable preprocessing producer, not extra engine input.
    let inputs = inputs
        .iter()
        .filter(|input| !originals_omitted || !input.is_raw_fastq());
    let mut request = quant_request(run, index_digest, config, inputs);
    request.inputs.sort_unstable();
    if request.inputs != InputIdentity::sorted(consumed) {
        return Ok(false);
    }
    if sampling == SamplingThreads::Recorded && request.parameters.paired_sampling_threads.is_some()
    {
        let Some(threads) = result
            .paired_sampling_threads
            .filter(|threads| *threads > 0)
        else {
            return Ok(false);
        };
        request.parameters.paired_sampling_threads = Some(threads);
    }
    Ok(request.digest()? == result.request_sha256)
}

/// Validate an immutable result's science and complete outputs. The caller must
/// separately prove current source/processing/QC admission and input ownership or
/// authorized pruning before selecting it.
pub fn historical_quant_matches(
    run: &RunRecord,
    index_digest: &str,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    inputs: &[ManifestArtifact],
    verified: &VerifiedGenerationReuse,
    fence: &Fence<'_>,
) -> Result<bool> {
    let Some(result) = read_quant_result(
        run,
        paths,
        &verified.head().request_sha256,
        |path| verified.file_witness(path),
        fence,
    )?
    else {
        return Ok(false);
    };
    scientific_match(
        run,
        index_digest,
        config,
        &result,
        inputs,
        SamplingThreads::Requested,
    )
}

impl VerifiedQuantResult {
    pub fn input_artifacts(&self) -> &[ManifestArtifact] {
        self.produced.input_artifacts()
    }

    /// Reuse the parsed result to verify the current scientific request and
    /// count input ownership, including explicitly retained pruning evidence.
    pub fn reconcile(
        self,
        run: &RunRecord,
        index_digest: &str,
        config: &ProjectConfig,
        evidence: CountInputEvidence<'_>,
        sampling: SamplingThreads,
        fence: &Fence<'_>,
    ) -> Result<Option<(ProducedQuant, String)>> {
        let inputs = evidence.binding.unwrap_or_else(|| self.input_artifacts());
        if !scientific_match(run, index_digest, config, &self, inputs, sampling)?
            || !reconcile_inputs(&self.produced.outputs[2].checksum, inputs, &evidence, fence)?
        {
            return Ok(None);
        }
        Ok(Some((self.produced, self.request_sha256)))
    }
}

fn reconcile_inputs(
    manifest_sha256: &str,
    inputs: &[ManifestArtifact],
    evidence: &CountInputEvidence<'_>,
    fence: &Fence<'_>,
) -> Result<bool> {
    let mut registered = BTreeMap::new();
    for file in evidence.registered {
        if registered
            .insert(file.path.display().to_string(), file)
            .is_some()
        {
            return Ok(false);
        }
    }
    let mut paths = BTreeSet::new();
    for input in inputs {
        fence.check()?;
        if !paths.insert(&input.path) {
            return Ok(false);
        }
        let authorized = evidence
            .retained
            .iter()
            .any(|record| record.generation_sha256 == manifest_sha256 && record.artifact == *input);
        if let Some(file) = registered.remove(&input.path) {
            if file.artifact_kind.as_str() != input.kind {
                return Ok(false);
            }
        } else if !authorized {
            return Ok(false);
        }
        if Path::new(&input.path).exists() {
            if !input.matches_file_checked(fence)? {
                return Ok(false);
            }
        } else if !authorized {
            return Ok(false);
        }
    }
    Ok(registered.is_empty())
}
