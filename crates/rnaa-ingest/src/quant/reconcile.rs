//! Payload/scientific validity is distinct from current physical input admission.
use super::{QuantSettings, SamplingThreads, quant_request};
use anyhow::Result;
use rnaa_storage::{
    Fence, ManifestArtifact, ProjectConfig, QuantArtifacts, RunRecord, StageManifest,
    fingerprint::{InputIdentity, RetainedInput},
    shared_store::SharedResult,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    path::Path,
};

pub struct VerifiedQuantResult {
    input_artifacts: Vec<ManifestArtifact>,
    manifest_sha256: String,
    request_sha256: String,
    paired_sampling_threads: Option<usize>,
}

pub struct CountInputEvidence<'a> {
    pub binding: Option<&'a [ManifestArtifact]>,
    pub registered: &'a [ManifestArtifact],
    pub retained: &'a [RetainedInput],
}

/// Read a count result using the output witnesses already verified by storage.
pub fn read_quant_result<'a>(
    artifacts: &QuantArtifacts,
    request_sha256: &str,
    file_witness: impl Fn(&Path) -> Option<&'a ManifestArtifact>,
    fence: &Fence<'_>,
) -> Result<Option<VerifiedQuantResult>> {
    let [Some(abundance), Some(stats)] = artifacts.data_paths().map(&file_witness) else {
        return Ok(None);
    };
    let Some(witness) = file_witness(&artifacts.manifest_path) else {
        return Ok(None);
    };
    let Some(manifest) = witness.read_json_checked::<StageManifest>(fence)? else {
        return Ok(None);
    };
    let Some(settings) = verified_manifest_settings(
        &manifest,
        &artifacts.run_accession,
        request_sha256,
        [abundance, stats],
    )?
    else {
        return Ok(None);
    };
    Ok(Some(VerifiedQuantResult {
        input_artifacts: manifest.input_artifacts,
        manifest_sha256: witness.checksum.clone(),
        request_sha256: request_sha256.into(),
        paired_sampling_threads: settings.paired_sampling_threads,
    }))
}

fn verified_manifest_settings(
    manifest: &StageManifest,
    run: &str,
    request_sha256: &str,
    outputs: [&ManifestArtifact; 2],
) -> Result<Option<QuantSettings>> {
    #[derive(serde::Deserialize)]
    struct Payload<'a> {
        engine: &'a str,
        payload_format: &'a str,
    }
    if !manifest.matches_identity("quant", run)
        || manifest.input_artifacts.is_empty()
        || manifest
            .input_artifacts
            .iter()
            .any(|input| input.checksum_type != "sha256")
        || manifest.request_sha256() != Some(request_sha256)
        || !manifest.decode_parameters::<Payload<'_>>().is_ok_and(|p| {
            p.engine == "kallistors" && p.payload_format == rnaa_formats::quant_h5::FORMAT
        })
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
        .filter(|request| {
            manifest.tool_versions.get("kallistors") == request.engines.get("kallistors")
                && InputIdentity::matches_artifacts(&request.inputs, &manifest.input_artifacts)
        })
        .map(|request| request.parameters))
}

pub fn shared_quant_matches(source: &SharedResult, fence: &Fence<'_>) -> Result<bool> {
    let manifest = source.manifest(fence)?;
    let [abundance, stats] = QuantArtifacts::DATA_KINDS.map(|kind| source.artifact(kind));
    let head = source.head();
    Ok(verified_manifest_settings(
        &manifest,
        &head.subject,
        &head.request_sha256,
        [abundance?, stats?],
    )?
    .is_some())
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
        && consumed.iter().any(ManifestArtifact::is_trimmed_fastq);
    // Additional originals are provenance observations whose ancestry the caller
    // verifies through the immutable preprocessing producer, not extra engine input.
    let inputs = inputs
        .iter()
        .filter(|input| !originals_omitted || !input.is_raw_fastq());
    let mut request = quant_request(run, index_digest, config, inputs);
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

impl VerifiedQuantResult {
    pub fn input_artifacts(&self) -> &[ManifestArtifact] {
        &self.input_artifacts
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
    ) -> Result<bool> {
        let inputs = evidence.binding.unwrap_or_else(|| self.input_artifacts());
        Ok(
            scientific_match(run, index_digest, config, &self, inputs, sampling)?
                && reconcile_inputs(&self.manifest_sha256, inputs, &evidence, fence)?,
        )
    }
}

fn reconcile_inputs(
    manifest_sha256: &str,
    inputs: &[ManifestArtifact],
    evidence: &CountInputEvidence<'_>,
    fence: &Fence<'_>,
) -> Result<bool> {
    let mut registered = evidence
        .registered
        .iter()
        .map(|file| (file.path.as_str(), file.kind.as_str()))
        .collect::<BTreeMap<_, _>>();
    if registered.len() != evidence.registered.len() {
        return Ok(false);
    }
    let mut paths = BTreeSet::new();
    for input in inputs {
        fence.check()?;
        let path = Path::new(&input.path);
        let role = registered.remove(input.path.as_str());
        if !paths.insert(&input.path) || role.is_some_and(|kind| kind != input.kind) {
            return Ok(false);
        }
        let present = path.exists();
        if (role.is_none() || !present)
            && !evidence.retained.iter().any(|record| {
                record.generation_sha256 == manifest_sha256 && record.artifact == *input
            })
        {
            return Ok(false);
        }
        if present && !input.matches_file_checked(fence)? {
            return Ok(false);
        }
    }
    Ok(registered.is_empty())
}

#[cfg(test)]
mod tests {
    use super::*;
    use rnaa_storage::{LibraryLayout, RunState};

    #[test]
    fn count_manifest_binds_artifacts_to_its_verified_request() -> Result<()> {
        let run = RunRecord::new(
            "project",
            "study",
            "RUN",
            LibraryLayout::Paired,
            RunState::QuantDone,
        );
        let artifact = |kind, path, digest: &str| {
            ManifestArtifact::from_sha256(kind, Path::new(path), digest.repeat(64), 100)
        };
        let inputs = vec![
            artifact("FASTQ_R1", "first.fastq", "1"),
            artifact("FASTQ_R2", "second.fastq", "2"),
        ];
        let outputs = [
            artifact("ABUNDANCE.H5", "abundance.h5", "3"),
            artifact("RUN_INFO.JSON", "run_info.json", "4"),
        ];
        let request = quant_request(&run, "index", &ProjectConfig::default(), &inputs);
        let digest = request.digest()?;
        let mut manifest = StageManifest::completed("quant", "RUN", "fixture".into());
        manifest.parameters = serde_json::json!({
            "engine": "kallistors",
            "payload_format": rnaa_formats::quant_h5::FORMAT,
        });
        manifest.tool_versions.clone_from(&request.engines);
        manifest.input_artifacts = inputs;
        manifest.output_artifacts = outputs.to_vec();
        manifest.set_request(&request, &digest)?;
        let verify = |manifest: &StageManifest| {
            verified_manifest_settings(manifest, "RUN", &digest, [&outputs[0], &outputs[1]])
        };
        assert!(verify(&manifest)?.is_some());

        manifest.input_artifacts.reverse();
        assert!(verify(&manifest)?.is_none());
        manifest.input_artifacts.reverse();
        manifest.input_artifacts[0].checksum = "5".repeat(64);
        assert!(verify(&manifest)?.is_none());
        Ok(())
    }
}
