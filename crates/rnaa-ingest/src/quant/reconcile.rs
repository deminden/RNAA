//! Payload/scientific validity is distinct from current physical input admission.
use super::{QuantReference, QuantSettings, SamplingThreads, bootstraps, quant_request};
use anyhow::Result;
use rnaa_storage::{
    ArtifactKind, Fence, ManifestArtifact, ProjectConfig, QuantArtifacts, RunRecord, StageManifest,
    engines::{KALLISTORS_RESULTS, has_kallistors_results},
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
    unique_counts: Option<String>,
    bootstraps: Option<bootstraps::Settings>,
    classes: bool,
    finished_at: String,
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
    let optional: Vec<_> = artifacts
        .optional_paths()
        .into_iter()
        .filter_map(|(kind, path)| Some((kind, file_witness(path)?)))
        .collect();
    let Some(settings) = verified_manifest_settings(
        &manifest,
        &artifacts.run_accession,
        request_sha256,
        [abundance, stats],
        &optional,
    )?
    else {
        return Ok(None);
    };
    Ok(Some(VerifiedQuantResult {
        input_artifacts: manifest.input_artifacts,
        manifest_sha256: witness.checksum.clone(),
        request_sha256: request_sha256.into(),
        paired_sampling_threads: settings.paired_sampling_threads,
        unique_counts: settings.unique_counts,
        bootstraps: settings.bootstraps,
        classes: settings.classes,
        finished_at: manifest.finished_at,
    }))
}

fn verified_manifest_settings(
    manifest: &StageManifest,
    run: &str,
    request_sha256: &str,
    outputs: [&ManifestArtifact; 2],
    optional: &[(ArtifactKind, &ManifestArtifact)],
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
        || manifest.output_artifacts.len() != outputs.len() + optional.len()
        || outputs[0].path == outputs[1].path
        || !outputs
            .into_iter()
            .chain(optional.iter().map(|(_, file)| *file))
            .all(|witness| {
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
            request
                .parameters
                .optional_outputs()
                .iter()
                .eq(optional.iter().map(|(kind, _)| kind))
                && manifest
                    .tool_versions
                    .get("kallistors")
                    .is_some_and(|used| {
                        Some(used) == request.engines.get("kallistors")
                            || (has_kallistors_results(used)
                                && request
                                    .engines
                                    .get("kallistors")
                                    .is_some_and(|results| results == KALLISTORS_RESULTS))
                    })
                && InputIdentity::matches_artifacts(&request.inputs, &manifest.input_artifacts)
        })
        .map(|request| request.parameters))
}

pub fn shared_quant_matches(source: &SharedResult, fence: &Fence<'_>) -> Result<bool> {
    let manifest = source.manifest(fence)?;
    let [abundance, stats] = QuantArtifacts::DATA_KINDS.map(|kind| source.artifact(kind));
    let head = source.head();
    let artifacts = QuantArtifacts::in_directory(&head.subject, "".into());
    let optional: Vec<_> = artifacts
        .optional_paths()
        .into_iter()
        .filter_map(|(kind, _)| Some((kind, source.artifact(kind).ok()?)))
        .collect();
    Ok(verified_manifest_settings(
        &manifest,
        &head.subject,
        &head.request_sha256,
        [abundance?, stats?],
        &optional,
    )?
    .is_some())
}

fn scientific_match(
    run: &RunRecord,
    reference: QuantReference<'_>,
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
    let mut request = quant_request(run, reference, config, inputs);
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
    let asked = sampling != SamplingThreads::Recorded;
    if asked && result.is_too_old(config) {
        return Ok(false);
    }
    request.parameters.accept_extras(
        config,
        asked,
        (&result.bootstraps, result.classes, &result.unique_counts),
    );
    Ok(request.digest()? == result.request_sha256)
}

impl QuantSettings {
    /// Counts stay valid with and without files that only some uses need. A command that
    /// asks for such a file counts the runs again that lack it.
    fn accept_extras(
        &mut self,
        config: &ProjectConfig,
        asked: bool,
        (bootstraps, classes, unique_counts): (
            &Option<bootstraps::Settings>,
            bool,
            &Option<String>,
        ),
    ) {
        if !(asked && config.quant.recount_bootstraps) {
            self.bootstraps.clone_from(bootstraps);
        }
        if !(asked && config.quant.recount_classes) {
            self.classes = classes;
        }
        if !(asked && config.quant.unique_counts) {
            self.unique_counts.clone_from(unique_counts);
        }
    }
}

/// Why a command with these settings counts a counted run again, judged from the record
/// of its counts alone. The command itself also checks all files.
pub fn recount_reason(
    run: &RunRecord,
    reference: Option<QuantReference<'_>>,
    config: &ProjectConfig,
    stored: rnaa_storage::fingerprint::StageRequest<serde_json::Value>,
) -> Option<&'static str> {
    if config.quant.recount_before.is_some() {
        return Some("as asked for");
    }
    let Ok(made) = serde_json::from_value::<QuantSettings>(stored.parameters) else {
        return Some("counted by an old version");
    };
    let none = QuantReference {
        index: "",
        mapping: "",
    };
    let wanted = quant_request(run, reference.unwrap_or(none), config, []);
    if reference.is_some() && wanted.dependencies != stored.dependencies {
        return Some("another reference");
    }
    let mut wanted = wanted.parameters;
    if reference.is_none() {
        wanted.unique_counts.clone_from(&made.unique_counts);
    }
    wanted.accept_extras(
        config,
        true,
        (&made.bootstraps, made.classes, &made.unique_counts),
    );
    [
        (wanted.classes != made.classes, "no read classes"),
        (
            wanted.bootstraps != made.bootstraps,
            "not the bootstraps asked for",
        ),
        (
            wanted.unique_counts != made.unique_counts,
            "no unique counts",
        ),
        (wanted != made, "other settings"),
    ]
    .into_iter()
    .find_map(|(differs, reason)| differs.then_some(reason))
}

impl VerifiedQuantResult {
    /// Whether the command asked to make counts of this age again.
    pub fn is_too_old(&self, config: &ProjectConfig) -> bool {
        use chrono::DateTime;
        config
            .quant
            .recount_before
            .as_deref()
            .is_some_and(|before| {
                match (
                    DateTime::parse_from_rfc3339(&self.finished_at),
                    DateTime::parse_from_rfc3339(before),
                ) {
                    (Ok(finished), Ok(before)) => finished < before,
                    _ => true,
                }
            })
    }

    pub fn input_artifacts(&self) -> &[ManifestArtifact] {
        &self.input_artifacts
    }

    /// Reuse the parsed result to verify the current scientific request and
    /// count input ownership, including explicitly retained pruning evidence.
    pub fn reconcile(
        self,
        run: &RunRecord,
        reference: QuantReference<'_>,
        config: &ProjectConfig,
        evidence: CountInputEvidence<'_>,
        sampling: SamplingThreads,
        fence: &Fence<'_>,
    ) -> Result<bool> {
        let inputs = evidence.binding.unwrap_or_else(|| self.input_artifacts());
        Ok(
            scientific_match(run, reference, config, &self, inputs, sampling)?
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

    const REFERENCE: QuantReference<'_> = QuantReference {
        index: "index",
        mapping: "mapping",
    };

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
        let mut config = ProjectConfig::default();
        config.quant.bootstraps = 0;
        config.quant.keep_classes = false;
        let request = quant_request(&run, REFERENCE, &config, &inputs);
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
            verified_manifest_settings(manifest, "RUN", &digest, [&outputs[0], &outputs[1]], &[])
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
