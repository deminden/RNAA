#[cfg(test)]
mod engine_upgrade_tests;
mod native;
mod resources;
mod short_reads;
pub(crate) mod streamed;
use std::collections::BTreeMap;
use std::fs;
use std::io::{BufRead, BufReader, Read};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, anyhow, bail};
use rnaa_storage::Fence;
use rnaa_storage::config::ProjectConfig;
use rnaa_storage::engines::FASTERP;
use rnaa_storage::fingerprint::{InputIdentity, StageRequest};
use rnaa_storage::generations::Generation;
use rnaa_storage::manifest::{ManifestArtifact, StageManifest};
use rnaa_storage::model::{ArtifactKind, LibraryLayout, RunRecord};
use rnaa_storage::util::{file_size, now_rfc3339};

pub use native::run_preprocessing;
pub use short_reads::{GATE, LEAST_LENGTH, REFUSE_EARLY, least_pass_rate, short_mate_advice};
pub use streamed::{Handoff, MAX_THREADS as MAX_STREAM_THREADS, THROUGH_FILES};

#[derive(Debug)]
pub struct PreprocessOutput {
    pub fastqs: Vec<ManifestArtifact>,
    pub report: ManifestArtifact,
    pub manifest: ManifestArtifact,
    pub tool_version: String,
    pub passed_reads: usize,
}

/// Version 5 runs fasterp's fastp-compatible engine, which finds and trims
/// adapters in single-end reads.
const ALGORITHM_VERSION: u32 = 5;

pub type PreprocessRequest<'a> = StageRequest<PreprocessSettings<'a>>;

#[derive(Clone, serde::Serialize)]
pub struct PreprocessSettings<'a> {
    layout: LibraryLayout,
    strict: bool,
    max_input_mb: usize,
    qc_gate: &'a rnaa_storage::config::PreprocessQcGate,
}

pub fn request_from_inputs<'a>(
    run: &RunRecord,
    inputs: &[ManifestArtifact],
    config: &'a ProjectConfig,
) -> PreprocessRequest<'a> {
    StageRequest::new(
        "preprocess",
        ALGORITHM_VERSION,
        PreprocessSettings {
            layout: run.library_layout,
            strict: config.quant.preprocess_strict,
            max_input_mb: config.quant.preprocess_max_input_mb,
            qc_gate: &config.quant.qc_gate,
        },
    )
    .with_engines(BTreeMap::from([
        ("fasterp".into(), FASTERP.into()),
        (
            "dependency_lock".into(),
            rnaa_storage::engines::FASTERP_DEPENDENCIES_SHA256.into(),
        ),
    ]))
    .with_inputs(inputs.iter().map(InputIdentity::from).collect())
}

#[derive(serde::Serialize)]
struct ProcessingParameters {
    algorithm_version: u32,
    layout: LibraryLayout,
    engine_version: &'static str,
    dependency_lock: &'static str,
}

fn scientific_parameters(run: &RunRecord) -> ProcessingParameters {
    ProcessingParameters {
        algorithm_version: ALGORITHM_VERSION,
        layout: run.library_layout,
        engine_version: FASTERP,
        dependency_lock: rnaa_storage::engines::FASTERP_DEPENDENCIES_SHA256,
    }
}

pub fn processing_identity_matches(run: &RunRecord, manifest: &StageManifest) -> bool {
    if !manifest.matches_identity("preprocess", &run.run_accession) {
        return false;
    }
    let (Some(parameters), Ok(serde_json::Value::Object(expected))) = (
        manifest.parameters.as_object(),
        serde_json::to_value(scientific_parameters(run)),
    ) else {
        return false;
    };
    let mut scientific = parameters
        .iter()
        .filter(|(key, _)| !matches!(key.as_str(), "execution_metrics" | "resource_execution"));
    scientific.clone().count() == expected.len()
        && scientific.all(|(key, value)| expected.get(key) == Some(value))
}

#[derive(serde::Serialize)]
struct BypassParameters<'a> {
    bypass: bool,
    engine_error: &'a str,
}

#[derive(serde::Deserialize)]
struct BypassFlag {
    bypass: bool,
}

pub fn recorded_bypass(manifest: &StageManifest) -> bool {
    manifest
        .decode_parameters::<BypassFlag>()
        .is_ok_and(|value| value.bypass)
}

fn output_paths(
    run: &RunRecord,
    out_dir: &Path,
) -> Result<(ArtifactKind, PathBuf, Option<PathBuf>)> {
    match run.library_layout.of_reads() {
        LibraryLayout::Single => Ok((
            ArtifactKind::FastqTrimmedSingle,
            out_dir.join("trimmed.fastq.gz"),
            None,
        )),
        LibraryLayout::Paired => Ok((
            ArtifactKind::FastqTrimmedR1,
            out_dir.join("trimmed.R1.fastq.gz"),
            Some(out_dir.join("trimmed.R2.fastq.gz")),
        )),
        _ => bail!("preprocessing requires a known library layout"),
    }
}

/// Called only for an explicitly permitted engine-error bypass in an unpublished
/// directory. Remove partial engine outputs so no stale trimmed reads become live.
pub fn bypass(
    run: &RunRecord,
    generation: &Generation,
    config: &ProjectConfig,
    inputs: &[ManifestArtifact],
    error: &str,
    fence: &Fence<'_>,
) -> Result<PreprocessOutput> {
    if config.quant.preprocess_strict {
        bail!("preprocessing bypass is disabled");
    }
    let started_at = now_rfc3339();
    let measurement = rnaa_runtime::metrics::Measurement::start();
    for input in inputs {
        input.require_current(
            fence,
            format_args!(
                "preprocessing input changed during execution: {}",
                input.path
            ),
        )?;
    }
    let out_dir = generation.writable_preprocess_dir(&run.run_accession, fence)?;
    if out_dir.exists() {
        fs::remove_dir_all(&out_dir)?;
    }
    fs::create_dir_all(&out_dir)?;
    let report_json = out_dir.join("fasterp.json");
    let report_witness = ManifestArtifact::write_json_checked(
        ArtifactKind::PreprocessReport.as_str(),
        &report_json,
        &serde_json::json!({"mode":"bypass",
        "passed_reads":0, "failed_reads":0, "threads":config.quant.preprocess_threads}),
        None,
        fence,
    )?;
    let envelope = StageManifest::completed("preprocess", run.run_accession.clone(), started_at);
    let mut manifest = StageManifest {
        parameters: serde_json::to_value(BypassParameters {
            bypass: true,
            engine_error: error,
        })?,
        input_artifacts: inputs.to_vec(),
        output_artifacts: vec![report_witness.clone()],
        notes: vec!["Explicit engine-error bypass; quantification must use raw FASTQ.".into()],
        ..envelope
    };
    manifest.set_execution_metrics(&measurement)?;
    finish_output(out_dir, manifest, report_witness, vec![], 0, None, fence)
}

fn finish_output(
    out_dir: PathBuf,
    mut manifest: StageManifest,
    report: ManifestArtifact,
    fastqs: Vec<ManifestArtifact>,
    passed_reads: usize,
    metadata_remaining: Option<&mut u64>,
    fence: &Fence<'_>,
) -> Result<PreprocessOutput> {
    let tool_version = FASTERP.to_owned();
    manifest
        .tool_versions
        .insert("fasterp".into(), tool_version.clone());
    let path = out_dir.join("rnaa_preprocess_manifest.json");
    let kind = ArtifactKind::Manifest.as_str();
    let witness = match metadata_remaining {
        Some(remaining) => resources::write_metadata(kind, &path, &manifest, remaining, fence)?,
        None => ManifestArtifact::write_json_checked(kind, &path, &manifest, None, fence)?,
    };
    Ok(PreprocessOutput {
        fastqs,
        report,
        manifest: witness,
        tool_version,
        passed_reads,
    })
}

fn outputs_ready(read1: &Path, read2: Option<&Path>, report: &Path, allow_empty: bool) -> bool {
    let reads_ready = |path: &Path| {
        if !path.is_file() {
            return false;
        }
        // A valid empty gzip stream still occupies bytes on disk.
        let Ok(mut input) = fs::File::open(path).map(BufReader::new) else {
            return false;
        };
        if !input
            .fill_buf()
            .is_ok_and(|bytes| bytes.starts_with(&[0x1f, 0x8b]))
        {
            return false;
        }
        flate2::bufread::MultiGzDecoder::new(input)
            .read(&mut [0_u8])
            .is_ok_and(|read| read == usize::from(!allow_empty))
    };
    file_size(report).unwrap_or_default() > 0 && reads_ready(read1) && read2.is_none_or(reads_ready)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::run_attempt::RunAttempt;
    use rnaa_storage::generations::OutputGroup;
    use rnaa_storage::model::LibraryLayout;
    use rnaa_storage::state::RunState;

    impl RunAttempt {
        pub(super) fn preprocess(
            &self,
            inputs: &[ManifestArtifact],
            config: &ProjectConfig,
        ) -> Result<PreprocessOutput> {
            run_preprocessing(
                &self.run,
                inputs,
                &self.generation,
                config,
                (&self.resources, 0),
                &self.lease.database().job_fence(),
            )
        }
    }

    #[test]
    fn native_preprocessing_reads_all_gzip_members_and_requires_a_fresh_destination() -> Result<()>
    {
        let temp = tempfile::tempdir()?;
        let source = temp.path().join("source.fastq.gz");
        let sequence = "ACGTTCGATCGGATCGATCGATCGATGCTAGCTAGCATCGATCGTAGCTAGCTAGCTGACTGATCGATCGTAGCTAGCTGATCGTAGCTAGCTAGCATCGA";
        let read = format!("@read\n{sequence}\n+\n{}\n", "I".repeat(sequence.len()));
        // A single registered file may contain multiple concatenated gzip members.
        // Exercise the actual preprocessor reader rather than validation alone.
        fs::write(&source, crate::fastq::gzip_fixture(&read)?.repeat(2))?;
        let run = crate::test_support::run_record(
            "test",
            "RUN",
            LibraryLayout::Single,
            RunState::Verified,
        );
        let input = ManifestArtifact::snapshot("FASTQ_SINGLE", &source)?;
        let mut config = ProjectConfig::default();
        config.quant.preprocess_threads = 1;
        config.resources.pool_root = temp.path().join("pool").display().to_string();
        let attempt = RunAttempt::start(temp.path(), run, &config, OutputGroup::Preprocess)?;
        let process = || attempt.preprocess(std::slice::from_ref(&input), &config);
        let first = process()?;
        assert_eq!(first.passed_reads, 2);
        let compressed_path = &first.fastqs[0].path;
        let compressed = fs::read(compressed_path)?;
        assert!(compressed.starts_with(&[0x1f, 0x8b]));
        let mut original = Vec::new();
        flate2::read::MultiGzDecoder::new(compressed.as_slice()).read_to_end(&mut original)?;
        assert_eq!(original, read.repeat(2).as_bytes());

        assert!(process().is_err());
        assert_eq!(fs::read(compressed_path)?, compressed);
        Ok(())
    }
}
