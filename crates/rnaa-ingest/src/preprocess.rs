#[cfg(test)]
mod engine_upgrade_tests;
mod native;
mod resources;
use std::collections::BTreeMap;
use std::fs;
use std::io::{BufRead, BufReader, Read};
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, anyhow, bail};
use fasterp::{NativeBatchWindow, NativeProcessOptions, version as fasterp_version};
use rnaa_storage::Fence;
use rnaa_storage::config::ProjectConfig;
use rnaa_storage::generations::Generation;
use rnaa_storage::manifest::{ManifestArtifact, StageManifest};
use rnaa_storage::model::{ArtifactKind, LibraryLayout, RunRecord, VerifiedFile};
use rnaa_storage::util::{file_size, now_rfc3339};

pub use native::run_preprocessing;

#[derive(Debug)]
pub struct PreprocessOutput {
    pub fastqs: Vec<VerifiedFile>,
    pub report: ManifestArtifact,
    pub manifest: ManifestArtifact,
    pub tool_version: String,
    pub passed_reads: usize,
}

#[derive(serde::Serialize)]
struct PreprocessOptions<'a> {
    layout: LibraryLayout,
    strict: bool,
    max_input_mb: usize,
    qc_gate: &'a rnaa_storage::config::PreprocessQcGate,
}

pub fn request_from_inputs(
    run: &RunRecord,
    inputs: &[ManifestArtifact],
    config: &ProjectConfig,
) -> Result<rnaa_storage::fingerprint::StageRequest<serde_json::Value>> {
    use rnaa_storage::fingerprint::{InputIdentity, StageRequest};
    Ok(StageRequest::new(
        "preprocess",
        4,
        serde_json::to_value(PreprocessOptions {
            layout: run.library_layout,
            strict: config.quant.preprocess_strict,
            max_input_mb: config.quant.preprocess_max_input_mb,
            qc_gate: &config.quant.qc_gate,
        })?,
    )
    .with_engines(BTreeMap::from([
        ("fasterp".into(), fasterp_version()),
        (
            "dependency_lock".into(),
            crate::engines::DEPENDENCY_LOCK_SHA256.into(),
        ),
    ]))
    .with_inputs(inputs.iter().map(InputIdentity::from).collect()))
}

#[derive(serde::Serialize)]
struct ProcessingParameters {
    algorithm_version: u32,
    layout: LibraryLayout,
    engine_version: String,
    dependency_lock: &'static str,
}

fn scientific_parameters(run: &RunRecord) -> ProcessingParameters {
    ProcessingParameters {
        algorithm_version: 4,
        layout: run.library_layout,
        engine_version: fasterp_version(),
        dependency_lock: crate::engines::DEPENDENCY_LOCK_SHA256,
    }
}

pub fn processing_identity_matches(run: &RunRecord, manifest: &StageManifest) -> bool {
    let mut parameters = manifest.parameters.clone();
    if let Some(object) = parameters.as_object_mut() {
        object.remove("execution_metrics");
        object.remove("resource_execution");
    }
    manifest.schema_version == 1
        && manifest.stage == "preprocess"
        && manifest.id == run.run_accession
        && serde_json::to_value(scientific_parameters(run))
            .is_ok_and(|expected| parameters == expected)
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
    match run.library_layout {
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
        LibraryLayout::Unknown => bail!("preprocessing requires a known library layout"),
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
        if !input.matches_file_checked(fence)? {
            return Err(
                rnaa_storage::error::Condition::InputChanged.with_message(format!(
                    "preprocessing input changed during execution: {}",
                    input.path
                )),
            );
        }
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
    fastqs: Vec<VerifiedFile>,
    passed_reads: usize,
    metadata_remaining: Option<&mut u64>,
    fence: &Fence<'_>,
) -> Result<PreprocessOutput> {
    let tool_version = fasterp_version();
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

fn build_preprocessed_fastqs(
    read1_kind: ArtifactKind,
    out_read1: &Path,
    out_read2: Option<&Path>,
    witnesses: &[ManifestArtifact],
) -> Result<Vec<VerifiedFile>> {
    std::iter::once((read1_kind, out_read1))
        .chain(out_read2.map(|path| (ArtifactKind::FastqTrimmedR2, path)))
        .map(|(kind, path)| {
            let witness = witnesses
                .iter()
                .find(|witness| Path::new(&witness.path) == path)
                .with_context(|| format!("trimmed FASTQ lacks a digest: {}", path.display()))?;
            Ok(VerifiedFile::from_witness(
                kind,
                path.into(),
                witness,
                "fasterp_inprocess",
            ))
        })
        .collect()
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
            inputs: &[VerifiedFile],
            config: &ProjectConfig,
        ) -> Result<PreprocessOutput> {
            run_preprocessing(
                &self.run,
                inputs,
                &inputs
                    .iter()
                    .map(ManifestArtifact::from)
                    .collect::<Vec<_>>(),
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
        let input = VerifiedFile::from_witness(
            ArtifactKind::FastqSingle,
            source.clone(),
            &ManifestArtifact::snapshot("FASTQ_SINGLE", &source)?,
            "fixture",
        );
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
