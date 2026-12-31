//! Native preprocessing execution under an owned generation and resource claims.
use super::*;
use crate::fastq::{
    CheckedFastq, DecodeBudget, FastqInputs, FastqSummary, GrowthRefused, StreamingBounds,
};
use rnaa_storage::resources::{
    ExecutionResources, ReservationSnapshot, ResourceAdmissionError, ResourceReservation,
};
use serde_json::Value;
use std::sync::Mutex;

pub(super) mod disk;
pub(super) mod engine;
mod streaming;

#[derive(serde::Serialize)]
struct Parameters<'a> {
    #[serde(flatten)]
    processing: ProcessingParameters,
    resource_execution: Execution<'a>,
}

#[derive(serde::Serialize)]
struct Execution<'a> {
    options: engine::Settings,
    resource_estimate: &'a resources::Estimate,
    resource_reservation: &'a ReservationSnapshot,
}

/// Execute native preprocessing using the selected inputs and an owned destination.
pub fn run_preprocessing(
    run: &RunRecord,
    witnesses: &[ManifestArtifact],
    generation: &Generation,
    config: &ProjectConfig,
    (admission, resident_bytes): (&ExecutionResources, u64),
    fence: &Fence<'_>,
) -> Result<PreprocessOutput> {
    let out_dir = generation.writable_preprocess_dir(&run.run_accession, fence)?;
    if out_dir.try_exists()? && fs::read_dir(&out_dir)?.next().is_some() {
        bail!("native preprocessing requires a fresh output directory");
    }
    let started_at = now_rfc3339();
    let measurement = rnaa_runtime::metrics::Measurement::start();
    let sources = capture_inputs(run, witnesses, config, admission, resident_bytes, fence)?;
    let report_json = out_dir.join("fasterp.json");
    let (kind, read1, read2) = output_paths(run, &out_dir)?;
    let read2 = read2.as_deref();
    let threads = config
        .quant
        .preprocess_threads
        .min(usize::try_from(admission.limits().cpu_threads).unwrap_or(usize::MAX));
    let settings =
        engine::Settings::new(threads, config.quant.qc_gate.max_duplication_rate.is_some());
    let Processed {
        report,
        observed,
        estimate,
        processing,
    } = streaming::process(
        &sources,
        (&read1, read2),
        settings,
        admission,
        resident_bytes,
        fence,
    )
    .with_context(|| {
        format!(
            "fasterp preprocessing failed for {} (preprocess_max_input_mb={})",
            run.run_accession, config.quant.preprocess_max_input_mb
        )
    })?;
    fence.check_now()?;
    let mut metadata_remaining = estimate.metadata_bytes;
    let (passed_reads, report_witness) = record_report(
        run,
        &report,
        &report_json,
        Some((&read1, read2)),
        &mut metadata_remaining,
        fence,
    )?;
    let fastqs = capture_trimmed_reads(
        generation,
        (kind, &read1),
        read2,
        estimate.read_output_bytes,
        fence,
    )?;
    let output_artifacts = fastqs
        .iter()
        .chain(std::iter::once(&report_witness))
        .map(|witness| witness.with_kind("PREPROCESS_OUTPUT"))
        .collect();
    let mut input_artifacts = sources.into_inputs();
    input_artifacts.sort_by(|a, b| a.path.cmp(&b.path));
    let envelope = StageManifest::completed("preprocess", run.run_accession.clone(), started_at);
    let mut manifest = StageManifest {
        parameters: serde_json::to_value(Parameters {
            processing: scientific_parameters(run),
            resource_execution: Execution {
                options: settings,
                resource_estimate: &estimate,
                resource_reservation: processing.snapshot(),
            },
        })?,
        input_artifacts,
        output_artifacts,
        notes: vec![format!(
            "All lanes validated and consumed; decoded inputs: {}",
            serde_json::to_string(&observed)?
        )],
        ..envelope
    };
    manifest.set_execution_metrics(&measurement)?;
    fence.check_now()?;
    finish_output(
        out_dir,
        manifest,
        report_witness,
        fastqs,
        passed_reads,
        Some(&mut metadata_remaining),
        fence,
    )
}

/// Write the report of fasterp beside the trimmed reads, if there are files and they agree. Returns the
/// number of reads that passed.
pub(super) fn record_report(
    run: &RunRecord,
    report: &Value,
    path: &Path,
    files: Option<(&Path, Option<&Path>)>,
    metadata_remaining: &mut u64,
    fence: &Fence<'_>,
) -> Result<(usize, ManifestArtifact)> {
    note_encoding(run, report);
    let passed_reads = report["passed_reads"]
        .as_u64()
        .and_then(|reads| usize::try_from(reads).ok())
        .context("fasterp did not report its passing reads")?;
    let kind = ArtifactKind::PreprocessReport.as_str();
    let witness = resources::write_metadata(kind, path, report, metadata_remaining, fence)?;
    if let Some((read1, read2)) = files
        && !outputs_ready(read1, read2, path, passed_reads == 0)
    {
        bail!(
            "trimmed reads of {} are missing or inconsistent with passing reads",
            run.run_accession
        );
    }
    Ok((passed_reads, witness))
}

fn note_encoding(run: &RunRecord, report: &Value) {
    if !report["converted_quality_encoding"].is_null() {
        let line = format!(
            "{}: the base qualities have the old Phred+64 encoding; the trimmed reads have today's",
            run.run_accession
        );
        eprintln!("note: {line}");
        tracing::info!("{line}");
    }
}

pub(super) fn capture_trimmed_reads(
    generation: &Generation,
    first: (ArtifactKind, &Path),
    second: Option<&Path>,
    byte_limit: u64,
    fence: &Fence<'_>,
) -> Result<Vec<ManifestArtifact>> {
    // Publication rechecks the source after the decoder authenticates each lane.
    let reads =
        std::iter::once(first).chain(second.map(|path| (ArtifactKind::FastqTrimmedR2, path)));
    generation.protect_payload_files(reads.clone().map(|(_, path)| path), fence)?;
    let mut fastqs = Vec::new();
    let mut output_bytes = 0_u64;
    for (kind, path) in reads {
        let witness = ManifestArtifact::snapshot_checked(kind.as_str(), path, fence)?;
        anyhow::ensure!(
            Path::new(&witness.path) == path,
            "trimmed FASTQ lacks a digest: {}",
            path.display()
        );
        output_bytes = output_bytes
            .checked_add(witness.bytes)
            .context("preprocessing output byte count overflows")?;
        fastqs.push(witness);
    }
    if output_bytes > byte_limit {
        return Err(ResourceAdmissionError::new(anyhow!(
            "compressed preprocessing output exceeds its reserved byte promise"
        ))
        .into());
    }
    Ok(fastqs)
}

fn capture_inputs(
    run: &RunRecord,
    witnesses: &[ManifestArtifact],
    config: &ProjectConfig,
    admission: &ExecutionResources,
    resident_bytes: u64,
    fence: &Fence<'_>,
) -> Result<FastqInputs> {
    let mut limits = crate::fastq::FastqLimits::try_from(&config.quant)?;
    limits.max_decoded_bytes = [
        limits.max_decoded_bytes,
        config.quant.preprocess_max_decoded_bytes()?,
    ]
    .into_iter()
    .flatten()
    .min();
    let paths = witnesses.iter().map(|file| Path::new(&file.path));
    let mut request = crate::fastq::capture_request(paths).map_err(ResourceAdmissionError::new)?;
    request.memory_bytes = request
        .memory_bytes
        .checked_add(resident_bytes)
        .context("preprocessing input capture estimate overflows")?;
    let _capture = admission.reserve("capture", request, fence)?;
    FastqInputs::from_witnesses(run.library_layout, limits, witnesses.to_vec(), fence)
}

struct Processed {
    report: Value,
    observed: FastqSummary,
    estimate: resources::Estimate,
    processing: ResourceReservation,
}

struct StagedReads<'a> {
    _directory: tempfile::TempDir,
    staged: (PathBuf, Option<PathBuf>),
    destinations: (&'a Path, Option<&'a Path>),
    disk: Mutex<disk::Disk>,
    timeout: std::time::Duration,
}

impl<'a> StagedReads<'a> {
    fn new(
        destinations: (&'a Path, Option<&'a Path>),
        guard: ResourceReservation,
        estimate: &resources::Estimate,
        timeout: std::time::Duration,
    ) -> Result<Self> {
        let parent = destinations
            .0
            .parent()
            .context("preprocessing output needs a parent directory")?;
        fs::create_dir_all(parent)?;
        let directory = tempfile::tempdir_in(parent)?;
        let staged_path = |path: &Path| -> Result<PathBuf> {
            Ok(directory
                .path()
                .join(path.file_name().context("missing preprocessing filename")?))
        };
        let staged = (
            staged_path(destinations.0)?,
            destinations.1.map(staged_path).transpose()?,
        );
        Ok(Self {
            _directory: directory,
            staged,
            destinations,
            disk: Mutex::new(disk::Disk::new(guard, estimate.metadata_bytes)),
            timeout,
        })
    }

    fn into_reservation(self) -> ResourceReservation {
        self.disk
            .into_inner()
            .expect("preprocessing disk allowance lock")
            .guard
    }

    fn process(
        &self,
        sources: &FastqInputs,
        bounds: StreamingBounds,
        settings: engine::Settings,
        budget: &DecodeBudget<'_>,
        fence: &Fence<'_>,
    ) -> Result<Option<(Value, FastqSummary)>> {
        let open = |path: &Path| -> Result<disk::Sink<'_>> {
            Ok(disk::Sink {
                file: fs::File::create_new(path)?,
                disk: &self.disk,
                timeout: self.timeout,
                fence,
            })
        };
        let outputs = (
            open(&self.staged.0)?,
            self.staged.1.as_deref().map(open).transpose()?,
        );
        let mut first = CheckedFastq::new(sources, 0, bounds, budget, fence);
        let mut second = sources
            .paired()
            .then(|| CheckedFastq::new(sources, 1, bounds, budget, fence));
        let processed = {
            let _phase = rnaa_runtime::metrics::phase("preprocess.fasterp");
            let engine = disk::write_buffered(outputs, |outputs| {
                engine::run((&mut first, second.as_mut()), outputs, settings)
            });
            // Disk refusal takes precedence over a speculative memory refusal.
            if engine.as_ref().is_err_and(|error| {
                rnaa_storage::error::condition(error)
                    == Some(rnaa_storage::error::Condition::ResourceRefused)
            }) {
                engine.map(|_| None)
            } else {
                first.finish_engine(second, engine)
            }
        };
        let result = sources.recheck_on_failure(processed, fence)?;
        fence.check_now()?;
        if result.is_some() {
            fs::rename(&self.staged.0, self.destinations.0)?;
            if let Some((from, to)) = self.staged.1.as_ref().zip(self.destinations.1) {
                fs::rename(from, to)?;
            }
        }
        Ok(result)
    }
}
