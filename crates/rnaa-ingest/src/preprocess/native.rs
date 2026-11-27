//! Native preprocessing execution under an owned generation and resource claims.
use super::*;
use crate::fastq::{
    CheckedFastq, DecodeBudget, FastqInputs, FastqSummary, GrowthRefused, StreamingBounds,
};
use rnaa_storage::resources::{
    ExecutionResources, ReservationSnapshot, ResourceAdmissionError, ResourceReservation,
};
use serde_json::{Map, Value};

mod disk;
mod streaming;

#[derive(serde::Serialize)]
struct Parameters<'a> {
    #[serde(flatten)]
    processing: ProcessingParameters,
    resource_execution: Execution<'a>,
}

#[derive(serde::Serialize)]
struct Execution<'a> {
    #[serde(flatten)]
    engine: Value,
    resource_estimate: &'a resources::Estimate,
    resource_reservation: &'a ReservationSnapshot,
}

/// Execute native preprocessing using the selected inputs and an owned destination.
pub fn run_preprocessing(
    run: &RunRecord,
    fastqs: &[VerifiedFile],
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
    let sources = capture_inputs(
        run,
        fastqs,
        witnesses,
        config,
        admission,
        resident_bytes,
        fence,
    )?;
    let report_json = out_dir.join("fasterp.json");
    let (kind, read1, read2) = output_paths(run, &out_dir)?;
    let read2 = read2.as_deref();
    let Processed {
        result,
        observed,
        estimate,
        processing,
    } = process_admitted(
        &sources,
        (&read1, read2),
        config,
        admission,
        resident_bytes,
        fence,
    )
    .with_context(|| {
        format!(
            "fasterp native preprocessing failed for {} (preprocess_max_input_mb={})",
            run.run_accession, config.quant.preprocess_max_input_mb
        )
    })?;
    fence.check_now()?;
    let mut report: Map<String, Value> = serde_json::from_str(&result.json_report)?;
    let engine = report
        .remove("execution")
        .context("fasterp did not report execution metadata")?;
    let mut metadata_remaining = estimate.metadata_bytes;
    let report_witness = resources::write_metadata(
        ArtifactKind::PreprocessReport.as_str(),
        &report_json,
        &report,
        &mut metadata_remaining,
        fence,
    )?;
    if !outputs_ready(&read1, read2, &report_json, result.passed_reads == 0) {
        bail!(
            "fasterp outputs missing or inconsistent with passing reads for {}",
            run.run_accession
        );
    }
    // Publication rechecks the source after the decoder authenticates each lane.
    let reads = std::iter::once(read1.as_path()).chain(read2);
    generation.protect_payload_files(reads.clone(), fence)?;
    let mut output_artifacts = reads
        .map(|path| ManifestArtifact::snapshot_checked("PREPROCESS_OUTPUT", path, fence))
        .collect::<Result<Vec<_>>>()?;
    output_artifacts.push(report_witness.with_kind("PREPROCESS_OUTPUT"));
    let fastqs = build_preprocessed_fastqs(kind, &read1, read2, &output_artifacts)?;
    let output_bytes = fastqs.iter().try_fold(0_u64, |total, file| {
        total
            .checked_add(file.bytes)
            .context("preprocessing output byte count overflows")
    })?;
    if output_bytes > estimate.read_output_bytes {
        return Err(ResourceAdmissionError::new(anyhow!(
            "compressed preprocessing output exceeds its reserved byte promise"
        ))
        .into());
    }
    let mut input_artifacts = sources.inputs().to_vec();
    input_artifacts.sort_by(|a, b| a.path.cmp(&b.path));
    let envelope = StageManifest::completed("preprocess", run.run_accession.clone(), started_at);
    let mut manifest = StageManifest {
        parameters: serde_json::to_value(Parameters {
            processing: scientific_parameters(run),
            resource_execution: Execution {
                engine,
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
        result.passed_reads,
        Some(&mut metadata_remaining),
        fence,
    )
}

fn capture_inputs(
    run: &RunRecord,
    fastqs: &[VerifiedFile],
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
    let mut request = crate::fastq::capture_request(fastqs).map_err(ResourceAdmissionError::new)?;
    request.memory_bytes = request
        .memory_bytes
        .checked_add(resident_bytes)
        .context("preprocessing input capture estimate overflows")?;
    let _capture = admission.reserve("capture", request, fence)?;
    FastqInputs::from_witnesses(run.library_layout, fastqs, limits, witnesses, fence)
}

struct Processed {
    result: fasterp::NativeProcessResult,
    observed: FastqSummary,
    estimate: resources::Estimate,
    processing: ResourceReservation,
}

fn process_admitted(
    sources: &FastqInputs,
    outputs: (&Path, Option<&Path>),
    config: &ProjectConfig,
    admission: &ExecutionResources,
    resident_bytes: u64,
    fence: &Fence<'_>,
) -> Result<Processed> {
    let threads = config
        .quant
        .preprocess_threads
        .min(usize::try_from(admission.limits().cpu_threads).unwrap_or(usize::MAX));
    streaming::process(
        sources,
        outputs,
        NativeProcessOptions::for_threads(threads),
        admission,
        resident_bytes,
        fence,
    )
}

struct StagedReads<'a> {
    _directory: tempfile::TempDir,
    staged: (PathBuf, Option<PathBuf>),
    destinations: (&'a Path, Option<&'a Path>),
    disk: std::sync::Arc<std::sync::Mutex<disk::Disk>>,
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
            disk: disk::Disk::new(guard, estimate.metadata_bytes),
            timeout,
        })
    }

    fn into_reservation(self) -> Result<ResourceReservation> {
        Ok(std::sync::Arc::into_inner(self.disk)
            .context("preprocessing output still holds its disk allowance")?
            .into_inner()
            .expect("preprocessing disk allowance lock")
            .guard)
    }

    fn process(
        &self,
        sources: &FastqInputs,
        bounds: StreamingBounds,
        options: NativeProcessOptions,
        budget: &DecodeBudget<'_>,
        window: &std::sync::Arc<NativeBatchWindow>,
        fence: &Fence<'_>,
    ) -> Result<Option<(fasterp::NativeProcessResult, FastqSummary)>> {
        let open = |path: &Path| -> Result<disk::Sink<'_>> {
            Ok(disk::Sink {
                file: fs::File::create_new(path)?,
                disk: self.disk.clone(),
                timeout: self.timeout,
                fence,
            })
        };
        let outputs = (
            open(&self.staged.0)?,
            self.staged.1.as_deref().map(open).transpose()?,
        );
        let processed = process_native(sources, bounds, outputs, options, budget, window, fence);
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

fn process_native(
    sources: &FastqInputs,
    bounds: StreamingBounds,
    outputs: (disk::Sink<'_>, Option<disk::Sink<'_>>),
    native_options: NativeProcessOptions,
    budget: &DecodeBudget<'_>,
    window: &std::sync::Arc<NativeBatchWindow>,
    fence: &Fence<'_>,
) -> Result<Option<(fasterp::NativeProcessResult, FastqSummary)>> {
    let mut first = CheckedFastq::new(sources, 0, bounds, budget, fence);
    let mut second = sources
        .paired()
        .then(|| CheckedFastq::new(sources, 1, bounds, budget, fence));
    let _phase = rnaa_runtime::metrics::phase("preprocess.fasterp");
    let mate = second
        .as_mut()
        .map(|mate| mate as &mut (dyn BufRead + Send));
    let processed = fasterp::process_readers_to_gzip_with_window(
        (&mut first, mate),
        outputs,
        native_options,
        window,
    );
    // Disk refusal takes precedence over a speculative memory refusal.
    if let Err(error) = &processed
        && rnaa_storage::error::condition(error)
            == Some(rnaa_storage::error::Condition::ResourceRefused)
    {
        return processed.map(|_| None);
    }
    first.finish_engine(second, processed)
}
