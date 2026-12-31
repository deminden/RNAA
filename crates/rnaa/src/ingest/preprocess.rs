//! Preprocessing execution and atomic publication of QC evidence.
mod publication;
use crate::context::ProjectCtx;
use crate::ingest::inputs::load_raw_fastq_artifacts;
use crate::ingest::source::Source;
use anyhow::Result;
use rnaa_ingest::preprocess::{
    Handoff, PreprocessOutput, PreprocessRequest, request_from_inputs, run_preprocessing,
};
use rnaa_ingest::quant::{InputPolicy, QuantIndexGroup};
use rnaa_storage::config::ProjectConfig;
use rnaa_storage::eligibility::Assessment;
use rnaa_storage::error::Condition;
use rnaa_storage::generations::{Generation, OutputGroup};
use rnaa_storage::jobs::{
    JobLease, JobOutcome, JobStage,
    lifecycle::{self, OwnedStage, Stage, Step},
};
use rnaa_storage::model::{ArtifactKind, ArtifactRecord, RunRecord};
use rnaa_storage::paths::ProjectPaths;
use rnaa_storage::resources::ExecutionResources;
use rnaa_storage::state::RunState;
use rnaa_storage::{Database, ManifestArtifact};
use serde_json::json;
use std::path::PathBuf;
use std::sync::{Arc, OnceLock};

pub(crate) fn process_preprocess_run(
    mut lease: JobLease,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    run: RunRecord,
    resident_bytes: u64,
    index: Arc<OnceLock<QuantIndexGroup>>,
) -> Result<bool> {
    let accession = run.run_accession.clone();
    let result = lifecycle::run_leased(
        paths,
        &lease,
        PreprocessCommand {
            config,
            run,
            resident_bytes,
            index,
        },
    );
    if !matches!(result, Ok(true)) {
        // Failed or rejected reads are not counted.
        rnaa_ingest::quant::direct::forget(&paths.root, &accession);
    }
    lease.finish_result(result, |success| JobOutcome::from_success(*success))
}

struct PreprocessCommand<'a> {
    config: &'a ProjectConfig,
    run: RunRecord,
    resident_bytes: u64,
    index: Arc<OnceLock<QuantIndexGroup>>,
}

impl PreprocessCommand<'_> {
    fn open_resources(&self, ctx: ProjectCtx<'_>, attempt: &str) -> Result<ExecutionResources> {
        let index = Arc::downgrade(&self.index);
        Ok(ctx
            .open_resources("preprocess", attempt, Some(&self.run.run_accession))?
            .with_memory_pressure(move || {
                match index.upgrade().as_deref().and_then(OnceLock::get) {
                    Some(group) => group.release_idle(),
                    None => Ok(false),
                }
            }))
    }
}
struct PreprocessWork<'a> {
    command: PreprocessCommand<'a>,
    request: PreprocessRequest<'a>,
    frozen_inputs: Vec<rnaa_storage::ManifestArtifact>,
    source: Source,
    /// Reads that were trimmed while their archive was decoded.
    handoff: Option<Handoff>,
}

struct ComputedPreprocess {
    generation: Generation,
    output: PreprocessOutput,
}

impl<'a> Stage for PreprocessCommand<'a> {
    type Ready = PreprocessWork<'a>;
    type Computed = ComputedPreprocess;
    type Output = bool;

    fn prepare(self, owned: &OwnedStage<'_>) -> Result<Step<Self::Ready, bool>> {
        let OwnedStage {
            db, paths, fence, ..
        } = *owned;
        let config = self.config;
        let run = &self.run;
        let raw_fastqs = load_raw_fastq_artifacts(db, &run.run_accession)?;
        let mut source = Source::capture(db, run, config, Some(&raw_fastqs))?;
        if let Some(source) = &source
            && super::reuse::preprocessing(db, config, run, Some(source), fence)?
        {
            return Ok(Step::Complete(true));
        }
        if raw_fastqs.is_empty()
            && let Some(source) = source.take_if(|source| source.streamed())
        {
            let Some(handoff) = source.handoff(paths, config)? else {
                return fail_preprocess(
                    db,
                    &run.run_accession,
                    Condition::InputChanged.with_message(
                        "the reads trimmed during extraction are gone; run `rnaa quant` again to decode the archive",
                    ),
                )
                .map(Step::Complete);
            };
            let frozen_inputs = source.raw().to_vec();
            let request = request_from_inputs(run, &frozen_inputs, config);
            db.set_job_request(&request.digest()?)?;
            return Ok(Step::Ready(PreprocessWork {
                command: self,
                request,
                frozen_inputs,
                source,
                handoff: Some(handoff),
            }));
        }
        if raw_fastqs.is_empty() {
            return fail_preprocess(
                db,
                &run.run_accession,
                Condition::InvalidInput
                    .with_message("no raw FASTQ artifacts available for preprocessing"),
            )
            .map(Step::Complete);
        }
        let Some(source) = source else {
            if let Some(problem) = crate::ingest::source::local_problem(run, &raw_fastqs, fence) {
                let error = Condition::InvalidInput.with_message(problem);
                return fail_preprocess(db, &run.run_accession, error).map(Step::Complete);
            }
            return fail_preprocess(
                db,
                &run.run_accession,
                Condition::InputChanged
                    .with_message("preprocessing source is unavailable or unverified"),
            )
            .map(Step::Complete);
        };
        if source.raw().len() != raw_fastqs.len() {
            return Err(Condition::InputChanged
                .with_message("preprocessing requires the complete current original FASTQ group"));
        }
        let frozen_inputs = source.registered_witnesses(&raw_fastqs, fence)?;
        let request = request_from_inputs(run, &frozen_inputs, config);
        db.set_job_request(&request.digest()?)?;
        Ok(Step::Ready(PreprocessWork {
            command: self,
            request,
            frozen_inputs,
            source,
            handoff: None,
        }))
    }

    fn execute(
        owned: &OwnedStage<'_>,
        ready: &mut Self::Ready,
    ) -> Result<Step<Self::Computed, bool>> {
        let OwnedStage {
            db,
            paths,
            attempt,
            fence,
        } = *owned;
        let PreprocessWork {
            command,
            request,
            frozen_inputs,
            handoff,
            ..
        } = ready;
        let config = command.config;
        let run = &command.run;
        InputPolicy::Preprocess.verify_current(db, run, config, fence)?;
        db.append_event("preprocess", Some(&run.run_accession), "preprocessing started",
            json!({"strict":config.quant.preprocess_strict, "max_input_mb":config.quant.preprocess_max_input_mb,
                "threads":config.quant.preprocess_threads}))?;
        let mut generation = Generation::begin(db, OutputGroup::Preprocess)?;
        let result = (|| {
            if let Some(handoff) = &handoff {
                return handoff.adopt(run, &mut generation, request, frozen_inputs, fence);
            }
            let admission = command.open_resources(ProjectCtx::new(paths, db, config), attempt)?;
            run_preprocessing(
                run,
                frozen_inputs,
                &generation,
                config,
                (&admission, command.resident_bytes),
                fence,
            )
        })();
        let result = match result {
            Err(error)
                if !config.quant.preprocess_strict
                    && handoff.is_none()
                    && error
                        .downcast_ref::<rnaa_storage::resources::ResourceAdmissionError>()
                        .is_none() =>
            {
                fence.check_now()?;
                rnaa_ingest::preprocess::bypass(
                    run,
                    &generation,
                    config,
                    frozen_inputs,
                    &format!("{error:#}"),
                    fence,
                )
            }
            other => other,
        };
        let output = match result {
            Ok(output) => output,
            Err(error) => {
                drop(generation);
                return fail_preprocess(db, &run.run_accession, error).map(Step::Complete);
            }
        };
        Ok(Step::Ready(ComputedPreprocess { generation, output }))
    }

    fn publish(
        owned: &OwnedStage<'_>,
        mut ready: Self::Ready,
        computed: Self::Computed,
    ) -> Result<bool> {
        let ComputedPreprocess { generation, output } = computed;
        let ctx = ProjectCtx::new(owned.paths, owned.db, ready.command.config);
        let resources = ready
            .command
            .open_resources(ctx, &generation.head().attempt_id)?;
        let handoff = ready.handoff.take();
        let eligible = publication::publish(
            ctx.with_execution(&resources, owned.fence),
            generation,
            &ready,
            output,
        )?;
        if let Some(handoff) = handoff
            && let Err(error) = handoff.discard()
        {
            tracing::warn!(%error, "an empty directory of trimmed reads is left");
        }
        Ok(eligible)
    }
}

fn fail_preprocess(db: &Database, run: &str, error: anyhow::Error) -> Result<bool> {
    lifecycle::fail_run(db, run, JobStage::Preprocess, &error)?;
    Ok(false)
}

fn complete_preprocess(
    db: &Database,
    run: &str,
    assessment: &Assessment,
    tool_version: &str,
    fastqs: &[ManifestArtifact],
) -> Result<()> {
    let qc = assessment.qc.as_ref().expect("QC report was parsed");
    db.record_eligibility(run, assessment)?;
    db.set_run_state(run, RunState::PreprocessDone, None)?;
    let message = if qc.mode == "bypass" && qc.gate_passed {
        "preprocessing bypassed; using raw FASTQ"
    } else if qc.gate_passed {
        "preprocessing completed"
    } else {
        "preprocessing rejected by QC gate"
    };
    db.append_event("preprocess", Some(run), message, json!({
        "tool":"fasterp", "version":tool_version,
        "passed_reads":qc.passed_reads, "failed_reads":qc.failed_reads, "report_json":qc.report_path,
        "qc_gate_passed":qc.gate_passed, "qc_gate_reason":qc.gate_reason,
        "outputs":fastqs.iter().map(|file| file.path.as_str()).collect::<Vec<_>>()
    }))
}
