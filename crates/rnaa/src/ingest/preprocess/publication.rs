//! Final input views, source verification and QC publication share one allowance.
use super::*;
use crate::context::StageCtx;
use anyhow::Context;
use rnaa_ingest::payload_publication::{self, Payload};
use rnaa_storage::resources::{ResourceRequest, ResourceReservation};

pub(super) fn publish(
    ctx: StageCtx<'_>,
    mut generation: Generation,
    work: &PreprocessWork<'_>,
    output: PreprocessOutput,
) -> Result<bool> {
    let PreprocessWork {
        command,
        source,
        frozen_inputs: inputs,
        request,
        ..
    } = work;
    let run = &command.run;
    let ProjectCtx { paths, db, config } = ctx.project;
    let (resources, fence) = (ctx.resources, ctx.fence);
    let PreprocessOutput {
        fastqs: mut outputs,
        report,
        manifest,
        tool_version,
        passed_reads,
    } = output;
    let read_count = outputs.len();
    outputs.extend([report, manifest]);
    let fastqs = &outputs[..read_count];
    let documents = (
        run,
        config,
        inputs,
        fastqs,
        &tool_version,
        &outputs,
        request,
    );
    let (control, inspection) =
        reserve_inspection(ctx, source, &documents, command.resident_bytes)?;
    let has_passing_reads = passed_reads > 0;
    let shared_root = if has_passing_reads {
        &config.storage.shared_root
    } else {
        ""
    };
    let publication = payload_publication::prepare(
        db,
        &mut generation,
        paths,
        shared_root,
        Payload {
            outputs: &outputs,
            resources,
            claims: vec![inspection],
            control_bytes: control,
            source_verification_bytes: source.verification_request().memory_bytes,
        },
        fence,
        &|bounded, work| {
            source
                .verify(
                    bounded,
                    run,
                    config,
                    Some(work.clone()),
                    crate::ingest::source::Verification::Binding,
                    fence,
                )
                .map(|_| ())
        },
    )?;
    // Release the generation's work claim before its retained control.
    let mut generation = generation;
    let report = publication
        .records()
        .iter()
        .find(|record| record.kind == ArtifactKind::PreprocessReport)
        .context("preprocessing publication has no report")?;
    let assessment = Assessment::from_registered_report(
        &publication.db,
        config,
        generation.head(),
        report,
        fence,
    )?;
    let stored = generation.stored(&outputs);
    let mut required = required_outputs(publication.records(), has_passing_reads);
    required.retain(|path| stored.iter().any(|file| file.path() == path));
    let mut commit = lifecycle::Publication::new(&mut generation, request, inputs);
    commit.required = Some(&required);
    let eligible = assessment.descriptor.eligible();
    commit.outcome = JobOutcome::from_success(eligible);
    commit.message = assessment.descriptor.reason.as_deref();
    let _source_guard = publication.commit(
        commit,
        fence,
        |_| {
            source.verify(
                &publication.db,
                run,
                config,
                Some(publication.allowance()),
                crate::ingest::source::Verification::Current(InputPolicy::Preprocess),
                fence,
            )
        },
        |db, source_guard| {
            source_guard.verify_catalog(db, run, config, InputPolicy::Preprocess)?;
            complete_preprocess(db, &run.run_accession, &assessment, &tool_version, fastqs)
        },
    )?;
    Ok(eligible)
}

fn reserve_inspection(
    ctx: StageCtx<'_>,
    source: &Source,
    documents: &impl serde::Serialize,
    resident_bytes: u64,
) -> Result<(u64, ResourceReservation)> {
    let source_control = source
        .publication_control_bytes(ctx.fence)?
        .checked_add(128 * 1024)
        .and_then(|bytes| bytes.checked_add(resident_bytes))
        .context("preprocessing publication control overflow")?;
    let control = payload_publication::control_bytes(documents, source_control, ctx.fence)?;
    let memory = (64 * 1024 * 1024_u64)
        .checked_add(control)
        .context("preprocessing final inspection overflow")?;
    // Inspect paths and sizes here. Decode QC after final admission.
    let inspection = ctx.resources.reserve(
        "publication.inspect",
        ResourceRequest::compute(1, memory),
        ctx.fence,
    )?;
    Ok((control, inspection))
}

fn required_outputs(records: &[ArtifactRecord], has_passing_reads: bool) -> Vec<PathBuf> {
    records
        .iter()
        .filter(|r| r.bytes > 0 && (has_passing_reads || !r.kind.is_trimmed_fastq()))
        .map(|r| PathBuf::from(&r.path))
        .collect()
}
