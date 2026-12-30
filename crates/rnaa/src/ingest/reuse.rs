//! Historical ingest selection with current byte identity and owned publication.
use super::source::{Source, ordered};
use crate::quality;
use anyhow::Result;
use rnaa_ingest::quant::{InputPolicy, quant_request, read_quant_result};
use rnaa_storage::{
    ArtifactKind, Database, Fence, ManifestArtifact, ProjectConfig, ProjectPaths, QuantArtifacts,
    ReferenceBundle, RunRecord, RunState, StageManifest,
    error::Condition,
    fingerprint::InputIdentity,
    generations::{
        GenerationHead, GenerationInputBinding, OutputGroup, SelectedGeneration,
        VerifiedGenerationReuse,
    },
    jobs::{JobLease, JobOutcome},
    references::{ReferenceScope, ReferenceSelection},
};
use std::path::Path;

/// Completed counts must describe the selected source/processing values even
/// when every physical input was removed under an older retention receipt.
/// Report integrity remains a separate QC admission decision.
pub(super) fn current_count_sources_match(
    db: &Database,
    config: &ProjectConfig,
    run: &RunRecord,
    inputs: &[ManifestArtifact],
    source: &Source,
) -> Result<bool> {
    let originals = InputIdentity::sorted(inputs.iter().filter(|input| input.is_raw_fastq()));
    let raw = InputIdentity::sorted(source.raw());
    let trimmed = inputs.iter().filter(|input| input.is_trimmed_fastq());
    if !config.quant.preprocess {
        return Ok(originals == raw && trimmed.count() == 0);
    }
    if !originals.is_empty() && originals != raw {
        return Ok(false);
    }
    let Some(selected) = db.selected_generation(OutputGroup::Preprocess, &run.run_accession)?
    else {
        return Ok(true);
    };
    if InputIdentity::sorted(selected.inputs()) != raw {
        return Ok(false);
    }
    let current = selected.output_artifacts(db, &db.job_fence())?;
    Ok(
        InputIdentity::sorted(current.iter().filter(|input| input.is_trimmed_fastq()))
            == InputIdentity::sorted(trimmed),
    )
}

/// Rebind a matching preprocessing result to identical newer original reads.
/// A worker with an owned preprocessing attempt supplies its source observation.
pub(super) fn preprocessing(
    db: &Database,
    config: &ProjectConfig,
    run: &RunRecord,
    owned_source: Option<&Source>,
    fence: &Fence<'_>,
) -> Result<bool> {
    if !config.quant.preprocess
        || !db.has_generation_history(OutputGroup::Preprocess, "preprocess", &run.run_accession)?
    {
        return Ok(false);
    }
    let captured = if owned_source.is_none() {
        Source::capture(db, run, config, None)?
    } else {
        None
    };
    let Some(source) = owned_source.or(captured.as_ref()) else {
        return Ok(false);
    };
    if ordered(
        db.generation_inputs(OutputGroup::Preprocess, &run.run_accession)?
            .unwrap_or_default(),
    ) == source.raw()
        && quality::allowed(db, config, &run.run_accession)?
    {
        return Ok(false);
    }
    let request = rnaa_ingest::preprocess::request_from_inputs(run, source.raw(), config);
    let digest = request.digest()?;
    for head in db.generation_candidates(
        OutputGroup::Preprocess,
        "preprocess",
        &run.run_accession,
        &[&digest],
    )? {
        // An execution worker needs actual trimmed reads for a new count fit.
        // Evidence-only selection is useful before historical count lookup, but
        // cannot replace reconstruction when the requested count result is absent.
        let Some((verified, ())) =
            db.prepare_matching_reuse(&head, fence, owned_source.is_none(), |_, _| Ok(Some(())))?
        else {
            continue;
        };
        let report_path = head.preprocess_dir().join("fasterp.json");
        let Some(report) = verified.artifacts().iter().find(|record| {
            record.kind == ArtifactKind::PreprocessReport && Path::new(&record.path) == report_path
        }) else {
            continue;
        };
        let assessment = rnaa_storage::eligibility::Assessment::from_registered_report(
            db, config, &head, report, fence,
        )?;
        if !assessment.descriptor.eligible() {
            continue;
        }
        let lease = if owned_source.is_some() {
            None
        } else {
            let Some(lease) = JobLease::try_acquire(
                db,
                rnaa_storage::jobs::JobStage::Preprocess,
                Some(&run.run_accession),
                &[run.state],
            )?
            else {
                return Ok(false);
            };
            Some(lease)
        };
        let owned = lease
            .as_ref()
            .map(JobLease::database)
            .unwrap_or_else(|| db.clone());
        let result = (|| {
            owned.set_job_request(&digest)?;
            let verified = owned.bind_generation_reuse(verified, source.raw(), fence)?;
            let source_guard =
                source.verify_current(&owned, run, config, InputPolicy::Preprocess, fence)?;
            owned.reattach_generation(verified, fence, |db| {
                source_guard.verify_catalog(db, run, config, InputPolicy::Preprocess)?;
                db.record_eligibility(&run.run_accession, &assessment)?;
                db.set_run_state(&run.run_accession, RunState::PreprocessDone, None)
            })
        })();
        match lease {
            Some(mut lease) => lease.finish_result(result, |_| JobOutcome::Succeeded),
            None => result,
        }?;
        return Ok(true);
    }
    Ok(false)
}

pub(super) struct CountCandidate<'a> {
    verified: VerifiedGenerationReuse,
    reference: &'a ReferenceSelection,
    source: Source,
    inputs: Vec<ManifestArtifact>,
    preprocessing: Option<(GenerationHead, Option<GenerationInputBinding>)>,
    eligibility: Option<String>,
}

pub(super) fn verified_preprocessing(
    db: &Database,
    run: &RunRecord,
    selection: &SelectedGeneration,
    allow_bypass: bool,
    fence: &Fence<'_>,
) -> Result<Option<Vec<ManifestArtifact>>> {
    selection
        .with_verified_payload(db, fence, |checks| {
            let mut outputs = selection.output_artifacts(db, checks)?;
            let path = selection
                .head()
                .preprocess_dir()
                .join("rnaa_preprocess_manifest.json");
            let Some(witness) = outputs.iter().find(|file| {
                file.kind == ArtifactKind::Manifest.as_str() && Path::new(&file.path) == path
            }) else {
                return Ok(None);
            };
            let Some(manifest) = witness.read_json_checked::<StageManifest>(checks)? else {
                return Ok(None);
            };
            let bypass = allow_bypass && rnaa_ingest::preprocess::recorded_bypass(&manifest);
            if !bypass && !rnaa_ingest::preprocess::processing_identity_matches(run, &manifest) {
                return Ok(None);
            }
            outputs.retain(ManifestArtifact::is_trimmed_fastq);
            Ok((bypass || !outputs.is_empty()).then_some(outputs))
        })
        .map(Option::flatten)
}

pub(super) fn count_candidate<'a>(
    db: &Database,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    reference: &'a ReferenceSelection,
    run: &RunRecord,
    fence: &Fence<'_>,
) -> Result<Option<CountCandidate<'a>>> {
    if !db.has_generation_history(OutputGroup::Quant, "quant", &run.run_accession)?
        || !quality::allowed(db, config, &run.run_accession)?
    {
        return Ok(None);
    }
    let Some(source) = Source::capture(db, run, config, None)? else {
        return Ok(None);
    };
    let preprocessing = db.selected_generation(OutputGroup::Preprocess, &run.run_accession)?;
    let mut inputs = source.raw().to_vec();
    if config.quant.preprocess {
        let Some(selected) = &preprocessing else {
            return Ok(None);
        };
        let Some(outputs) =
            verified_preprocessing(db, run, selected, !config.quant.preprocess_strict, fence)?
        else {
            return Ok(None);
        };
        if InputIdentity::sorted(selected.inputs()) != InputIdentity::sorted(source.raw()) {
            return Ok(None);
        }
        inputs.extend(outputs);
    }
    let preprocessing = preprocessing.map(SelectedGeneration::into_head_and_binding);
    let digests = reference.into();
    let full = quant_request(run, digests, config, &inputs).digest()?;
    let mut requests = vec![full.as_str()];
    // Quantification after pruning may have consumed only retained trimmed reads.
    let retained = &inputs[source.raw().len()..];
    let retained_digest;
    if !retained.is_empty() && !source.raw().is_empty() {
        retained_digest = quant_request(run, digests, config, retained).digest()?;
        requests.push(&retained_digest);
    }
    for head in
        db.generation_candidates(OutputGroup::Quant, "quant", &run.run_accession, &requests)?
    {
        let Some(verified) = db.prepare_generation_reuse(&head, fence)? else {
            continue;
        };
        // History lookup already matched the request digest. The manifest must
        // prove that request and describe the verified files in the same seal.
        let result = read_quant_result(
            &QuantArtifacts::for_run(&head.paths(paths)?, &head.subject),
            &head.request_sha256,
            |path| verified.file_witness(path),
            fence,
        )?;
        if result.is_none_or(|result| result.is_too_old(config)) {
            continue;
        }
        return Ok(Some(CountCandidate {
            verified,
            reference,
            source,
            inputs,
            preprocessing,
            eligibility: db
                .eligibility(&run.run_accession)?
                .map(|value| value.fingerprint),
        }));
    }
    Ok(None)
}

pub(super) fn select_counts(
    db: &Database,
    config: &ProjectConfig,
    run: &RunRecord,
    candidate: CountCandidate<'_>,
    fence: &Fence<'_>,
) -> Result<()> {
    let guard = candidate.reference;
    db.set_job_request(&candidate.verified.head().request_sha256)?;
    let verified = db.bind_generation_reuse(candidate.verified, &candidate.inputs, fence)?;
    let source_guard =
        candidate
            .source
            .verify_current(db, run, config, InputPolicy::Quantify, fence)?;
    guard.verify_current(db, config, ReferenceScope::Index, fence)?;
    if let Some((head, _)) = &candidate.preprocessing
        && config.quant.preprocess
        && !db.verify_generation_head_checked(head, fence)?
    {
        return Err(
            Condition::InputChanged.with_message("preprocessing changed before count reuse")
        );
    }
    db.reattach_generation(verified, fence, |db| {
        source_guard.verify_catalog(db, run, config, InputPolicy::Quantify)?;
        guard.verify_catalog(db, config, ReferenceScope::Index)?;
        if db
            .selected_generation(OutputGroup::Preprocess, &run.run_accession)?
            .map(SelectedGeneration::into_head_and_binding)
            != candidate.preprocessing
            || db
                .eligibility(&run.run_accession)?
                .map(|value| value.fingerprint)
                != candidate.eligibility
        {
            return Err(Condition::InputChanged.with_message("preprocessing or QC admission changed before count reuse"));
        }
        db.set_run_state(&run.run_accession, RunState::QuantDone, None)?;
        db.invalidate_analysis(rnaa_storage::AnalysisInvalidation::All, "selected count request changed")?;
        db.append_event(
            "quant",
            Some(&run.run_accession),
            "quantification reused from verified history",
            serde_json::json!({"input_witnesses":candidate.inputs,"source_observations":candidate.source.raw()}),
        )
    })
}

pub(super) fn counts(
    db: &Database,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    reference: &ReferenceBundle,
    run: &RunRecord,
    observe: &mut impl FnMut(rnaa_storage::jobs::JobAttempt),
) -> Result<bool> {
    let reference = db.pin_reference(reference, config, ReferenceScope::Index)?;
    let Some(candidate) = count_candidate(db, paths, config, &reference, run, &Fence::never())?
    else {
        return Ok(false);
    };
    let Some(Some(mut lease)) = super::idle::retry_observing(
        db,
        config,
        Some(&run.run_accession),
        || {
            // A different durable outcome needs the caller's fresh protected plan,
            // not a wait for an obsolete allowed-state predicate to become true.
            if db.run_state(&run.run_accession)? != Some(run.state) {
                return Ok(Some(None));
            }
            Ok(JobLease::try_acquire(
                db,
                rnaa_storage::jobs::JobStage::Quant,
                Some(&run.run_accession),
                &[run.state],
            )?
            .map(Some))
        },
        observe,
    )?
    else {
        return Ok(false);
    };
    let result = select_counts(&lease.database(), config, run, candidate, &Fence::never());
    lease.finish_result(result, |_| JobOutcome::Succeeded)?;
    Ok(true)
}
