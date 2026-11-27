//! Current and historical reference validation/selection share one bundle contract.
use super::*;
use rnaa_storage::{generations::GenerationHead, references::ReferencePolicy};
use std::path::Path;

pub(super) fn current_reference(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    preparation: &Preparation<'_>,
    current: &ReferenceSelection,
    fence: &Fence<'_>,
) -> Result<Option<ReferenceBundle>> {
    if current.reference_id != preparation.spec.reference_id
        || current.policy != ReferencePolicy::from_config(config)
    {
        return Ok(None);
    }
    let head = &current.generation;
    let Some(outputs) = db.verified_generation_outputs(head, fence)? else {
        return Ok(None);
    };
    let Some((bundle, selection)) =
        validate_bundle(paths, config, preparation.spec, head, &outputs, fence)?
    else {
        return Ok(None);
    };
    if selection != *current {
        return Ok(None);
    }
    preparation.observation.verify_current(db, fence)?;
    fence.check_now()?;
    db.select_reference(&selection, preparation.expected)?;
    Ok(Some(bundle))
}

fn validate_bundle(
    paths: &ProjectPaths,
    config: &ProjectConfig,
    spec: &ReferenceSpec,
    head: &GenerationHead,
    outputs: &[ManifestArtifact],
    fence: &Fence<'_>,
) -> Result<Option<(ReferenceBundle, ReferenceSelection)>> {
    let result = bundle(&head.paths(paths)?, spec);
    let Ok(selection) = ReferenceSelection::from_outputs(&result, head.clone(), config, outputs)
    else {
        return Ok(None);
    };
    let inputs = [selection.cdna.clone(), selection.gtf.clone()];
    if [&spec.transcript_source, &spec.gtf_source]
        .iter()
        .zip(&inputs)
        .any(|(source, input)| {
            source
                .sha256
                .as_ref()
                .is_some_and(|expected| *expected != input.checksum)
        })
    {
        return Ok(None);
    }
    let Some(witness) = outputs.iter().find(|file| {
        file.kind == ArtifactKind::Manifest.as_str()
            && Path::new(&file.path) == result.manifest_path
    }) else {
        return Ok(None);
    };
    let Some(manifest) = witness.read_json_checked::<StageManifest>(fence)? else {
        return Ok(None);
    };
    let request = reference_request(spec, config, &inputs);
    let digest = request.digest()?;
    let expected = selection.payloads();
    if head.request_sha256 != digest
        || manifest.stage != "refs"
        || manifest.id != spec.reference_id
        || manifest.schema_version != 1
        || !manifest.records_request(&request, &digest)?
        || manifest.input_artifacts != inputs
        || manifest.output_artifacts.len() != expected.len()
        || expected
            .iter()
            .any(|file| !manifest.output_artifacts.contains(file))
    {
        return Ok(None);
    }
    source::verify_originals_checked(spec, fence)?;
    Ok(Some((result, selection)))
}

pub(super) fn reuse_reference(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    preparation: &Preparation<'_>,
    fence: &Fence<'_>,
    parent_fence: &Fence<'_>,
) -> Result<Option<ReferenceBundle>> {
    let spec = preparation.spec;
    let expected = preparation.expected;
    let policy = reference_request(spec, config, &[]).digest()?;
    for head in
        db.generation_policy_candidates(OutputGroup::Refs, "refs", &spec.reference_id, &policy)?
    {
        fence.poll()?;
        let Some(verified) = db.prepare_generation_reuse(&head, fence)? else {
            continue;
        };
        let outputs = verified
            .artifacts()
            .iter()
            .map(ManifestArtifact::from)
            .collect::<Vec<_>>();
        let Some((result, selection)) =
            validate_bundle(paths, config, spec, &head, &outputs, fence)?
        else {
            continue;
        };
        preparation.observation.verify_current(db, fence)?;
        db.set_job_request(&head.request_sha256)?;
        db.reattach_generation(verified,fence,|db| {
            preparation.observation.verify_catalog(db)?;
            parent_fence.check_now()?;
            db.select_reference(&selection,expected)?;
            db.append_event("refs",None,"reference bundle selected from verified history",json!({"reference_id":result.id,"generation_id":head.generation_id,"request_sha256":head.request_sha256,
                "source_observations":{"transcriptome":spec.transcript_source,"annotations":spec.gtf_source}}))
        })?;
        return Ok(Some(result));
    }
    Ok(None)
}
