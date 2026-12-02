use super::*;
use crate::fingerprint::{InputIdentity, StageRequest};
use crate::jobs::lifecycle::Publication;
use serde_json::{Value, json};

fn request(stage: &str, inputs: &[ManifestArtifact]) -> StageRequest<Value> {
    StageRequest::new(stage, 1, json!({"science":"fixture"}))
        .with_inputs(inputs.iter().map(InputIdentity::from).collect())
}
fn publish(
    db: &Database,
    group: OutputGroup,
    inputs: &[ManifestArtifact],
    value: &str,
) -> Result<GenerationHead> {
    ensure_run(db)?;
    let run = db.get_run_for_ingest("RUN1")?.unwrap();
    let stage = group.as_str();
    let request = request(stage, inputs);
    let (mut lease, mut generation) =
        begin_run_generation(db, group, &[run.state], &request.digest()?)?;
    let paths = generation.paths(&ProjectPaths::new(db.path().parent().unwrap()))?;
    let outputs = if group == OutputGroup::Download {
        vec![
            (
                ArtifactKind::FastqSingle,
                paths.raw_run_dir("RUN1").join("lane.fastq"),
            ),
            (
                ArtifactKind::Manifest,
                paths.manifest_path("download", "RUN1"),
            ),
        ]
    } else if group == OutputGroup::Preprocess {
        let dir = generation.head().preprocess_dir();
        vec![
            (ArtifactKind::FastqTrimmedSingle, dir.join("trimmed.fastq")),
            (ArtifactKind::PreprocessReport, dir.join("fasterp.json")),
        ]
    } else {
        let dir = paths.quant_run_dir("RUN1");
        vec![
            (ArtifactKind::QuantAbundanceH5, dir.join("abundance.h5")),
            (ArtifactKind::Manifest, dir.join("rnaa_quant_manifest.json")),
        ]
    };
    let records = write_outputs(db, Some("RUN1"), value, outputs)?;
    let head = Publication::new(&mut generation, &request, inputs).commit(
        &records,
        &Fence::never(),
        |head| Ok(head.clone()),
        |db, _| db.set_run_state("RUN1", crate::RunState::QuantDone, None),
    )?;
    lease.finish(JobOutcome::Succeeded, None)?;
    Ok(head)
}
fn input(db: &Database, head: &GenerationHead) -> Result<ManifestArtifact> {
    Ok(db
        .generation_output_artifacts(head)?
        .into_iter()
        .find(|file| file.kind == "FASTQ_SINGLE")
        .unwrap())
}

fn count_lease(db: &Database, request: &str) -> Result<JobLease> {
    let run = db.get_run_for_ingest("RUN1")?.unwrap();
    fixture_lease(db, JobStage::Quant, Some("RUN1"), &[run.state], request)
}

fn prune_bound_input(
    db: &Database,
    counts: &GenerationHead,
    input: &ManifestArtifact,
) -> Result<String> {
    let paths = counts.paths(&ProjectPaths::new(db.path().parent().unwrap()))?;
    let manifest =
        file_checksum::<Sha256>(&paths.quant_run_dir("RUN1").join("rnaa_quant_manifest.json"))?;
    db.record_fastq_retention("RUN1", &manifest, input)?;
    fs::remove_file(&input.path)?;
    db.delete_artifact(&input.path)?;
    Ok(manifest)
}

#[cfg(unix)]
#[test]
fn unpublished_cleanup_protects_the_current_target_of_a_binding_path() -> Result<()> {
    let (root, db) = setup()?;
    let original = root.path().join("reads.fastq");
    let rebound = root.path().join("rebound/reads.fastq");
    fs::create_dir(rebound.parent().unwrap())?;
    fs::write(&original, b"reads")?;
    fs::write(&rebound, b"reads")?;
    let counts = publish(
        &db,
        OutputGroup::Quant,
        &[ManifestArtifact::snapshot("FASTQ_SINGLE", &original)?],
        "counts",
    )?;
    let mut lease = count_lease(&db, &counts.request_sha256)?;
    let owned = lease.database();
    let verified = reusable(&owned, &counts)?;
    let binding = ManifestArtifact::snapshot("FASTQ_SINGLE", &rebound)?;
    let verified = owned.bind_generation_reuse(verified, &[binding], &Fence::never())?;
    owned.reattach_generation(verified, &Fence::never(), |_| Ok(()))?;
    lease.finish(JobOutcome::Succeeded, None)?;
    drop(lease);

    let (mut lease, generation, records) = preparing(&db, "reads")?;
    let id = generation.head.generation_id.clone();
    let target = Path::new(&records[0].path);
    drop(generation);
    lease.finish(JobOutcome::Failed, None)?;
    drop(lease);
    fs::remove_file(&rebound)?;
    std::os::unix::fs::symlink(target, &rebound)?;

    let report = db.unpublished_generation_gc(GenerationGcOptions {
        apply: true,
        purge_expired: false,
        trash_days: 7,
    })?;
    assert!(!report.busy && report.errors.is_empty());
    let entry = report
        .entries
        .iter()
        .find(|entry| entry.generation_id == id)
        .unwrap();
    assert_eq!(entry.action, "held_referenced");
    assert!(
        entry
            .reasons
            .contains(&format!("referenced_path:{}", target.display()))
    );
    assert_eq!(fs::read(target)?, b"reads");
    Ok(())
}

#[test]
fn full_requests_publish_atomically_and_policy_lookup_retains_exact_input_identity() -> Result<()> {
    let (_temp, db) = setup()?;
    let raw = publish(&db, OutputGroup::Download, &[], "first")?;
    let source = input(&db, &raw)?;
    let first = publish(
        &db,
        OutputGroup::Quant,
        std::slice::from_ref(&source),
        "counts",
    )?;
    let saved = db.scientific_request(&first.request_sha256)?.unwrap();
    assert_eq!(saved.digest()?, first.request_sha256);
    let mut policy = saved.clone();
    policy.inputs.clear();
    assert_eq!(
        db.generation_policy_candidates(OutputGroup::Quant, "quant", "RUN1", &policy.digest()?)?,
        vec![first.clone()]
    );
    assert!(
        db.generation_policy_candidates(OutputGroup::Download, "quant", "RUN1", &policy.digest()?)?
            .is_empty()
    );
    // A failed publication leaves no request object falsely linked to a result.
    let mut next = request("quant", std::slice::from_ref(&source));
    next.algorithm_version = 2;
    let mut lease = count_lease(&db, &next.digest()?)?;
    let owned = lease.database();
    let mut generation = Generation::begin(&owned, OutputGroup::Quant)?;
    let path = generation.head().payload_path.join("result");
    let records = vec![write_artifact(
        &db,
        ArtifactKind::QuantAbundanceH5,
        &path,
        Some("RUN1"),
        "next",
    )?];
    let digest = next.digest()?;
    let fence = &Fence::never();
    let seal = generation.prepare_request_seal(
        &next,
        std::slice::from_ref(&source),
        &records,
        None,
        false,
        fence,
    )?;
    generation.install_seal(seal, fence)?;
    let failed: Result<()> = generation.commit(&records, |_| bail!("rollback request publication"));
    assert!(failed.is_err());
    assert!(db.scientific_request(&digest)?.is_none());
    assert_selected(&db, OutputGroup::Quant, "RUN1", &first)?;

    let missing = source.at_path(&path.with_extension("missing"));
    assert!(
        generation
            .seal_with_inputs(&[path], &digest, &[missing])
            .is_err()
    );
    generation.commit(&records, |_| Ok(()))?;
    assert_eq!(db.scientific_request(&digest)?.unwrap().digest()?, digest);
    lease.finish(JobOutcome::Succeeded, None)?;
    Ok(())
}

#[test]
fn equivalent_new_paths_bind_and_authorize_pruning_without_editing_original_count_seals()
-> Result<()> {
    let (_temp, db) = setup()?;
    let raw_a = publish(&db, OutputGroup::Download, &[], "reads")?;
    let input_a = input(&db, &raw_a)?;
    let counts = publish(
        &db,
        OutputGroup::Quant,
        std::slice::from_ref(&input_a),
        "counts",
    )?;
    let witness = counts.payload_path.parent().unwrap().join("seal.json");
    let bytes = fs::read(&witness)?;
    let raw_b = publish(&db, OutputGroup::Download, &[], "reads")?;
    let input_b = input(&db, &raw_b)?;
    assert_eq!(InputIdentity::from(&input_a), InputIdentity::from(&input_b));
    let mut lease = count_lease(&db, &counts.request_sha256)?;
    let owned = lease.database();
    let verified = reusable(&owned, &counts)?;
    let verified =
        owned.bind_generation_reuse(verified, std::slice::from_ref(&input_b), &Fence::never())?;
    owned.reattach_generation(verified, &Fence::never(), |db| {
        db.set_run_state("RUN1", crate::RunState::QuantDone, None)
    })?;
    lease.finish(JobOutcome::Succeeded, None)?;
    drop(lease);
    let binding = db
        .generation_input_binding(OutputGroup::Quant, "RUN1")?
        .unwrap();
    assert_eq!(binding.inputs, vec![input_b.clone()]);
    let manifest = prune_bound_input(&db, &counts, &input_b)?;
    assert!(db.verify_generation_head(&raw_b)?);
    db.verify_input_binding(&binding, &Fence::never())?;
    fs::write(&input_b.path, b"other")?;
    let error = db
        .verify_input_binding(&binding, &Fence::never())
        .unwrap_err();
    assert_eq!(
        crate::error::condition(&error),
        Some(crate::error::Condition::InputChanged)
    );
    fs::remove_file(&input_b.path)?;
    assert!(db.verified_retained_inputs("RUN1")?.contains(&input_b));
    let paths = ProjectPaths::new(db.path().parent().unwrap());
    let (selected_paths, selected) = paths.with_count_selection(&db, "RUN1")?;
    let selected = selected.unwrap();
    assert_eq!(selected.head(), &counts);
    assert_eq!(
        selected_paths.quant_run_dir("RUN1"),
        counts.payload_path.join("quant/RUN1/kallistors")
    );
    let (current_binding, retained) = selected.quant_input_evidence(&db)?;
    assert_eq!(current_binding, Some(&binding));
    assert!(
        retained
            .iter()
            .any(|item| item.artifact == input_b && item.generation_sha256 == manifest)
    );
    assert_eq!(fs::read(witness)?, bytes);
    assert!(db.verify_generation_head(&raw_a)?);
    // A pruned FASTQ remains absent from the restored producer's active registry.
    let run = db.get_run_for_ingest("RUN1")?.unwrap();
    let mut download = fixture_lease(
        &db,
        JobStage::Download,
        Some("RUN1"),
        &[run.state],
        &raw_b.request_sha256,
    )?;
    let owned = download.database();
    let verified = reusable(&owned, &raw_b)?;
    assert_eq!(verified.artifact_count(), 1);
    owned.reattach_generation(verified, &Fence::never(), |_| Ok(()))?;
    download.finish(JobOutcome::Succeeded, None)?;
    assert!(
        !db.list_artifacts_for_run(Some("RUN1"))?
            .iter()
            .any(|record| record.path == input_b.path)
    );
    // A selected retirement row is inconsistent. Do not fall back to a
    // same-named external count directory or reopen the retired payload.
    db.write(|conn| {
        conn.execute(
            "INSERT INTO generation_retirements
             (generation_id,project_id,state,inventory_sha256,artifacts_sha256,payload_inventory_json,
              seal_sha256,operation_id,trashed_at_ms,purge_after_ms)
             VALUES (?1,?2,'TRASHED','','','[]','','fixture',0,0)",
            params![counts.generation_id, db.project_id()],
        )?;
        Ok(())
    })?;
    let error = paths
        .with_count_selection(&db, "RUN1")
        .err()
        .context("selected count paths must refuse retired generations")?;
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    assert!(
        db.selected_live_generation(OutputGroup::Quant, "RUN1")?
            .is_none()
    );
    Ok(())
}

fn binding_fixture(db: &Database) -> Result<(JobLease, GenerationHead, ManifestArtifact)> {
    let raw = publish(db, OutputGroup::Download, &[], "reads")?;
    let source = input(db, &raw)?;
    let counts = publish(
        db,
        OutputGroup::Quant,
        std::slice::from_ref(&source),
        "counts",
    )?;
    let lease = count_lease(db, &counts.request_sha256)?;
    Ok((lease, counts, source))
}

#[test]
fn binding_rejects_changed_content_roles_multiplicity_and_unowned_missing_inputs() -> Result<()> {
    let (_temp, db) = setup()?;
    let (mut lease, counts, source) = binding_fixture(&db)?;
    let owned = lease.database();
    let mut role = source.clone();
    role.kind = "FASTQ_R1".into();
    let mut content = source.clone();
    content.checksum = "a".repeat(64);
    for inputs in [
        vec![role],
        vec![content],
        vec![source.clone(), source.clone()],
        vec![],
    ] {
        assert!(
            owned
                .bind_generation_reuse(reusable(&owned, &counts)?, &inputs, &Fence::never())
                .is_err()
        );
    }
    fs::remove_file(&source.path)?;
    assert!(
        owned
            .bind_generation_reuse(reusable(&owned, &counts)?, &[source], &Fence::never())
            .is_err()
    );
    assert!(
        db.generation_input_binding(OutputGroup::Quant, "RUN1")?
            .is_none()
    );
    lease.finish(JobOutcome::Failed, None)?;
    Ok(())
}

#[test]
fn failed_binding_selection_rolls_back_and_corrupt_receipts_are_not_accepted() -> Result<()> {
    let (_temp, db) = setup()?;
    let (mut lease, counts, source) = binding_fixture(&db)?;
    let owned = lease.database();
    let verified = owned.bind_generation_reuse(
        reusable(&owned, &counts)?,
        std::slice::from_ref(&source),
        &Fence::never(),
    )?;
    let failed: Result<()> = owned.reattach_generation(verified, &Fence::never(), |_| {
        bail!("injected binding rollback")
    });
    assert!(failed.is_err());
    assert!(
        db.generation_input_binding(OutputGroup::Quant, "RUN1")?
            .is_none()
    );
    let verified =
        owned.bind_generation_reuse(reusable(&owned, &counts)?, &[source], &Fence::never())?;
    owned.reattach_generation(verified, &Fence::never(), |_| Ok(()))?;
    lease.finish(JobOutcome::Succeeded, None)?;
    let binding = db
        .generation_input_binding(OutputGroup::Quant, "RUN1")?
        .unwrap();
    db.write(|conn| {
        conn.execute(
            "UPDATE generation_binding_heads SET output_group='preprocess'",
            [],
        )?;
        Ok(())
    })?;
    assert!(
        db.generation_input_binding(OutputGroup::Preprocess, "RUN1")
            .is_err()
    );
    db.write(|conn| {
        conn.execute(
            "UPDATE generation_binding_heads SET output_group='quant'",
            [],
        )?;
        conn.execute(
            "UPDATE generation_input_bindings SET binding_json=' ' || binding_json WHERE binding_id=?1",
            [&binding.binding_id],
        )?;
        Ok(())
    })?;
    assert!(
        db.generation_input_binding(OutputGroup::Quant, "RUN1")
            .is_err()
    );
    db.write(|conn| {
        conn.execute(
            "UPDATE generation_input_bindings SET binding_json=substr(binding_json,2),
             binding_sha256=?1 WHERE binding_id=?2",
            params!["0".repeat(64), binding.binding_id],
        )?;
        Ok(())
    })?;
    assert!(
        db.generation_input_binding(OutputGroup::Quant, "RUN1")
            .is_err()
    );
    Ok(())
}

#[test]
fn originals_outside_a_trimmed_only_key_require_the_exact_preprocessing_ancestry() -> Result<()> {
    let (_temp, db) = setup()?;
    let raw_a = publish(&db, OutputGroup::Download, &[], "reads")?;
    let input_a = input(&db, &raw_a)?;
    let preprocessed = publish(&db, OutputGroup::Preprocess, &[input_a], "trimmed reads")?;
    let trimmed = db
        .generation_output_artifacts(&preprocessed)?
        .into_iter()
        .find(|file| file.kind == "FASTQ_TRIMMED_SINGLE")
        .unwrap();
    let counts = publish(
        &db,
        OutputGroup::Quant,
        std::slice::from_ref(&trimmed),
        "trimmed-only fit",
    )?;
    let wrong = publish(&db, OutputGroup::Download, &[], "other reads")?;
    let wrong = input(&db, &wrong)?;
    let equivalent = publish(&db, OutputGroup::Download, &[], "reads")?;
    let equivalent_input = input(&db, &equivalent)?;
    let mut lease = count_lease(&db, &counts.request_sha256)?;
    let owned = lease.database();
    assert!(
        owned
            .bind_generation_reuse(
                reusable(&owned, &counts)?,
                &[wrong, trimmed.clone()],
                &Fence::never()
            )
            .is_err()
    );
    let verified = owned.bind_generation_reuse(
        reusable(&owned, &counts)?,
        &[equivalent_input.clone(), trimmed],
        &Fence::never(),
    )?;
    owned.reattach_generation(verified, &Fence::never(), |db| {
        db.set_run_state("RUN1", crate::RunState::QuantDone, None)
    })?;
    lease.finish(JobOutcome::Succeeded, None)?;
    prune_bound_input(&db, &counts, &equivalent_input)?;
    assert!(db.verify_generation_head(&equivalent)?);
    Ok(())
}
