use super::*;
use crate::error::{Condition, condition};
use crate::test_support::project_stage;

fn publish(db: &Database, value: &str) -> Result<GenerationHead> {
    publish_de_fixture(db, value, &[], |_| Ok(()))
}

fn bind_deseq2(db: &Database, head: &GenerationHead) -> Result<(JobLease, Database)> {
    let lease = fixture_lease(db, JobStage::Deseq2, None, &[], &head.request_sha256)?;
    let owned = lease.database();
    Ok((lease, owned))
}

#[test]
fn caller_cancellation_during_reverification_preserves_current_generation() -> Result<()> {
    use std::sync::atomic::{AtomicUsize, Ordering};

    let (_root, db) = setup()?;
    let historical = publish(&db, &"x".repeat(2 * 1024 * 1024))?;
    let current = publish(&db, "current")?;
    let fence = &Fence::never();
    assert!(db.verify_generation_head_checked(&historical, fence)?);
    assert!(!db.verify_selected_generation_head(&historical, fence)?);
    assert!(db.verify_selected_generation_head(&current, fence)?);
    let current_registry = db.list_artifacts()?;
    let (mut lease, owned) = bind_deseq2(&db, &historical)?;
    let proof = reusable(&owned, &historical)?;
    let probes = AtomicUsize::new(0);
    let probe = || {
        if probes.fetch_add(1, Ordering::Relaxed) >= 7 {
            return Err(Condition::Cancelled.into());
        }
        Ok(())
    };
    let error = owned
        .reattach_generation::<()>(proof, &Fence::unthrottled(&probe), |_| {
            panic!("cancelled historical selection reached the transaction")
        })
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    assert_selected(&db, OutputGroup::De, db.project_id(), &current)?;
    assert_eq!(db.list_artifacts()?, current_registry);

    let proof = reusable(&owned, &historical)?;
    owned.reattach_generation(proof, &Fence::never(), |_| Ok(()))?;
    assert_selected(&db, OutputGroup::De, db.project_id(), &historical)?;
    lease.finish(JobOutcome::Succeeded, None)?;
    Ok(())
}

#[test]
fn screened_reuse_rejects_same_size_rewrites_before_selection() -> Result<()> {
    let (_root, db) = setup()?;
    let historical = publish(&db, "first")?;
    let current = publish(&db, "other")?;
    let (mut lease, owned) = bind_deseq2(&db, &historical)?;
    let path = historical.payload_path.join("counts.tsv");
    let attached = owned.reattach_matching_generation(
        &historical,
        &Fence::never(),
        |candidate, _| {
            assert!(!candidate.is_selected);
            make_payload_writable(&path)?;
            fs::write(&path, "wrong")?;
            Ok(Some(()))
        },
        |_, ()| -> Result<()> { panic!("a changed payload reached the selection transaction") },
    )?;
    assert!(attached.is_none());
    assert_selected(&db, OutputGroup::De, db.project_id(), &current)?;
    lease.finish(JobOutcome::Failed, None)?;
    Ok(())
}

#[test]
fn scoped_reuse_discovery_bounds_rows_and_verified_file_witnesses() -> Result<()> {
    let (_root, db) = setup()?;
    let first = publish(&db, "first")?;
    let second = publish(&db, "second")?;
    let mut limits = GenerationInspectionLimits {
        max_json_bytes: 1024 * 1024,
        max_tree_entries: 4096,
        max_catalog_rows: 1,
        config_file_bytes: None,
        max_tree_depth: 64,
    };
    let bounded = db.with_inspection_limits(limits)?;
    assert!(
        bounded
            .committed_generation_history(OutputGroup::De, db.project_id())
            .is_err()
    );
    assert!(
        bounded
            .generation_candidates(
                OutputGroup::De,
                "deseq2",
                db.project_id(),
                &[&"a".repeat(64)]
            )
            .is_err()
    );
    let (largest, total): (i64, i64) = db.read(|conn| {
        Ok(conn.query_row(
            "SELECT MAX(octet_length(inventory_json)), SUM(octet_length(inventory_json))
             FROM artifact_generations",
            [],
            |row| Ok((row.get(0)?, row.get(1)?)),
        )?)
    })?;
    let (largest, total) = (u64::try_from(largest)?, u64::try_from(total)?);
    let head_bytes = crate::util::json_size_checked(&first, &Fence::never())?
        + crate::util::json_size_checked(&second, &Fence::never())?;
    limits.max_catalog_rows = 2;
    limits.max_json_bytes = largest.max(head_bytes);
    assert!(limits.max_json_bytes < total);
    let bounded = db.with_inspection_limits(limits)?;
    assert_eq!(
        bounded
            .committed_generation_history(OutputGroup::De, db.project_id())?
            .len(),
        2
    );
    limits.max_json_bytes = largest - 1;
    assert!(
        db.with_inspection_limits(limits)?
            .committed_generation_history(OutputGroup::De, db.project_id())
            .is_err()
    );
    let proof = reusable(&db, &first)?;
    let path = first.payload_path.join("counts.tsv");
    let witness = proof.file_witness(&path).unwrap();
    assert!(witness.matches_file()?);
    assert_eq!(
        proof.file_witness(&first.payload_path.join("./counts.tsv")),
        Some(witness)
    );
    assert!(
        proof
            .file_witness(&second.payload_path.join("counts.tsv"))
            .is_none()
    );
    assert!(
        proof
            .file_witness(&first.payload_path.join("unsealed.tsv"))
            .is_none()
    );
    Ok(())
}

#[test]
fn historical_selection_restores_registry_without_rewriting_producer_or_payload() -> Result<()> {
    let (_temp, db) = setup()?;
    assert!(!db.has_generation_history(OutputGroup::De, "deseq2", db.project_id())?);
    let first = publish(&db, "first")?;
    assert!(db.has_generation_history(OutputGroup::De, "deseq2", db.project_id())?);
    assert!(!db.has_generation_history(OutputGroup::De, "normalize", db.project_id())?);
    let witness = first.payload_path.parent().unwrap().join("seal.json");
    let original = fs::read(&witness)?;
    let original_registry = db.list_artifacts()?;
    let second = publish(&db, "second")?;
    db.write(|conn| {
        for (head, date) in [(&first, "2026-01-01"), (&second, "2026-01-02")] {
            conn.execute(
                "UPDATE artifact_generations SET committed_at=?1 WHERE generation_id=?2",
                params![date, head.generation_id],
            )?;
        }
        Ok(())
    })?;
    let candidates = db.generation_candidates(
        OutputGroup::De,
        "deseq2",
        db.project_id(),
        &[&"a".repeat(64), &"b".repeat(64)],
    )?;
    assert_eq!(candidates[0], second);
    assert!(candidates.contains(&first));
    for (group, stage, subject, request) in [
        (OutputGroup::Corr, "deseq2", db.project_id(), "a".repeat(64)),
        (
            OutputGroup::De,
            "normalize",
            db.project_id(),
            "a".repeat(64),
        ),
        (OutputGroup::De, "deseq2", "another subject", "a".repeat(64)),
        (OutputGroup::De, "deseq2", db.project_id(), "b".repeat(64)),
    ] {
        assert!(
            db.generation_candidates(group, stage, subject, &[&request])?
                .is_empty()
        );
    }
    let pinned_second = second.clone();
    let (mut lease, owned) = bind_deseq2(&db, &first)?;
    owned.atomic(|tx| {
        assert_eq!(
            tx.generation_candidates(
                OutputGroup::De,
                "deseq2",
                db.project_id(),
                &[&first.request_sha256]
            )?,
            vec![second.clone(), first.clone()]
        );
        Ok(())
    })?;
    let verified = reusable(&owned, &first)?;
    assert_eq!(verified.head(), &first);
    assert_eq!(verified.artifact_count(), 2);
    owned.reattach_generation(verified, &Fence::never(), |db| {
        db.set_project_stage_state("deseq2", ProjectStageState::Done, None)
    })?;
    assert_selected(&db, OutputGroup::De, db.project_id(), &first)?;
    assert_eq!(
        db.generation_candidates(
            OutputGroup::De,
            "deseq2",
            db.project_id(),
            &[&first.request_sha256]
        )?,
        vec![first.clone(), second.clone()]
    );
    assert_eq!(
        db.committed_generation_history(OutputGroup::De, db.project_id())?,
        vec![second.clone(), first.clone()]
    );
    assert_eq!(db.list_artifacts()?, original_registry);
    assert_eq!(fs::read(witness)?, original);
    assert!(db.verify_generation_head(&pinned_second)?);
    let event = db
        .list_events(100)?
        .into_iter()
        .find(|event| event.message == "selected verified committed generation")
        .unwrap();
    assert_eq!(event.context["producer_attempt_id"], first.attempt_id);
    assert_ne!(event.context["reuse_attempt_id"], first.attempt_id);
    assert_eq!(
        event.context["previous_generation_id"],
        second.generation_id
    );
    lease.finish(JobOutcome::Succeeded, None)?;
    Ok(())
}

#[test]
fn callback_failure_rolls_back_head_registry_events_state_and_attempt_success() -> Result<()> {
    let (_temp, db) = setup()?;
    let first = publish(&db, "first")?;
    let second = publish(&db, "second")?;
    let before = db.list_artifacts()?;
    let (mut lease, owned) = bind_deseq2(&db, &first)?;
    owned.set_project_stage_state("deseq2", ProjectStageState::Running, None)?;
    let events = db.list_events(100)?.len();
    let verified = reusable(&owned, &first)?;
    let result: Result<()> = owned.reattach_generation(verified, &Fence::never(), |db| {
        db.set_project_stage_state("deseq2", ProjectStageState::Done, None)?;
        db.append_event("deseq2", None, "must roll back", serde_json::json!({}))?;
        bail!("injected failure after reattachment")
    });
    assert!(result.is_err());
    assert_selected(&db, OutputGroup::De, db.project_id(), &second)?;
    assert_eq!(db.list_artifacts()?, before);
    assert_eq!(db.list_events(100)?.len(), events);
    owned.check_job()?;
    assert_eq!(
        project_stage(&db, "deseq2")?.state,
        ProjectStageState::Running
    );
    lease.finish(JobOutcome::Failed, None)?;
    Ok(())
}

#[test]
fn stale_selection_and_changed_catalog_cannot_reattach_a_verified_candidate() -> Result<()> {
    let (_temp, db) = setup()?;
    let first = publish(&db, "first")?;
    let verified = reusable(&db, &first)?;
    let second = publish(&db, "second")?;
    let (mut lease, owned) = bind_deseq2(&db, &first)?;
    let error = owned
        .reattach_generation(verified, &Fence::never(), |_| Ok(()))
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    let verified = reusable(&owned, &first)?;
    db.write(|conn| {
        conn.execute(
            "UPDATE artifact_generations SET artifacts_json='[]' WHERE generation_id=?1",
            [&first.generation_id],
        )?;
        Ok(())
    })?;
    let error = owned
        .reattach_generation(verified, &Fence::never(), |_| Ok(()))
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    assert!(
        owned
            .prepare_generation_reuse(&first, &Fence::never())?
            .is_none()
    );
    assert_selected(&db, OutputGroup::De, db.project_id(), &second)?;
    lease.finish(JobOutcome::Failed, None)?;
    Ok(())
}

#[test]
fn corrupt_payloads_and_changed_payloads_after_preparation_are_rejected() -> Result<()> {
    let (_temp, db) = setup()?;
    let first = publish(&db, "first")?;
    let verified = reusable(&db, &first)?;
    let second = publish(&db, "second")?;
    let corrupted = first.payload_path.join("counts.tsv");
    make_payload_writable(&corrupted)?;
    fs::write(&corrupted, "corruption")?;
    assert!(
        db.prepare_generation_reuse(&first, &Fence::never())?
            .is_none()
    );
    let (mut lease, owned) = bind_deseq2(&db, &first)?;
    let error = owned
        .reattach_generation(verified, &Fence::never(), |_| Ok(()))
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    assert_selected(&db, OutputGroup::De, db.project_id(), &second)?;
    lease.finish(JobOutcome::Failed, None)?;
    Ok(())
}

#[test]
fn wrong_attempt_request_stage_project_and_cancelled_owner_cannot_select_history() -> Result<()> {
    let (_temp, db) = setup()?;
    let first = publish(&db, "first")?;
    assert!(
        db.reattach_generation(reusable(&db, &first)?, &Fence::never(), |_| Ok(()))
            .is_err()
    );
    for stage in ["deseq2", "normalize"] {
        let mut lease = JobLease::try_acquire(&db, stage.parse().unwrap(), None, &[])?.unwrap();
        let owned = lease.database();
        owned.set_job_request(&if stage == "deseq2" {
            "b".repeat(64)
        } else {
            first.request_sha256.clone()
        })?;
        assert!(
            owned
                .reattach_generation(reusable(&owned, &first)?, &Fence::never(), |_| Ok(()))
                .is_err()
        );
        lease.finish(JobOutcome::Failed, None)?;
    }
    let (_other_temp, other) = setup()?;
    let verified = reusable(&db, &first)?;
    assert!(
        other
            .reattach_generation(verified, &Fence::never(), |_| Ok(()))
            .is_err()
    );
    let (mut lease, owned) = bind_deseq2(&db, &first)?;
    let verified = reusable(&owned, &first)?;
    let attempts = db.list_job_attempts(1)?;
    db.cancel_job(&attempts[0].attempt_id)?;
    assert!(
        owned
            .reattach_generation(verified, &Fence::never(), |_| Ok(()))
            .is_err()
    );
    lease.finish(JobOutcome::Interrupted, None)?;
    assert_selected(&db, OutputGroup::De, db.project_id(), &first)?;
    Ok(())
}

#[test]
fn selection_without_a_current_head_leaves_unsealed_registrations_alone() -> Result<()> {
    let (temp, db) = setup()?;
    let first = publish(&db, "first")?;
    let legacy = temp.path().join("de/legacy.tsv");
    fs::create_dir_all(legacy.parent().unwrap())?;
    fs::write(&legacy, "old legacy payload")?;
    let mut record = db.list_artifacts()?.remove(0);
    record.path = legacy.to_string_lossy().into_owned();
    record.checksum = file_checksum::<Sha256>(&legacy)?;
    record.bytes = fs::metadata(&legacy)?.len();
    db.record_artifact(&record)?;
    let original = db.list_artifacts()?;
    db.write(|conn| {
        conn.execute(
            "DELETE FROM generation_heads WHERE project_id=?1 AND output_group='de'",
            [db.project_id()],
        )?;
        Ok(())
    })?;
    let (mut lease, owned) = bind_deseq2(&db, &first)?;
    let verified = reusable(&owned, &first)?;
    owned.reattach_generation(verified, &Fence::never(), |_| Ok(()))?;
    assert_eq!(db.list_artifacts()?, original);
    assert_eq!(fs::read_to_string(legacy)?, "old legacy payload");
    let outputs = db.generation_output_artifacts(&first)?;
    assert!(outputs.iter().all(|output| output.path != record.path));
    assert_selected(&db, OutputGroup::De, db.project_id(), &first)?;
    lease.finish(JobOutcome::Succeeded, None)?;
    Ok(())
}
