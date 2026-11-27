use super::*;
use crate::error::{Condition, condition};
use std::sync::atomic::{AtomicUsize, Ordering};

fn assert_unsealed(generation: &Generation) {
    assert!(generation.seal.is_none());
    assert!(
        !generation
            .head
            .payload_path
            .parent()
            .unwrap()
            .join("seal.json")
            .exists()
    );
}

#[test]
fn publication_rejects_changed_prepared_bytes_during_sealing() -> Result<()> {
    use crate::{fingerprint::StageRequest, jobs::lifecycle::Publication};

    let (_root, db) = setup()?;
    let first = publish(&db, "old")?;
    let request = StageRequest::new("deseq2", 1, serde_json::json!({"test": "prepared bytes"}));
    let mut lease = fixture_lease(&db, JobStage::Deseq2, None, &[], &request.digest()?)?;
    let mut generation = Generation::begin(&lease.database(), OutputGroup::De)?;
    let file = generation.head.payload_path.join("counts.tsv");
    let record = write_artifact(&db, ArtifactKind::Counts, &file, None, b"abc")?;
    fs::write(&file, b"xyz")?;
    let error = Publication::new(&mut generation, &request, &[])
        .commit::<()>(
            &[record],
            &Fence::never(),
            |_| panic!("changed prepared payload was sealed"),
            |_, _| Ok(()),
        )
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    assert_unsealed(&generation);
    assert_head(&db, &first, "old")?;
    lease.finish(JobOutcome::Failed, None)?;
    Ok(())
}

#[test]
fn duplicate_output_registration_preserves_the_previous_head() -> Result<()> {
    let (_root, db) = setup()?;
    let first = publish(&db, "old")?;
    let (mut lease, mut generation, records) = preparing(&db, "new")?;
    generation.seal(&required(&records), &"a".repeat(64))?;
    let mut duplicates = records.clone();
    duplicates.push(records[0].clone());
    let error = generation
        .commit::<()>(&duplicates, |_| {
            panic!("duplicate outputs reached catalog publication")
        })
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    assert_head(&db, &first, "old")?;
    generation.commit(&records, |_| Ok(()))?;
    lease.finish(JobOutcome::Succeeded, None)?;
    Ok(())
}

#[test]
fn publication_plans_include_unreachable_history_and_reject_growing_catalog_reads() -> Result<()> {
    let (_root, db) = setup()?;
    let first = publish(&db, "old")?;
    let before = db.publication_metadata_plan()?;
    let (_lease, generation, _records) = preparing(&db, "candidate")?;
    // This document is not reachable from the current DE/Corr heads. QC can
    // still inspect historical counts, so size it without decoding its JSON.
    db.write(|conn| {
        conn.execute("UPDATE artifact_generations SET state='COMMITTED',inventory_json=?1,artifacts_json='[]' WHERE generation_id=?2",
            params![" ".repeat(2 * 1024 * 1024), generation.head.generation_id])?;
        Ok(())
    })?;
    let after = db.publication_metadata_plan()?;
    assert!(after.memory_bytes > before.memory_bytes + 128 * 1024 * 1024);
    assert_selected(&db, OutputGroup::De, db.project_id(), &first)?;
    let mut limits = after.limits;
    limits.max_json_bytes = 32;
    let bounded = db.with_inspection_limits(limits)?;
    let error = bounded.list_artifacts().unwrap_err();
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    assert!(after.with_additional_metadata(u64::MAX).is_err());
    Ok(())
}

#[cfg(unix)]
#[test]
fn a_symlinked_payload_root_is_rejected_before_and_after_sealing() -> Result<()> {
    for sealed in [false, true] {
        let (_root, db) = setup()?;
        let first = publish(&db, "old")?;
        let (mut lease, mut generation, records) = preparing(&db, "new")?;
        if sealed {
            generation.seal(&required(&records), &"a".repeat(64))?;
        }
        let payload = &generation.head.payload_path;
        let moved = payload.parent().unwrap().join("moved-payload");
        fs::rename(payload, &moved)?;
        std::os::unix::fs::symlink(&moved, payload)?;
        let result = if sealed {
            generation.commit(&records, |_| Ok(()))
        } else {
            generation.seal(&required(&records), &"a".repeat(64))
        };
        assert_eq!(
            condition(&result.unwrap_err()),
            Some(Condition::InputChanged)
        );
        assert_head(&db, &first, "old")?;
        assert_eq!(fs::read(moved.join("counts.tsv"))?, b"new");
        drop(generation);
        lease.finish(JobOutcome::Failed, None)?;
    }
    Ok(())
}

#[test]
fn cancellation_during_input_or_payload_hashing_preserves_the_committed_head() -> Result<()> {
    for cancel_input in [true, false] {
        let (root, db) = setup()?;
        let first = publish(&db, "old")?;
        let value = "x".repeat(2 * 1024 * 1024);
        let source = root.path().join("external.tsv");
        let input = crate::test_support::write_witness("SOURCE", &source, &value)?;
        let (mut lease, mut generation, records) = preparing(&db, &value)?;
        let calls = AtomicUsize::new(0);
        let probe = || {
            if calls.fetch_add(1, Ordering::Relaxed) + 1 == 8 {
                assert!(db.cancel_job(lease.attempt_id())?);
            }
            Ok(())
        };
        let result = generation.seal_expected_checked(
            &required(&records),
            &"a".repeat(64),
            if cancel_input {
                std::slice::from_ref(&input)
            } else {
                &[]
            },
            &[],
            &Fence::unthrottled(&probe),
        );
        assert!(result.is_err());
        // Neither complete 2 MiB file needs to be hashed before cancellation is
        // noticed. Both paths use the real owned-job cancellation fence.
        assert_eq!(calls.load(Ordering::Relaxed), 8);
        assert_unsealed(&generation);
        assert_head(&db, &first, "old")?;
        assert!(generation.commit(&records, |_| Ok(())).is_err());
        lease.finish(JobOutcome::Interrupted, None)?;
        drop(generation);
        assert_eq!(db.recover_generations()?, 1);
        assert_eq!(db.list_job_attempts(1)?[0].state, "CANCELLED");
    }
    Ok(())
}

#[test]
fn caller_cancellation_during_commit_rehash_leaves_generation_sealed() -> Result<()> {
    let (_root, db) = setup()?;
    let first = publish(&db, "old")?;
    let (mut lease, mut generation, records) = preparing(&db, &"x".repeat(2 * 1024 * 1024))?;
    generation.seal(&required(&records), &"a".repeat(64))?;

    let calls = AtomicUsize::new(0);
    let probe = || {
        if calls.fetch_add(1, Ordering::Relaxed) == 7 {
            return Err(Condition::Cancelled.into());
        }
        Ok(())
    };
    let error = generation
        .commit_outcome_checked::<()>(
            &records,
            |_| panic!("interrupted publication reached completion"),
            JobOutcome::Succeeded,
            None,
            &Fence::unthrottled(&probe),
        )
        .unwrap_err();

    assert_eq!(condition(&error), Some(Condition::Cancelled));
    assert_head(&db, &first, "old")?;
    // A retry with a live caller can still commit the sealed generation.
    generation.commit(&records, |_| Ok(()))?;
    assert_eq!(
        db.generation_head(OutputGroup::De, db.project_id())?,
        Some(generation.head().clone())
    );
    lease.finish(JobOutcome::Succeeded, None)?;
    Ok(())
}

#[test]
fn publication_honors_scoped_tree_and_json_limits_without_replacing_the_head() -> Result<()> {
    for refused in ["entries", "depth", "json"] {
        let (_root, db) = setup()?;
        let first = publish(&db, "old")?;
        let mut limits = db.analysis_metadata_plan(false)?.limits;
        match refused {
            "entries" => limits.max_tree_entries = 2,
            "depth" => limits.max_tree_depth = 1,
            "json" => limits.max_json_bytes = 32,
            _ => unreachable!(),
        }
        let bounded = db.with_inspection_limits(limits)?;
        let (mut lease, mut generation, records) = preparing(&bounded, "new")?;
        if refused == "depth" {
            fs::create_dir_all(generation.head.payload_path.join("deep/nested"))?;
            fs::write(
                generation.head.payload_path.join("deep/nested/unexpected"),
                "x",
            )?;
        }
        let error = generation
            .seal(&required(&records), &"a".repeat(64))
            .unwrap_err();
        assert_eq!(condition(&error), Some(Condition::ResourceRefused));
        assert_head(&db, &first, "old")?;
        assert_unsealed(&generation);
        drop(generation);
        lease.finish(JobOutcome::Failed, Some("publication limit test"))?;
    }
    Ok(())
}

#[test]
fn publication_rechecks_tree_limits_after_sealing() -> Result<()> {
    let (_root, db) = setup()?;
    let first = publish(&db, "old")?;
    let mut limits = db.analysis_metadata_plan(false)?.limits;
    // Root, the empty de directory and the two outputs exactly fit.
    limits.max_tree_entries = 4;
    let bounded = db.with_inspection_limits(limits)?;
    let (mut lease, mut generation, records) = preparing(&bounded, "new")?;
    generation.seal(&required(&records), &"a".repeat(64))?;
    fs::write(generation.head.payload_path.join("extra"), "unexpected")?;
    let error = generation.commit(&records, |_| Ok(())).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    assert_head(&db, &first, "old")?;
    assert_eq!(db.list_job_attempts(1)?[0].state, "RUNNING");
    drop(generation);
    lease.finish(JobOutcome::Failed, None)?;
    Ok(())
}
