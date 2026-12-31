//! What a complete generation is, and what remains after a failure.
use super::*;

#[test]
fn replacing_a_generation_preserves_old_readers_and_retires_old_registry_entries() -> Result<()> {
    let (_root, db) = setup()?;
    let first = publish(&db, "old")?;
    let pinned = ProjectPaths::new(db.path().parent().unwrap()).with_generation_heads(&db)?;
    let next = publish(&db, "new")?;
    assert_ne!(first.generation_id, next.generation_id);
    assert_head(&db, &next, "new")?;
    assert_eq!(
        fs::read_to_string(first.payload_path.join("counts.tsv"))?,
        "old"
    );
    assert_eq!(pinned.de_dir, first.payload_path.join("de"));
    assert_eq!(db.list_job_attempts(2)?[0].state, "SUCCEEDED");
    assert_eq!(project_stage(&db, "deseq2")?.state, ProjectStageState::Done);
    Ok(())
}

#[test]
fn publication_failure_rolls_back_head_artifacts_state_event_and_attempt() -> Result<()> {
    let (_root, db) = setup()?;
    let first = publish(&db, "old")?;
    let (mut lease, mut generation, records) = preparing(&db, "new")?;
    generation.seal(&required(&records), &"a".repeat(64))?;
    let result: Result<()> = generation.commit(&records, |db| {
        db.set_project_stage_state("deseq2", ProjectStageState::Done, None)?;
        db.append_event("deseq2", None, "must roll back", serde_json::json!({}))?;
        bail!("injected registration failure");
    });
    assert!(result.is_err());
    assert_head(&db, &first, "old")?;
    assert_eq!(
        project_stage(&db, "deseq2")?.state,
        ProjectStageState::Running
    );
    assert_eq!(db.list_job_attempts(1)?[0].state, "RUNNING");
    assert!(
        !db.list_events(100)?
            .iter()
            .any(|event| event.message == "must roll back")
    );
    drop(generation);
    lease.finish(JobOutcome::Failed, Some("publication failed"))?;
    Ok(())
}

#[test]
fn missing_seals_and_incomplete_catalog_heads_never_count_as_valid_generations() -> Result<()> {
    let (_root, db) = setup()?;
    let head = publish(&db, "valid")?;
    assert!(verify_selected(&db, OutputGroup::De, db.project_id())?);
    fs::write(
        head.payload_path.parent().unwrap().join("seal.json"),
        "damaged seal",
    )?;
    assert!(!verify_selected(&db, OutputGroup::De, db.project_id())?);
    set_fixture_state(&db, &head, "SEALED")?;
    assert!(
        db.generation_head(OutputGroup::De, db.project_id())
            .is_err()
    );
    assert!(
        ProjectPaths::new(db.path().parent().unwrap())
            .with_generation_heads(&db)
            .is_err()
    );
    Ok(())
}

#[test]
fn missing_outputs_mutated_seals_and_cancelled_workers_cannot_publish() -> Result<()> {
    let (_root, db) = setup()?;
    let first = publish(&db, "old")?;
    let (mut lease, mut generation, records) = preparing(&db, "new")?;
    let mut required = required(&records);
    let file = &required[0];
    let alias = file
        .parent()
        .unwrap()
        .join(".")
        .join(file.file_name().unwrap());
    assert_ne!(alias.as_os_str(), file.as_os_str());
    required[0] = alias;
    let payload = &generation.head.payload_path;
    let empty = payload.join("empty.tsv");
    fs::write(&empty, b"")?;
    for invalid in [empty, payload.join("missing.tsv")] {
        required.push(invalid);
        assert!(generation.seal(&required, &"a".repeat(64)).is_err());
        required.pop();
    }
    generation.seal(&required, &"a".repeat(64))?;
    let path = &records[0].path;
    let sealed = fs::metadata(path)?.permissions();
    #[cfg(unix)]
    assert!(sealed.readonly());
    make_payload_writable(path)?;
    fs::write(path, "bad")?;
    fs::set_permissions(path, sealed.clone())?;
    assert!(generation.commit(&records, |_| Ok(())).is_err());
    assert_head(&db, &first, "old")?;
    make_payload_writable(path)?;
    fs::write(path, "new")?;
    fs::set_permissions(path, sealed)?;
    assert!(db.cancel_job(lease.attempt_id())?);
    assert!(generation.commit(&records, |_| Ok(())).is_err());
    assert_head(&db, &first, "old")?;
    lease.finish(JobOutcome::Failed, None)?;
    drop(generation);
    assert_eq!(db.recover_generations()?, 1);
    assert_eq!(db.list_job_attempts(1)?[0].state, "CANCELLED");
    Ok(())
}

#[test]
fn atomic_contexts_close_and_panics_do_not_leak_partial_writes() -> Result<()> {
    let (_root, db) = setup()?;
    let escaped = db.atomic(|context| {
        context.set_project_stage_state("corr", ProjectStageState::Pending, None)?;
        assert_eq!(
            project_stage(context, "corr")?.state,
            ProjectStageState::Pending
        );
        Ok(context.clone())
    })?;
    assert!(
        escaped
            .set_project_stage_state("corr", ProjectStageState::Done, None)
            .is_err()
    );
    let panic = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        let _: Result<()> = db.atomic(|context| {
            context.set_project_stage_state("corr", ProjectStageState::Done, None)?;
            panic!("injected atomic callback panic");
        });
    }));
    assert!(panic.is_err());
    assert_eq!(
        project_stage(&db, "corr")?.state,
        ProjectStageState::Pending
    );
    db.set_project_stage_state("corr", ProjectStageState::Failed, None)?;
    Ok(())
}

#[cfg(unix)]
#[test]
fn seals_reject_output_links_outside_the_generation() -> Result<()> {
    let (root, db) = setup()?;
    let (_lease, mut generation, records) = preparing(&db, "new")?;
    let outside = root.path().join("outside");
    fs::write(&outside, "unsafe")?;
    std::os::unix::fs::symlink(&outside, generation.head.payload_path.join("link"))?;
    assert!(
        generation
            .seal(&required(&records), &"a".repeat(64))
            .is_err()
    );
    Ok(())
}
