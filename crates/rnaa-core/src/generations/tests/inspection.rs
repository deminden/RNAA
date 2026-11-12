use super::*;

#[test]
fn ingest_metadata_plan_tracks_its_run_history_without_loading_the_whole_cohort() -> Result<()> {
    let (_root, db) = setup()?;
    ensure_run(&db)?;
    let before = db.run_generation_metadata_plan("RUN1")?;
    let mut unrelated = db.get_run("RUN1")?.unwrap();
    unrelated.run_accession = "RUN2".into();
    unrelated
        .metadata
        .insert("large_unrelated_field".into(), "x".repeat(1024 * 1024));
    db.upsert_run(&unrelated)?;
    assert_eq!(db.run_generation_metadata_plan("RUN1")?, before);
    let bounded = db.with_inspection_limits(before.limits)?;
    let mut current = db.get_run("RUN1")?.unwrap();
    current
        .metadata
        .insert("growing_subject_field".into(), "x".repeat(1024 * 1024));
    db.upsert_run(&current)?;
    assert!(bounded.get_run("RUN1").is_err());
    let after = db.run_generation_metadata_plan("RUN1")?;
    assert!(after.memory_bytes > before.memory_bytes + 128 * 1024 * 1024);
    assert!(
        db.with_inspection_limits(after.limits)?
            .get_run("RUN1")?
            .is_some()
    );
    publish_quant(&db, "count history")?;
    assert!(db.run_generation_metadata_plan("RUN1")?.memory_bytes > after.memory_bytes);
    Ok(())
}

#[test]
fn scoped_reads_reject_growing_catalog_json_before_decoding() -> Result<()> {
    let (_root, db) = setup()?;
    let head = publish(&db, "old")?;
    let plan = db.analysis_metadata_plan()?;
    let bounded = db.with_inspection_limits(plan.limits)?;
    let padding = " ".repeat(plan.limits.max_json_bytes as usize + 1);
    db.write(|connection| {
        connection.execute("UPDATE artifact_generations SET artifacts_json=artifacts_json || ?1 WHERE generation_id=?2",
            params![padding, head.generation_id])?;
        Ok(())
    })?;
    let error = bounded.generation_output_artifacts(&head).unwrap_err();
    assert!(format!("{error:#}").contains("inspection byte limit"));
    assert!(db.generation_output_artifacts(&head).is_ok());
    assert!(db.analysis_metadata_plan()?.memory_bytes > plan.memory_bytes);
    db.write(|connection| {
        connection.execute("UPDATE artifact_generations SET inventory_json=inventory_json || ?1 WHERE generation_id=?2",
            params![padding, head.generation_id])?;
        Ok(())
    })?;
    assert!(
        bounded
            .generation_head(OutputGroup::De, db.project_id())
            .is_err()
    );
    assert!(bounded.verify_generation_head(&head).is_err());
    assert_eq!(
        db.generation_head(OutputGroup::De, db.project_id())?,
        Some(head)
    );
    Ok(())
}

#[test]
fn oversized_disk_witness_is_rejected_without_changing_default_validation() -> Result<()> {
    use std::io::Write;
    let (_root, db) = setup()?;
    let head = publish(&db, "old")?;
    let plan = db.analysis_metadata_plan()?;
    let bounded = db.with_inspection_limits(plan.limits)?;
    fs::OpenOptions::new()
        .append(true)
        .open(head.payload_path.parent().unwrap().join("seal.json"))?
        .write_all(&vec![b' '; plan.limits.max_json_bytes as usize + 1])?;
    let error = bounded.verify_generation_head(&head).unwrap_err();
    assert!(format!("{error:#}").contains("seal witness exceeds"));
    assert!(db.verify_generation_head(&head)?);
    Ok(())
}

#[test]
fn streaming_tree_checks_bound_directories_and_preserve_unexpected_file_detection() -> Result<()> {
    let (_root, db) = setup()?;
    let head = publish(&db, "old")?;
    let mut limits = db.analysis_metadata_plan()?.limits;
    limits.max_tree_entries = walkdir::WalkDir::new(&head.payload_path)
        .into_iter()
        .count() as u64
        + 1;
    let bounded = db.with_inspection_limits(limits)?;
    for index in 0..8 {
        fs::create_dir(head.payload_path.join(format!("empty-{index}")))?;
    }
    assert!(db.verify_generation_head(&head)?);
    assert!(
        format!("{:#}", bounded.verify_generation_head(&head).unwrap_err())
            .contains("entry/depth limit")
    );
    for index in 0..8 {
        fs::remove_dir(head.payload_path.join(format!("empty-{index}")))?;
    }
    assert!(bounded.verify_generation_head(&head)?);
    fs::write(head.payload_path.join("unexpected"), "extra")?;
    assert!(!db.verify_generation_head(&head)?);
    assert!(!bounded.verify_generation_head(&head)?);
    Ok(())
}

#[test]
fn streaming_tree_checks_enforce_depth_and_full_artifact_identity() -> Result<()> {
    let (_root, db) = setup()?;
    let head = publish(&db, "old")?;
    let mut limits = db.analysis_metadata_plan()?.limits;
    limits.max_tree_depth = 2;
    let bounded = db.with_inspection_limits(limits)?;
    let deep = head.payload_path.join("a/b/c");
    fs::create_dir_all(&deep)?;
    assert!(bounded.verify_generation_head(&head).is_err());
    assert!(db.verify_generation_head(&head)?);
    fs::remove_dir_all(head.payload_path.join("a"))?;
    let mut seal = db.committed_seal(&head.generation_id)?.unwrap();
    seal.files[0].kind = "forged".into();
    let json = serde_json::to_string(&seal)?;
    db.write(|connection| {
        connection.execute(
            "UPDATE artifact_generations SET inventory_json=?1 WHERE generation_id=?2",
            params![json, head.generation_id],
        )?;
        Ok(())
    })?;
    fs::write(head.payload_path.parent().unwrap().join("seal.json"), json)?;
    assert!(!bounded.verify_generation_head(&head)?);
    assert!(!db.verify_generation_head(&head)?);
    Ok(())
}

#[test]
fn scoped_scientific_request_reads_apply_json_limit_before_parsing() -> Result<()> {
    let (_root, db) = setup()?;
    let limits = db.analysis_metadata_plan()?.limits;
    let bounded = db.with_inspection_limits(limits)?;
    let digest = "f".repeat(64);
    db.write(|connection| {
        connection.execute("INSERT INTO scientific_requests(project_id,request_sha256,stage,policy_sha256,request_json) VALUES(?1,?2,'deseq2',?2,?3)",
            params![db.project_id(), digest, " ".repeat(limits.max_json_bytes as usize + 1)])?;
        Ok(())
    })?;
    assert!(
        format!("{:#}", bounded.scientific_request(&digest).unwrap_err())
            .contains("inspection byte limit")
    );
    assert!(db.scientific_request(&digest).is_err());
    Ok(())
}
