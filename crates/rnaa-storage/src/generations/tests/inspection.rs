use super::*;
use crate::error::{Condition, condition};

#[test]
fn selected_head_lists_obey_aggregate_catalog_budgets() -> Result<()> {
    let (_root, db) = setup()?;
    let de = publish(&db, "de")?;
    let quant = publish_quant(&db, "quant")?;
    let heads = [de, quant];
    let plan = db.report_metadata_plan()?;
    assert_eq!(
        db.with_inspection_limits(plan.limits)?.generation_heads()?,
        heads
    );

    let mut row_limit = plan.limits;
    row_limit.max_catalog_rows = 1;

    // Both seals fit individually. Their combined JSON exceeds this allowance.
    let mut byte_limit = plan.limits;
    let largest: i64 = db.read_row(
        "SELECT MAX(octet_length(inventory_json)) FROM artifact_generations",
        [],
        |row| row.get(0),
    )?;
    byte_limit.max_json_bytes = u64::try_from(largest)? + 512;

    let paths = ProjectPaths::new(db.path().parent().unwrap());
    let quant = &heads[1];
    for limits in [row_limit, byte_limit] {
        let bounded = db.with_inspection_limits(limits)?;
        for head in &heads {
            assert_eq!(
                bounded.generation_heads_for_group(head.output_group)?,
                std::slice::from_ref(head)
            );
        }
        let count = paths.with_count_paths(&bounded, [quant.subject.as_str()])?;
        assert!(
            count
                .quant_run_dir(&quant.subject)
                .starts_with(&quant.payload_path)
        );
        let error = bounded.generation_heads().unwrap_err();
        assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    }
    Ok(())
}

#[test]
fn ingest_metadata_plans_track_the_run_row_and_witnesses_without_sample_annotations() -> Result<()>
{
    let (_root, db) = setup()?;
    ensure_run(&db)?;
    let before = db.extraction_metadata_plan("RUN1", None)?;
    let before_download = db.download_publication_metadata_plan("RUN1")?;
    let mut unrelated = db.get_run_for_ingest("RUN1")?.unwrap();
    unrelated.run_accession = "RUN2".into();
    unrelated
        .metadata
        .insert("large_unrelated_field".into(), "x".repeat(1024 * 1024));
    db.upsert_run(&unrelated)?;
    assert_eq!(db.extraction_metadata_plan("RUN1", None)?, before);
    let bounded = db.with_inspection_limits(before.limits)?;
    let mut current = db.get_run_for_ingest("RUN1")?.unwrap();
    current
        .metadata
        .insert("growing_subject_field".into(), "x".repeat(1024 * 1024));
    db.upsert_run(&current)?;
    assert!(bounded.selected_runs(["RUN1"].into_iter()).is_err());
    assert_eq!(db.extraction_metadata_plan("RUN1", None)?, before);
    assert_eq!(
        db.download_publication_metadata_plan("RUN1")?,
        before_download
    );
    let projected = bounded.get_run_for_ingest("RUN1")?.unwrap();
    assert!(projected.metadata.is_empty());
    assert_eq!(projected.library_layout, current.library_layout);
    assert_eq!(projected.remote_files, current.remote_files);
    assert_eq!(bounded.run_state("RUN1")?, Some(current.state));
    assert_eq!(bounded.run_state("MISSING")?, None);

    current.instrument_model = Some("x".repeat(before.limits.max_json_bytes as usize));
    db.upsert_run(&current)?;
    let error = bounded.get_run_for_ingest("RUN1").unwrap_err();
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    assert_eq!(bounded.run_state("RUN1")?, Some(current.state));
    let after = db.extraction_metadata_plan("RUN1", None)?;
    assert!(after.memory_bytes > before.memory_bytes);
    assert!(
        db.download_publication_metadata_plan("RUN1")?.memory_bytes > before_download.memory_bytes
    );
    assert_eq!(
        db.with_inspection_limits(after.limits)?
            .get_run_for_ingest("RUN1")?
            .unwrap()
            .instrument_model,
        current.instrument_model
    );
    publish_quant(&db, "count history")?;
    assert!(db.extraction_metadata_plan("RUN1", None)?.memory_bytes > after.memory_bytes);
    Ok(())
}

#[test]
fn scoped_reads_reject_growing_catalog_json_before_decoding() -> Result<()> {
    let (_root, db) = setup()?;
    let head = publish(&db, "old")?;
    let plan = db.analysis_metadata_plan(false)?;
    let bounded = db.with_inspection_limits(plan.limits)?;
    let selected = |db: &Database| db.selected_generation_outputs(OutputGroup::De, db.project_id());
    let registered = |db: &Database| db.generation_output_artifacts(&head);
    let verified = |db: &Database| db.verified_generation_outputs(&head, &Fence::never());
    let outputs = registered(&db)?;
    assert_eq!(selected(&bounded)?, Some((head.clone(), outputs.clone())));
    assert_eq!(verified(&bounded)?, Some(outputs));
    let oversized = plan.limits.max_json_bytes as usize + 1;
    let padding = "α".repeat(oversized.div_ceil(2));
    db.write(|connection| {
        connection.execute("UPDATE artifact_generations SET artifacts_json=json_set(artifacts_json, '$[0].probe', ?1) WHERE generation_id=?2",
            params![padding, head.generation_id])?;
        Ok(())
    })?;
    for error in [
        registered(&bounded).unwrap_err(),
        selected(&bounded).unwrap_err(),
        verified(&bounded).unwrap_err(),
    ] {
        assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    }
    assert!(registered(&db).is_ok());
    // The sole head contributes to both the sum and the maximum.
    let added_bytes = (padding.len() + r#","probe":"""#.len()) as u64;
    assert_eq!(
        db.analysis_metadata_plan(false)?.limits.max_json_bytes - plan.limits.max_json_bytes,
        8 * added_bytes
    );
    db.write(|connection| {
        connection.execute("UPDATE artifact_generations SET inventory_json=inventory_json || ?1 WHERE generation_id=?2",
            params![" ".repeat(oversized), head.generation_id])?;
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
        Some(head.clone())
    );
    db.write(|connection| {
        connection.execute(
            "UPDATE artifact_generations SET artifacts_json=json_set(artifacts_json, '$[0].checksum', ?1) WHERE generation_id=?2",
            params!["0".repeat(64), head.generation_id],
        )?;
        Ok(())
    })?;
    for error in [
        registered(&db).unwrap_err(),
        selected(&db).unwrap_err(),
        verified(&db).unwrap_err(),
    ] {
        assert_eq!(condition(&error), Some(Condition::InputChanged));
    }
    Ok(())
}

#[test]
fn oversized_disk_witness_is_rejected_without_changing_default_validation() -> Result<()> {
    use std::io::Write;
    let (_root, db) = setup()?;
    let head = publish(&db, "old")?;
    let plan = db.analysis_metadata_plan(false)?;
    let bounded = db.with_inspection_limits(plan.limits)?;
    fs::OpenOptions::new()
        .append(true)
        .open(head.payload_path.parent().unwrap().join("seal.json"))?
        .write_all(&vec![b' '; plan.limits.max_json_bytes as usize + 1])?;
    let error = bounded.verify_generation_head(&head).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    assert!(db.verify_generation_head(&head)?);
    Ok(())
}

#[test]
fn streaming_tree_checks_bound_directories_and_preserve_unexpected_file_detection() -> Result<()> {
    let (_root, db) = setup()?;
    let head = publish(&db, "old")?;
    let mut limits = db.analysis_metadata_plan(false)?.limits;
    limits.max_tree_entries = walkdir::WalkDir::new(&head.payload_path)
        .into_iter()
        .count() as u64
        + 1;
    let bounded = db.with_inspection_limits(limits)?;
    for index in 0..8 {
        fs::create_dir(head.payload_path.join(format!("empty-{index}")))?;
    }
    assert!(db.verify_generation_head(&head)?);
    let error = bounded.verify_generation_head(&head).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    for index in 0..8 {
        fs::remove_dir(head.payload_path.join(format!("empty-{index}")))?;
    }
    assert!(bounded.verify_generation_head(&head)?);
    fs::write(head.payload_path.join("unexpected"), "extra")?;
    assert!(!db.verify_generation_head(&head)?);
    assert!(!bounded.verify_generation_head(&head)?);
    assert!(
        bounded
            .verified_generation_outputs(&head, &Fence::never())?
            .is_none()
    );
    Ok(())
}

#[test]
fn streaming_tree_checks_enforce_depth_and_full_artifact_identity() -> Result<()> {
    let (_root, db) = setup()?;
    let head = publish(&db, "old")?;
    let mut limits = db.analysis_metadata_plan(false)?.limits;
    limits.max_tree_depth = 2;
    let bounded = db.with_inspection_limits(limits)?;
    let deep = head.payload_path.join("a/b/c");
    fs::create_dir_all(&deep)?;
    assert!(bounded.verify_generation_head(&head).is_err());
    assert!(db.verify_generation_head(&head)?);
    fs::remove_dir_all(head.payload_path.join("a"))?;
    let mut seal = db.committed_seal(&head.generation_id)?.unwrap();
    seal.files[0].kind = "forged".into();
    replace_fixture_seal(&db, &seal)?;
    assert!(!bounded.verify_generation_head(&head)?);
    assert!(!db.verify_generation_head(&head)?);
    Ok(())
}

#[test]
fn scoped_scientific_request_reads_apply_json_limit_before_parsing() -> Result<()> {
    let (_root, db) = setup()?;
    let limits = db.analysis_metadata_plan(false)?.limits;
    let bounded = db.with_inspection_limits(limits)?;
    let digest = "f".repeat(64);
    db.write(|connection| {
        connection.execute("INSERT INTO scientific_requests(project_id,request_sha256,stage,policy_sha256,request_json) VALUES(?1,?2,'deseq2',?2,?3)",
            params![db.project_id(), digest, " ".repeat(limits.max_json_bytes as usize + 1)])?;
        Ok(())
    })?;
    let error = bounded.scientific_request(&digest).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    assert!(db.scientific_request(&digest).is_err());
    Ok(())
}
