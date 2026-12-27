use super::*;
use crate::error::{Condition, condition};
use crate::test_support::project_stage;
use crate::test_support::run_record;
use crate::{ProjectConfig, ProjectStageState, RunState};

fn publish_cohort(
    db: &Database,
    runs: &[RunRecord],
    selectors: &SelectorContract,
    expected_head: Option<&str>,
) -> Result<ActiveCohort> {
    db.publish_resolved_cohort(runs, selectors, expected_head, |_| Ok(()))
}

fn run(db: &Database, id: &str, sample: Option<&str>) -> RunRecord {
    RunRecord {
        study_accession: "STUDY".into(),
        sample_accession: sample.map(Into::into),
        ..run_record(db, id, RunState::QuantDone)
    }
}

fn inspection_limits() -> crate::generations::GenerationInspectionLimits {
    crate::generations::GenerationInspectionLimits {
        max_json_bytes: 64 * 1024,
        max_tree_entries: 4096,
        max_catalog_rows: 4096,
        config_file_bytes: None,
        max_tree_depth: 64,
    }
}

#[test]
fn selected_cohort_does_not_decode_inactive_history() -> Result<()> {
    let (_root, db) = crate::test_support::temp_project()?;
    let active = run(&db, "ACTIVE", Some("BIO1"));
    let mut inactive = run(&db, "OLD", Some("BIO2"));
    inactive
        .metadata
        .insert("unused".into(), "x".repeat(128 * 1024));
    inactive
        .metadata
        .insert("biological_sample_id".into(), " Archived donor ".into());
    db.upsert_run(&inactive)?;
    let head = publish_cohort(
        &db,
        std::slice::from_ref(&active),
        &db.selector_contract()?,
        None,
    )?;
    let bounded = db.with_inspection_limits(inspection_limits())?;
    let selected = bounded.list_active_runs_for_progress()?;
    assert_eq!(selected.len(), 1);
    assert_eq!(selected[0].run_accession, active.run_accession);
    let all = db.list_runs()?;
    assert_eq!(all.len(), 2);
    assert_eq!(all[1].metadata["unused"].len(), 128 * 1024);
    assert_eq!(
        condition(&bounded.list_runs().unwrap_err()),
        Some(Condition::ResourceRefused)
    );
    let (snapshot, _) = CohortSnapshot::capture(&bounded)?;
    let scoped = db.analysis_publication_metadata_plan(&snapshot)?;
    assert!(db.publication_metadata_plan()?.memory_bytes > scoped.memory_bytes + 16 * 1024 * 1024);
    let matrix = db.custom_matrix_metadata_plan(&snapshot)?;
    assert!(matrix.memory_bytes < scoped.memory_bytes + 1024 * 1024);
    let identities = db
        .with_inspection_limits(matrix.limits)?
        .run_sample_identities()?;
    assert_eq!(identities[1].0, "OLD");
    assert_eq!(identities[1].1.id, "Archived donor");
    assert_eq!(identities[1].1.source, IdentitySource::Declared);
    let bounded = db.with_inspection_limits(scoped.limits)?;
    assert_eq!(snapshot.verify_catalog(&bounded)?.len(), 1);
    publish_cohort(
        &db,
        &[inactive],
        &db.selector_contract()?,
        Some(&head.cohort_id),
    )?;
    assert_eq!(
        condition(&snapshot.verify_catalog(&bounded).unwrap_err()),
        Some(Condition::InputChanged)
    );
    Ok(())
}

#[test]
fn progress_reads_keep_the_declared_sample_identity_under_a_small_budget() -> Result<()> {
    let (_root, db) = crate::test_support::temp_project()?;
    let mut active = run(&db, "ACTIVE", Some("RUN_SAMPLE"));
    active
        .metadata
        .insert("biological_sample_id".into(), "original donor".into());
    active
        .metadata
        .insert("notes".into(), "x".repeat(128 * 1024));
    publish_cohort(
        &db,
        std::slice::from_ref(&active),
        &db.selector_contract()?,
        None,
    )?;
    let bounded = db.with_inspection_limits(inspection_limits())?;
    assert_eq!(
        condition(&CohortSnapshot::capture(&bounded).unwrap_err()),
        Some(Condition::ResourceRefused)
    );
    let progress = bounded.list_active_runs_for_progress()?;
    assert_eq!(progress.len(), 1);
    assert_eq!(progress[0].state, active.state);
    assert_eq!(progress[0].metadata.len(), 1);
    assert_eq!(
        progress[0].metadata["biological_sample_id"],
        "original donor"
    );
    active
        .metadata
        .insert("biological_sample_id".into(), "changed donor".into());
    db.upsert_run(&active)?;
    assert_eq!(
        condition(&bounded.list_active_runs_for_progress().unwrap_err()),
        Some(Condition::InputChanged)
    );
    Ok(())
}

#[test]
fn queued_run_checks_its_identity_without_loading_peer_sources() -> Result<()> {
    let (_root, db) = crate::test_support::temp_project()?;
    let mut queued = run(&db, "QUEUED", Some("DONOR"));
    let mut peer = run(&db, "PEER", Some("PEER_DONOR"));
    peer.remote_files.push(crate::RemoteFile {
        url: format!("https://example.org/{}", "x".repeat(128 * 1024)),
        md5: None,
        bytes: None,
        kind: crate::RemoteFileKind::Fastq,
        basename: "reads.fastq.gz".into(),
        layout_change: None,
    });
    publish_cohort(&db, &[queued.clone(), peer], &db.selector_contract()?, None)?;
    let bounded = db.with_inspection_limits(inspection_limits())?;
    assert_eq!(
        condition(&bounded.list_active_runs_for_progress().unwrap_err()),
        Some(Condition::ResourceRefused)
    );
    assert!(bounded.run_is_active("QUEUED")?);
    assert!(!bounded.run_is_active("INACTIVE")?);
    queued.sample_accession = Some("NEW_DONOR".into());
    db.upsert_run(&queued)?;
    assert_eq!(
        condition(&bounded.run_is_active("QUEUED").unwrap_err()),
        Some(Condition::InputChanged)
    );
    Ok(())
}

#[test]
fn normalized_metadata_has_a_cumulative_budget_before_map_allocation() -> Result<()> {
    let (_root, db) = crate::test_support::temp_project()?;
    db.upsert_run(&run(&db, "RUN", None))?;
    let before = db.analysis_metadata_plan(true)?.memory_bytes;
    db.write(|connection| {
        for index in 0..80 {
            connection.execute("INSERT INTO run_metadata(project_id,run_accession,field_name,field_value,updated_at) VALUES(?1,'RUN',?2,?3,?4)",
                params![db.project_id(),format!("field-{index}"),"x".repeat(1024),now_rfc3339()])?;
        }
        Ok(())
    })?;
    assert!(db.analysis_metadata_plan(true)?.memory_bytes > before);
    let bounded = db.with_inspection_limits(inspection_limits())?;
    let error = bounded.selected_runs(["RUN"].into_iter()).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    assert_eq!(db.selected_runs(["RUN"].into_iter())?[0].metadata.len(), 80);
    Ok(())
}

#[test]
fn scoped_run_and_selector_collections_enforce_row_counts() -> Result<()> {
    let (_root, db) = crate::test_support::temp_project()?;
    db.upsert_runs(&[run(&db, "A", None), run(&db, "B", None)])?;
    let mut limits = inspection_limits();
    limits.max_catalog_rows = 1;
    let bounded = db.with_inspection_limits(limits)?;
    let error = bounded.list_runs().unwrap_err();
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    let error = bounded.run_sample_identities().unwrap_err();
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    db.add_input("A", InputType::Run)?;
    db.add_input("B", InputType::Run)?;
    let error = bounded.selector_contract().unwrap_err();
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    assert_eq!(db.list_runs()?.len(), 2);
    assert_eq!(db.selector_contract()?.inputs.len(), 2);
    Ok(())
}

#[test]
fn resolving_narrower_and_empty_cohorts_preserves_history_and_fences_old_analysis() -> Result<()> {
    let (dir, db) = crate::test_support::temp_project()?;
    let runs = vec![
        run(&db, "RUN1", Some("BIO1")),
        run(&db, "RUN2", Some("BIO2")),
    ];
    db.upsert_runs(&runs)?;
    let (legacy, _) = CohortSnapshot::capture(&db)?;
    let selectors = db.selector_contract()?;
    let first = publish_cohort(&db, &runs, &selectors, None)?;
    assert!(legacy.verify_catalog(&db).is_err());
    db.set_project_stage_state("normalize", ProjectStageState::Done, None)?;
    let (snapshot, _) = CohortSnapshot::capture(&db)?;
    let reopened = Database::open(dir.path())?;
    assert_eq!(reopened.list_active_runs_for_progress()?.len(), 2);
    let second =
        reopened.publish_resolved_cohort(&runs[..1], &selectors, Some(&first.cohort_id), |db| {
            let (frozen, selected) = CohortSnapshot::capture(db)?;
            assert_eq!(selected.len(), 1);
            assert_eq!(selected[0].run_accession, "RUN1");
            assert_eq!(frozen.verify_catalog(db)?.len(), 1);
            Ok(())
        })?;
    assert_eq!(db.list_active_runs_for_progress()?.len(), 1);
    assert_eq!(db.list_runs()?.len(), 2);
    assert_eq!(db.run_state("RUN2")?.unwrap(), RunState::QuantDone);
    assert_eq!(
        project_stage(&db, "normalize")?.state,
        ProjectStageState::Pending
    );
    assert!(snapshot.verify_catalog(&db).is_err());
    assert!(publish_cohort(&db, &runs, &selectors, Some(&first.cohort_id)).is_err());
    publish_cohort(&db, &[], &selectors, Some(&second.cohort_id))?;
    assert!(db.list_active_runs_for_progress()?.is_empty());
    assert_eq!(db.list_runs()?.len(), 2);
    Ok(())
}

#[test]
fn pending_selectors_foreign_members_and_corrupt_descriptors_fail_closed() -> Result<()> {
    let (_dir, db) = crate::test_support::temp_project()?;
    let runs = vec![run(&db, "RUN1", None)];
    let contract = db.selector_contract()?;
    let cohort = publish_cohort(&db, &runs, &contract, None)?;
    db.add_input("condition=treated", InputType::FilterInclude)?;
    assert!(db.list_active_runs_for_progress().is_err());
    assert!(publish_cohort(&db, &runs, &contract, Some(&cohort.cohort_id)).is_err());
    let current = db.selector_contract()?;
    let mut foreign = runs[0].clone();
    foreign.project_id = "other".into();
    assert!(publish_cohort(&db, &[foreign], &current, Some(&cohort.cohort_id)).is_err());
    assert!(
        publish_cohort(
            &db,
            &[runs[0].clone(), runs[0].clone()],
            &current,
            Some(&cohort.cohort_id)
        )
        .is_err()
    );
    assert_eq!(
        db.get_run_for_ingest("RUN1")?.unwrap().project_id,
        db.project_id()
    );
    publish_cohort(&db, &[], &current, Some(&cohort.cohort_id))?;
    db.write(|conn| {
        conn.execute("UPDATE cohorts SET descriptor_json = '{}'", [])?;
        Ok(())
    })?;
    assert!(db.list_active_runs_for_progress().is_err());
    Ok(())
}

#[test]
fn frozen_metadata_ignores_progress_but_detects_design_and_identity_changes() -> Result<()> {
    let (_dir, db) = crate::test_support::temp_project()?;
    let mut value = run(&db, "RUN1", Some("BIO1"));
    value.metadata.insert("condition".into(), "control".into());
    db.upsert_run(&value)?;
    let (original, _) = CohortSnapshot::capture(&db)?;
    db.set_run_state("RUN1", RunState::QuantDone, None)?;
    original.verify_catalog(&db)?;
    value.metadata.insert("condition".into(), "treated".into());
    db.upsert_run(&value)?;
    assert!(original.verify_catalog(&db).is_err());
    assert_eq!(
        original.digest()?,
        CohortSnapshot::capture(&db)?.0.digest()?
    );
    let (metadata_observed, _) = CohortSnapshot::capture(&db)?;
    value.remote_files.push(crate::RemoteFile {
        url: "http://example.invalid/new-source.fastq".into(),
        md5: None,
        bytes: None,
        kind: crate::RemoteFileKind::Fastq,
        basename: "RUN1.fastq".into(),
        layout_change: None,
    });
    db.upsert_run(&value)?;
    assert!(metadata_observed.verify_catalog(&db).is_err());
    assert_eq!(
        metadata_observed.digest()?,
        CohortSnapshot::capture(&db)?.0.digest()?
    );
    let cohort = publish_cohort(&db, &[value.clone()], &db.selector_contract()?, None)?;
    value.sample_accession = Some("BIO2".into());
    db.upsert_run(&value)?;
    assert!(db.list_active_runs_for_progress().is_err());
    assert_eq!(db.active_cohort()?.unwrap().cohort_id, cohort.cohort_id);
    Ok(())
}

#[test]
fn scientific_membership_ignores_equivalent_selectors_and_annotations_but_tracks_identity()
-> Result<()> {
    let (_temp, db) = crate::test_support::temp_project()?;
    let mut value = run(&db, "RUN1", Some("BIO1"));
    let first = publish_cohort(&db, &[value.clone()], &db.selector_contract()?, None)?;
    let (original, _) = CohortSnapshot::capture(&db)?;
    db.add_input("RUN1", InputType::Run)?;
    value
        .metadata
        .insert("notes".into(), "updated annotation".into());
    let second = publish_cohort(
        &db,
        &[value.clone()],
        &db.selector_contract()?,
        Some(&first.cohort_id),
    )?;
    assert_eq!(
        original.digest()?,
        CohortSnapshot::capture(&db)?.0.digest()?
    );
    assert!(original.verify_catalog(&db).is_err());
    value.sample_accession = Some("BIO2".into());
    publish_cohort(
        &db,
        &[value],
        &db.selector_contract()?,
        Some(&second.cohort_id),
    )?;
    assert_ne!(
        original.digest()?,
        CohortSnapshot::capture(&db)?.0.digest()?
    );
    Ok(())
}

#[test]
fn biological_identity_preserves_declared_accession_and_fallback_sources() -> Result<()> {
    let (_dir, db) = crate::test_support::temp_project()?;
    let a = run(&db, "RUN1", Some("sam1"));
    let mut b = run(&db, "RUN2", Some(" SAM1 "));
    assert_eq!(
        BiologicalSample::for_run(&a)?,
        BiologicalSample::for_run(&b)?
    );
    assert_eq!(BiologicalSample::for_run(&a)?.id, "SAM1");
    b.metadata
        .insert("biological_sample_id".into(), "independent".into());
    assert_eq!(BiologicalSample::for_run(&b)?.id, "independent");
    assert_eq!(
        BiologicalSample::for_run(&b)?.source,
        IdentitySource::Declared
    );
    b.metadata
        .insert("biological_sample_id".into(), String::new());
    assert!(BiologicalSample::for_run(&b).is_err());
    assert_eq!(
        BiologicalSample::for_run(&run(&db, "RUN3", None))?.source,
        IdentitySource::RunFallback
    );
    Ok(())
}

#[test]
fn an_accession_can_be_a_query_and_an_exclusion_without_silently_losing_intent() -> Result<()> {
    let (dir, db) = crate::test_support::temp_project()?;
    db.add_input("SAM1", InputType::Sample)?;
    db.add_input("SAM1", InputType::SampleInclude)?;
    db.add_input("SAM1", InputType::SampleExclude)?;
    db.add_input("SAM1", InputType::SampleExclude)?;
    assert_eq!(Database::open(dir.path())?.list_inputs()?.len(), 3);
    Ok(())
}

#[test]
fn cohort_publication_rolls_back_if_member_upsert_fails() -> Result<()> {
    let (_dir, db) = crate::test_support::temp_project()?;
    db.write(|conn| { conn.execute_batch("CREATE TRIGGER fail_second BEFORE INSERT ON runs WHEN NEW.run_accession = 'RUN2' BEGIN SELECT RAISE(ABORT, 'injected'); END;")?; Ok(()) })?;
    let contract = db.selector_contract()?;
    let runs = vec![run(&db, "RUN1", None), run(&db, "RUN2", None)];
    assert!(publish_cohort(&db, &runs, &contract, None).is_err());
    assert!(db.list_runs()?.is_empty());
    assert!(db.active_cohort()?.is_none());
    Ok(())
}

#[test]
fn equivalent_resolutions_reuse_semantics_but_fence_superseded_producers() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let mut config = ProjectConfig::default();
    let db = Database::create(dir.path(), &config)?;
    let runs = vec![run(&db, "RUN1", None)];
    let contract = db.selector_contract()?;
    let first = publish_cohort(&db, &runs, &contract, None)?;
    let (snapshot, _) = CohortSnapshot::capture(&db)?;
    publish_cohort(&db, &runs, &contract, Some(&first.cohort_id))?;
    assert_eq!(
        snapshot.digest()?,
        CohortSnapshot::capture(&db)?.0.digest()?
    );
    assert!(snapshot.verify_catalog(&db).is_err());
    config.resolver.merge_strategy = MetadataMergeStrategy::PreferRemote;
    assert!(db.verify_cohort_config(&config).is_err());
    assert!(snapshot.verify_config(&config).is_err());
    db.set_project_config(&config)?;
    assert!(db.list_active_runs_for_progress().is_err());
    Ok(())
}

#[test]
fn selector_change_during_a_live_fit_rolls_back_the_analysis_publication() -> Result<()> {
    use crate::{
        ArtifactKind,
        generations::{Generation, OutputGroup},
        jobs::{JobLease, JobOutcome},
        test_support::write_artifact,
    };
    let (dir, db) = crate::test_support::temp_project()?;
    db.upsert_run(&run(&db, "RUN1", None))?;
    let mut lease =
        JobLease::try_acquire(&db, crate::jobs::JobStage::Normalize, None, &[])?.unwrap();
    let owned = lease.database();
    let (snapshot, _) = CohortSnapshot::capture(&owned)?;
    owned.set_job_request(&snapshot.digest()?)?;
    let mut generation = Generation::begin(&owned, OutputGroup::De)?;
    let file = generation.head().payload_path.join("counts.tsv");
    let record = write_artifact(&db, ArtifactKind::Counts, &file, None, "old cohort counts")?;
    generation.seal(&[file], &snapshot.digest()?)?;
    // Membership intent may change while a fit holds the analysis resource.
    Database::open(dir.path())?.add_input("new selection", InputType::FilterInclude)?;
    assert!(
        generation
            .commit(&[record], |db| snapshot.verify_catalog(db))
            .is_err()
    );
    assert!(
        db.generation_head(OutputGroup::De, db.project_id())?
            .is_none()
    );
    assert!(db.list_artifacts()?.is_empty());
    lease.finish(JobOutcome::Failed, Some("selection changed"))?;
    Ok(())
}
