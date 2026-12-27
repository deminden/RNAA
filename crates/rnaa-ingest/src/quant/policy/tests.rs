use super::*;
use rnaa_storage::{
    ArtifactKind, ArtifactRecord, LibraryLayout, ManifestArtifact, ProjectPaths, RemoteFile,
    RemoteFileKind, RunState,
    error::condition,
    generations::{Generation, OutputGroup},
    jobs::{JobLease, JobOutcome},
};
use std::fs;

fn setup() -> Result<(tempfile::TempDir, Database, ProjectConfig, RunRecord)> {
    let temp = tempfile::tempdir()?;
    let config = ProjectConfig::default();
    config.save(&temp.path().join("rnaa.toml"))?;
    let db = Database::create(temp.path(), &config)?;
    let run = crate::test_support::run_record(
        db.project_id(),
        "RUN1",
        LibraryLayout::Single,
        RunState::Verified,
    );
    db.upsert_run(&run)?;
    Ok((temp, db, config, run))
}

#[test]
fn preprocessing_size_policy_checks_catalog_and_disk_with_cli_overrides() -> Result<()> {
    let (temp, db, baseline, run) = setup()?;
    let mut effective = baseline.clone();
    effective.quant.preprocess_max_input_mb += 17;
    assert!(
        InputPolicy::Preprocess
            .verify_catalog(&db, &run, &effective)
            .is_err()
    );
    db.set_project_config(&effective)?;
    let db = db.with_config_file_baseline(&baseline);
    let fence = &Fence::never();
    InputPolicy::Preprocess.verify_current(&db, &run, &effective, fence)?;
    effective.save(&temp.path().join("rnaa.toml"))?;
    let error = InputPolicy::Preprocess
        .verify_current(&db, &run, &effective, fence)
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    InputPolicy::InspectCounts.verify_current(&db, &run, &effective, fence)?;
    Ok(())
}

#[test]
fn setting_observations_ignore_execution_but_detect_source_layout_and_active_policy_changes()
-> Result<()> {
    let (temp, db, expected, run) = setup()?;
    let mut current = expected.clone();
    current.quant.threads += 1;
    current.quant.worker_budget = 1;
    current.quant.preprocess_threads += 1;
    current.quant.qc_gate.min_pass_rate = Some(0.9); // Inactive preprocessing policy.
    db.set_project_config(&current)?;
    current.save(&temp.path().join("rnaa.toml"))?;
    InputPolicy::Quantify.verify_current(&db, &run, &expected, &Fence::never())?;
    let reject_catalog = || {
        let error = InputPolicy::Quantify
            .verify_catalog(&db, &run, &expected)
            .unwrap_err();
        assert_eq!(condition(&error), Some(Condition::InputChanged));
    };
    current.quant.single_fragment_length += 10.0;
    db.set_project_config(&current)?;
    reject_catalog();
    db.set_project_config(&expected)?;
    current = expected.clone();
    current.quant.preprocess = true;
    db.set_project_config(&current)?;
    reject_catalog();
    db.set_project_config(&expected)?;
    current.save(&temp.path().join("rnaa.toml"))?;
    let error = InputPolicy::Quantify
        .verify_current(&db, &run, &expected, &Fence::never())
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    let mut changed = run.clone();
    changed.library_layout = LibraryLayout::Paired;
    db.upsert_run(&changed)?;
    reject_catalog();
    current = expected.clone();
    current.quant.single_fragment_length = 900.0;
    db.set_project_config(&current)?;
    InputPolicy::Quantify.verify_catalog(&db, &changed, &expected)?;
    db.set_project_config(&expected)?;
    changed = run.clone();
    changed.remote_files = vec![RemoteFile {
        url: "http://example.invalid/new.fastq".into(),
        md5: None,
        bytes: None,
        kind: RemoteFileKind::Fastq,
        basename: "RUN1.fastq".into(),
        layout_change: None,
    }];
    db.upsert_run(&changed)?;
    reject_catalog();
    Ok(())
}

#[test]
fn changed_settings_cannot_commit_a_sealed_old_count_request() -> Result<()> {
    let (temp, db, config, run) = setup()?;
    let prepare = |value: &str| -> Result<(JobLease, Generation, Vec<ArtifactRecord>)> {
        let lease = JobLease::try_acquire(
            &db,
            rnaa_storage::jobs::JobStage::Quant,
            Some("RUN1"),
            &[RunState::Verified, RunState::QuantDone],
        )?
        .unwrap();
        let owned = lease.database();
        owned.set_job_request(&"a".repeat(64))?;
        let generation = Generation::begin(&owned, OutputGroup::Quant)?;
        let paths = generation.paths(&ProjectPaths::new(temp.path())).unwrap();
        let path = paths.quant_run_dir("RUN1").join("abundance.h5");
        fs::create_dir_all(path.parent().unwrap())?;
        fs::write(&path, value)?;
        let input = ManifestArtifact::snapshot("ABUNDANCE_H5", &path)?;
        let record = ArtifactRecord::local(
            db.project_id(),
            Some("RUN1"),
            ArtifactKind::QuantAbundanceH5,
            input,
        );
        Ok((lease, generation, vec![record]))
    };
    let (mut first_lease, mut first, records) = prepare("old complete counts")?;
    let paths = records
        .iter()
        .map(|r| std::path::PathBuf::from(&r.path))
        .collect::<Vec<_>>();
    first.seal(&paths, &"a".repeat(64))?;
    first.commit(&records, |db| {
        db.set_run_state("RUN1", RunState::QuantDone, None)
    })?;
    let previous = first.head().clone();
    first_lease.finish(JobOutcome::Succeeded, None)?;
    drop(first_lease);
    let (mut lease, mut replacement, records) = prepare("new incomplete setting observation")?;
    replacement.seal(
        &records
            .iter()
            .map(|r| std::path::PathBuf::from(&r.path))
            .collect::<Vec<_>>(),
        &"a".repeat(64),
    )?;
    let mut changed = config.clone();
    changed.quant.single_fragment_length += 10.0;
    db.set_project_config(&changed)?;
    let error = replacement
        .commit(&records, |db| {
            InputPolicy::Quantify.verify_catalog(db, &run, &config)
        })
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    assert_eq!(
        db.generation_head(OutputGroup::Quant, "RUN1")?.unwrap(),
        previous
    );
    assert!(db.verify_generation_head(&previous)?);
    assert_eq!(
        fs::read_to_string(paths.first().unwrap())?,
        "old complete counts"
    );
    drop(replacement);
    lease.finish(JobOutcome::Failed, None)?;
    Ok(())
}

#[test]
fn admitted_current_settings_reload_refuses_config_growth_even_without_scientific_changes()
-> Result<()> {
    let (temp, db, config, run) = setup()?;
    let path = temp.path().join("rnaa.toml");
    let plan = db.publication_metadata_plan()?.with_config_file(&path)?;
    let bounded = db.with_inspection_limits(plan.limits)?;
    InputPolicy::Quantify.verify_current(&bounded, &run, &config, &Fence::never())?;
    let mut text = fs::read_to_string(&path)?;
    text.push_str("\n# operational comment added after admission\n");
    fs::write(&path, text)?;
    InputPolicy::Quantify.verify_current(&db, &run, &config, &Fence::never())?;
    assert!(
        InputPolicy::Quantify
            .verify_current(&bounded, &run, &config, &Fence::never())
            .is_err()
    );
    Ok(())
}
