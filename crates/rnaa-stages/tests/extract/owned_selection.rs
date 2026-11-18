use super::*;
use rnaa_stages::extract::{EXTRACTION_SOURCE_STAGE, select_source_owned};

fn select(f: &Fixture) -> Result<Option<GenerationHead>> {
    let state = f.db.get_run("RUN1")?.unwrap().state;
    let lease = JobLease::try_acquire(
        &f.db,
        rnaa_core::jobs::JobStage::ExtractSource,
        Some("RUN1"),
        &[state],
    )?
    .unwrap();
    let owned = lease.database();
    assert!(Generation::begin(&owned, OutputGroup::Extract, "extract").is_err());
    assert!(Generation::begin(&owned, OutputGroup::Extract, EXTRACTION_SOURCE_STAGE).is_err());
    select_source_owned(lease, &f.paths, &f.config, &f.run, &f.archive, &f.options)
}

#[test]
fn source_selection_binds_archive_aliases_without_execution_or_ready_state_changes() -> Result<()> {
    let mut f = Fixture::new(SINGLE, LibraryLayout::Single)?;
    let original = f.extract()?;
    f.publish_archive(SINGLE, "alias.sra")?;
    f.options.max_cpu_threads = 1;
    f.options.max_output_bytes = 1;
    f.options.child_memory_bytes = 1;
    f.options.max_line_bytes = 1;
    f.options.timeout = Duration::from_millis(1);
    f.options.guardian = Some(child::GuardianLaunch {
        executable: f.paths.root.join("must-not-launch"),
        arguments: vec![],
    });
    assert_eq!(select(&f)?.as_ref(), Some(&original));
    assert_eq!(f.db.get_run("RUN1")?.unwrap().state, RunState::Downloaded);
    assert_eq!(
        f.db.latest_run_job("RUN1")?.unwrap().stage,
        EXTRACTION_SOURCE_STAGE
    );
    let binding =
        f.db.generation_input_binding(OutputGroup::Extract, "RUN1")?
            .unwrap();
    assert_eq!(binding.inputs, vec![f.archive.clone()]);
    f.db.verify_input_binding(&binding)?;
    Ok(())
}

#[test]
fn a_source_cache_miss_preserves_progress_head_and_binding() -> Result<()> {
    let mut f = Fixture::new(SINGLE, LibraryLayout::Single)?;
    let original = f.extract()?;
    f.publish_archive(b"different archive bytes", "different.sra")?;
    f.db.set_run_state("RUN1", RunState::QuantDone, None)?;
    assert!(select(&f)?.is_none());
    assert_eq!(f.db.get_run("RUN1")?.unwrap().state, RunState::QuantDone);
    assert_eq!(
        f.db.generation_head(OutputGroup::Extract, "RUN1")?.as_ref(),
        Some(&original)
    );
    assert!(
        f.db.generation_input_binding(OutputGroup::Extract, "RUN1")?
            .is_none()
    );
    Ok(())
}

#[test]
fn missing_or_corrupt_reads_without_pruning_proof_cannot_supply_source_evidence() -> Result<()> {
    for missing in [false, true] {
        let mut f = Fixture::new(PAIRED, LibraryLayout::Paired)?;
        let head = f.extract()?;
        let read =
            f.db.generation_output_artifacts(&head)?
                .into_iter()
                .find(|file| file.kind == "FASTQ_R1")
                .unwrap();
        if missing {
            fs::remove_file(&read.path)?;
        } else {
            fs::write(&read.path, b"corrupt read payload")?;
        }
        f.publish_archive(PAIRED, "alias.sra")?;
        assert!(select(&f)?.is_none());
        assert_eq!(f.db.get_run("RUN1")?.unwrap().state, RunState::Downloaded);
        assert_eq!(
            f.db.generation_head(OutputGroup::Extract, "RUN1")?.as_ref(),
            Some(&head)
        );
        assert!(
            f.db.generation_input_binding(OutputGroup::Extract, "RUN1")?
                .is_none()
        );
    }
    Ok(())
}

#[test]
fn source_selection_authority_does_not_allow_unbound_generation_reattachment() -> Result<()> {
    let f = Fixture::new(SINGLE, LibraryLayout::Single)?;
    let head = f.extract()?;
    let lease = JobLease::try_acquire(
        &f.db,
        rnaa_core::jobs::JobStage::ExtractSource,
        Some("RUN1"),
        &[RunState::Verified],
    )?
    .unwrap();
    let db = lease.database();
    db.set_job_request(&head.request_sha256)?;
    let reuse = db
        .prepare_generation_reuse(&head)?
        .context("verified extraction")?;
    let error = db.reattach_generation(reuse, |_| Ok(())).unwrap_err();
    assert!(
        error
            .to_string()
            .contains("owning attempt's scope and request"),
        "{error:#}"
    );
    assert_eq!(
        f.db.generation_head(OutputGroup::Extract, "RUN1")?.as_ref(),
        Some(&head)
    );
    Ok(())
}
