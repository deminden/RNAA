use super::*;
use rnaa_ingest::extract::{ReadDemand, extract_owned};
use rnaa_storage::jobs::JobStage;

fn selection_lease(f: &Fixture, state: RunState) -> Result<JobLease> {
    JobLease::try_acquire(&f.db, JobStage::ExtractSource, Some("RUN1"), &[state])?
        .context("expected source selection lease")
}

fn select(f: &Fixture) -> Result<Option<GenerationHead>> {
    let lease = selection_lease(f, f.db.run_state("RUN1")?.unwrap())?;
    let owned = lease.database();
    assert!(Generation::begin(&owned, OutputGroup::Extract).is_err());
    extract_owned(
        lease,
        &f.paths,
        &f.config,
        &f.run,
        &f.archive,
        &f.options,
        ReadDemand::Evidence,
    )
}

#[track_caller]
fn assert_cache_miss(f: &Fixture, head: &GenerationHead, state: RunState) -> Result<()> {
    assert!(select(f)?.is_none());
    assert_eq!(f.db.run_state("RUN1")?.unwrap(), state);
    assert_eq!(f.head()?.as_ref(), Some(head));
    assert!(
        f.db.generation_input_binding(OutputGroup::Extract, "RUN1")?
            .is_none()
    );
    Ok(())
}

#[test]
fn source_selection_binds_archive_aliases_without_execution_or_ready_state_changes() -> Result<()> {
    if !isolated_extraction_case(
        "owned::selection::source_selection_binds_archive_aliases_without_execution_or_ready_state_changes",
    )? {
        return Ok(());
    }
    let (mut f, original) = Fixture::extracted(SINGLE, LibraryLayout::Single)?;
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
    assert_eq!(f.db.run_state("RUN1")?.unwrap(), RunState::ExtractPending);
    assert_eq!(
        f.db.latest_run_job("RUN1")?.unwrap().stage,
        JobStage::ExtractSource
    );
    f.assert_current_archive_binding()
}

#[test]
fn a_source_cache_miss_preserves_progress_head_and_binding() -> Result<()> {
    if !isolated_extraction_case(
        "owned::selection::a_source_cache_miss_preserves_progress_head_and_binding",
    )? {
        return Ok(());
    }
    let (mut f, original) = Fixture::extracted(SINGLE, LibraryLayout::Single)?;
    f.publish_archive(b"different archive bytes", "different.sra")?;
    f.db.set_run_state("RUN1", RunState::QuantDone, None)?;
    assert_cache_miss(&f, &original, RunState::QuantDone)
}

#[test]
fn missing_or_corrupt_reads_without_pruning_proof_cannot_supply_source_evidence() -> Result<()> {
    use std::os::unix::fs::PermissionsExt;

    if !isolated_extraction_case(
        "owned::selection::missing_or_corrupt_reads_without_pruning_proof_cannot_supply_source_evidence",
    )? {
        return Ok(());
    }
    for missing in [false, true] {
        let (mut f, head) = Fixture::extracted(PAIRED, LibraryLayout::Paired)?;
        let read =
            f.db.generation_output_artifacts(&head)?
                .into_iter()
                .find(|file| file.kind == "FASTQ_R1")
                .unwrap();
        if missing {
            fs::remove_file(&read.path)?;
        } else {
            let sealed = fs::metadata(&read.path)?.permissions();
            fs::set_permissions(
                &read.path,
                fs::Permissions::from_mode(sealed.mode() | 0o200),
            )?;
            fs::write(&read.path, b"corrupt read payload")?;
            fs::set_permissions(&read.path, sealed)?;
        }
        f.publish_archive(PAIRED, "alias.sra")?;
        assert_cache_miss(&f, &head, RunState::ExtractPending)?;
    }
    Ok(())
}

#[test]
fn source_selection_authority_does_not_allow_unbound_generation_reattachment() -> Result<()> {
    if !isolated_extraction_case(
        "owned::selection::source_selection_authority_does_not_allow_unbound_generation_reattachment",
    )? {
        return Ok(());
    }
    let (f, head) = Fixture::extracted(SINGLE, LibraryLayout::Single)?;
    let lease = selection_lease(&f, RunState::Verified)?;
    let db = lease.database();
    db.set_job_request(&head.request_sha256)?;
    let reuse = db
        .prepare_generation_reuse(&head, &rnaa_storage::Fence::never())?
        .context("verified extraction")?;
    let error = db
        .reattach_generation(reuse, &rnaa_storage::Fence::never(), |_| Ok(()))
        .unwrap_err();
    assert_eq!(
        condition(&error),
        Some(Condition::InvalidInput),
        "{error:#}"
    );
    assert_eq!(f.head()?.as_ref(), Some(&head));
    Ok(())
}
