use super::*;
use crate::generations::gc::tests::options;
mod crashes;
#[cfg(any(target_os = "linux", target_os = "macos"))]
mod handoff;
use crate::{
    ProjectConfig,
    generations::{
        Generation, GenerationHead, OutputGroup,
        tests::{fixture_lease, setup},
    },
    jobs::{JobLease, JobOutcome, JobStage},
};

fn abandoned(db: &Database, sealed: bool) -> Result<GenerationHead> {
    let request = "a".repeat(64);
    let mut lease = fixture_lease(db, JobStage::Deseq2, None, &[], &request)?;
    let owned = lease.database();
    let mut generation = Generation::begin(&owned, OutputGroup::De)?;
    let path = generation.head().payload_path.join("partial.tsv");
    fs::write(&path, "diagnostic data")?;
    fs::create_dir(generation.head().payload_path.join("empty"))?;
    if sealed {
        generation.seal(&[path], &request)?;
    }
    let head = generation.head().clone();
    drop(generation);
    lease.finish(
        JobOutcome::Failed,
        Some("failed after producing diagnostic files"),
    )?;
    drop(lease);
    Ok(head)
}
fn entry<'a>(
    report: &'a UnpublishedCleanupReport,
    head: &GenerationHead,
) -> &'a UnpublishedCleanupEntry {
    report
        .entries
        .iter()
        .find(|entry| entry.generation_id == head.generation_id)
        .unwrap_or_else(|| {
            panic!(
                "missing generation {} in cleanup report: {}",
                head.generation_id,
                serde_json::to_string(report).unwrap()
            )
        })
}
fn collect_when_idle(db: &Database, opts: GenerationGcOptions) -> Result<UnpublishedCleanupReport> {
    crate::test_support::retry_while_busy(
        || db.unpublished_generation_gc(opts),
        |report| report.busy,
    )
}
#[test]
fn preview_trash_restore_and_explicit_expiry_preserve_unpublished_identity() -> Result<()> {
    let (root, db) = setup()?;
    let unfinished = abandoned(&db, true)?;
    let alias = root.path().join("diagnostic-hardlink");
    fs::hard_link(unfinished.payload_path.join("partial.tsv"), &alias)?;
    let seal = fs::read(unfinished.payload_path.parent().unwrap().join("seal.json"))?;
    let before = GenerationRow::unpublished(&db)?;
    let preview = collect_when_idle(&db, options(false))?;
    assert_eq!(entry(&preview, &unfinished).action, "trash");
    assert!(Receipt::all(&db)?.is_empty());
    assert!(unfinished.payload_path.exists());
    let applied = collect_when_idle(&db, options(true))?;
    assert!(applied.errors.is_empty(), "{:?}", applied.errors);
    assert_eq!(entry(&applied, &unfinished).state, "TRASHED");
    assert!(!unfinished.payload_path.exists());
    assert_eq!(GenerationRow::unpublished(&db)?, before);
    assert!(db.generation_heads()?.is_empty());
    let mut purge = options(true);
    purge.purge_expired = true;
    purge.trash_days = 0;
    assert_eq!(
        entry(&collect_when_idle(&db, purge)?, &unfinished).state,
        "TRASHED",
        "later options cannot shorten the recorded window"
    );
    let payload =
        tree::container(&db, &unfinished.generation_id, true, false)?.join("payload/partial.tsv");
    let original = fs::read(&payload)?;
    let mut changed = original.clone();
    changed[0] ^= 1;
    crate::generations::tests::make_payload_writable(&payload)?;
    fs::write(&payload, changed)?;
    assert!(
        db.restore_unpublished_generation(&unfinished.generation_id)
            .is_err()
    );
    assert!(payload.exists());
    fs::write(payload, original)?;
    db.restore_unpublished_generation(&unfinished.generation_id)?;
    assert!(unfinished.payload_path.join("empty").is_dir());
    assert_eq!(
        fs::read(unfinished.payload_path.parent().unwrap().join("seal.json"))?,
        seal
    );
    assert_eq!(GenerationRow::unpublished(&db)?, before);
    assert!(db.generation_heads()?.is_empty());
    assert!(
        db.committed_generation_head(&unfinished.generation_id)?
            .is_none()
    );
    let again = collect_when_idle(&db, purge)?;
    assert_eq!(
        entry(&again, &unfinished).state,
        "TRASHED",
        "new zero-window trash must survive its first invocation"
    );
    let usage = db.storage_usage(None, true)?;
    let json = serde_json::to_value(usage)?;
    assert!(json.to_string().contains("unpublished_trash"));
    assert_eq!(
        entry(&collect_when_idle(&db, purge)?, &unfinished).state,
        "PURGED"
    );
    assert!(
        db.restore_unpublished_generation(&unfinished.generation_id)
            .is_err()
    );
    assert!(
        !root
            .path()
            .join("trash/unpublished")
            .join(&unfinished.generation_id)
            .exists()
    );
    assert!(db.generation_heads()?.is_empty());
    assert_eq!(fs::read(alias)?, b"diagnostic data");
    Ok(())
}
#[test]
fn pins_live_attempts_config_sources_and_unknown_directories_are_preserved() -> Result<()> {
    let (root, db) = setup()?;
    let head = abandoned(&db, false)?;
    let pin = crate::generations::GenerationStorePin::acquire(db.path(), &crate::Fence::never())?;
    assert!(db.unpublished_generation_gc(options(true))?.busy);
    drop(pin);
    let mut job = JobLease::try_acquire(&db, crate::jobs::JobStage::Normalize, None, &[])?.unwrap();
    assert!(db.unpublished_generation_gc(options(true))?.busy);
    job.finish(JobOutcome::Succeeded, None)?;
    drop(job);
    db.write(|conn| {
        conn.execute(
            "UPDATE job_attempts SET state='RUNNING' WHERE attempt_id=?1",
            [&head.attempt_id],
        )?;
        Ok(())
    })?;
    assert_eq!(
        entry(&collect_when_idle(&db, options(true))?, &head).action,
        "held_invalid"
    );
    db.write(|conn| {
        conn.execute(
            "UPDATE job_attempts SET state='FAILED' WHERE attempt_id=?1",
            [&head.attempt_id],
        )?;
        Ok(())
    })?;
    let config = root.path().join("rnaa.toml");
    fs::write(
        &config,
        format!(
            "[refs]\ncustom_cdna = {:?}\n",
            head.payload_path.join("partial.tsv").display().to_string()
        ),
    )?;
    assert_eq!(
        entry(&collect_when_idle(&db, options(true))?, &head).action,
        "held_referenced"
    );
    // A colon is legal in a Unix filename. An absolute local path must not
    // become an ignored URL just because a later component contains "://".
    #[cfg(unix)]
    {
        fs::write(
            &config,
            format!(
                "[refs]\ncustom_cdna = {:?}\n",
                format!("{}/colon://source.fa", head.payload_path.display())
            ),
        )?;
        assert_eq!(
            entry(&collect_when_idle(&db, options(true))?, &head).action,
            "held_referenced"
        );
    }
    fs::remove_file(config)?;
    let orphan = root
        .path()
        .join(".rnaa_generations")
        .join(uuid::Uuid::new_v4().to_string());
    fs::create_dir(&orphan)?;
    fs::write(orphan.join("unknown"), "unowned")?;
    let report = collect_when_idle(&db, options(true))?;
    assert_eq!(entry(&report, &head).state, "TRASHED");
    assert!(
        report
            .entries
            .iter()
            .any(|entry| entry.path == fs::canonicalize(&orphan).unwrap()
                && entry.action == "held_unindexed")
    );
    assert!(orphan.join("unknown").exists());
    Ok(())
}
#[cfg(unix)]
#[test]
fn aliases_hold_unpublished_data_and_unrelated_registrations_do_not() -> Result<()> {
    let (root, db) = setup()?;
    let head = abandoned(&db, false)?;
    let alias = root.path().join("source-alias");
    std::os::unix::fs::symlink(head.payload_path.join("partial.tsv"), &alias)?;
    let mut config = ProjectConfig::default();
    config.refs.custom_cdna = alias.display().to_string();
    db.set_project_config(&config)?;
    assert_eq!(
        entry(&collect_when_idle(&db, options(true))?, &head).action,
        "held_referenced"
    );
    db.set_project_config(&ProjectConfig::default())?;
    let other = root.path().join("other");
    let reads = "@read\nACGT\n+\nIIII\n";
    fs::write(&other, reads)?;
    let witness = crate::ManifestArtifact::snapshot("FASTQ_SINGLE", &other)?;
    db.write(|conn| db.insert_retained_input(conn, "RUN1", &"0".repeat(64), &witness))?;
    assert_eq!(
        entry(&collect_when_idle(&db, options(true))?, &head).reasons,
        ["unresolved_retained_inputs"]
    );
    db.write(|conn| Ok(conn.execute("DELETE FROM retained_inputs", [])?))?;
    db.record_artifact(&crate::ArtifactRecord::local(
        db.project_id(),
        Some("RUN1"),
        crate::ArtifactKind::FastqSingle,
        witness,
    ))?;
    let inside = head.payload_path.join("escape");
    std::os::unix::fs::symlink(&other, &inside)?;
    assert_eq!(
        entry(&collect_when_idle(&db, options(true))?, &head).action,
        "held_invalid"
    );
    assert!(other.exists());
    assert!(head.payload_path.exists());
    assert!(Receipt::all(&db)?.is_empty());
    fs::remove_file(inside)?;
    assert_eq!(
        entry(&collect_when_idle(&db, options(true))?, &head).state,
        "TRASHED"
    );
    assert_eq!(fs::read_to_string(other)?, reads);
    Ok(())
}
#[test]
fn changed_trash_or_catalog_and_transaction_failure_do_not_authorize_deletion() -> Result<()> {
    let (_root, db) = setup()?;
    let first = abandoned(&db, false)?;
    let second = abandoned(&db, true)?;
    db.write(|conn|{conn.execute_batch("CREATE TRIGGER reject_unpublished BEFORE INSERT ON unpublished_generation_trash BEGIN SELECT RAISE(ABORT,'injected'); END;")?;Ok(())})?;
    assert!(collect_when_idle(&db, options(true)).is_err());
    assert!(Receipt::all(&db)?.is_empty());
    assert!(first.payload_path.exists());
    assert!(second.payload_path.exists());
    db.write(|conn| {
        conn.execute_batch("DROP TRIGGER reject_unpublished;")?;
        Ok(())
    })?;
    let mut opts = options(true);
    opts.trash_days = 0;
    collect_when_idle(&db, opts)?;
    let path = tree::container(&db, &first.generation_id, true, false)?.join("payload/partial.tsv");
    fs::write(&path, "changed")?;
    opts.purge_expired = true;
    let report = collect_when_idle(&db, opts)?;
    assert_eq!(entry(&report, &first).action, "held_invalid");
    assert!(path.exists());
    assert_eq!(entry(&report, &second).state, "PURGED");
    assert!(
        db.restore_unpublished_generation(&first.generation_id)
            .is_err()
    );
    db.write(|conn| {
        conn.execute(
            "UPDATE artifact_generations SET subject='altered' WHERE generation_id=?1",
            [&first.generation_id],
        )?;
        Ok(())
    })?;
    assert!(collect_when_idle(&db, opts).is_err());
    assert!(path.exists());
    Ok(())
}

#[test]
fn purge_refuses_noncanonical_unpublished_inventory() -> Result<()> {
    let (_root, db) = setup()?;
    let head = abandoned(&db, false)?;
    collect_when_idle(&db, options(true))?;
    let mut descriptor = Receipt::all(&db)?
        .remove(&head.generation_id)
        .unwrap()
        .descriptor;
    descriptor.tree.reverse();
    let encoded = serde_json::to_string(&descriptor)?;
    fs::write(
        catalog::witness_path(&db, &descriptor.operation_id, false)?,
        &encoded,
    )?;
    db.write(|conn| {
        conn.execute(
            "UPDATE unpublished_generation_trash SET state='PURGING',descriptor_json=?1,
                    descriptor_sha256=?2 WHERE generation_id=?3",
            params![encoded, digest(&encoded), head.generation_id],
        )?;
        Ok(())
    })?;
    let error = collect_when_idle(&db, options(true))
        .err()
        .context("unsorted receipt accepted")?;
    assert!(error.to_string().contains("invalid relative inventory"));
    let trash = tree::container(&db, &head.generation_id, true, false)?;
    assert_eq!(
        fs::read(trash.join("payload/partial.tsv"))?,
        b"diagnostic data"
    );
    Ok(())
}

#[test]
fn newly_configured_sources_hold_existing_trash_and_restore_keeps_diagnostic_data() -> Result<()> {
    // Parallel crash tests can briefly inherit an unrelated maintenance lock
    // between fork and exec. Keep this single-project restore scenario isolated
    // so its immediate restore is not racing those deliberately spawned children.
    if rnaa_runtime::test_wait::ran_in_own_process(
        module_path!(),
        "newly_configured_sources_hold_existing_trash_and_restore_keeps_diagnostic_data",
    )? {
        return Ok(());
    }
    let (_root, db) = setup()?;
    let head = abandoned(&db, false)?;
    let mut opts = options(true);
    opts.trash_days = 0;
    db.unpublished_generation_gc(opts)?;
    let path = tree::container(&db, &head.generation_id, true, false)?.join("payload/partial.tsv");
    let mut config = ProjectConfig::default();
    config.refs.custom_cdna = path.display().to_string();
    db.set_project_config(&config)?;
    opts.purge_expired = true;
    let report = db.unpublished_generation_gc(opts)?;
    assert_eq!(
        entry(&report, &head).action,
        "held_trash_window_or_reference"
    );
    assert!(path.exists());
    db.restore_unpublished_generation(&head.generation_id)?;
    assert!(head.payload_path.join("partial.tsv").exists());
    assert!(Receipt::all(&db)?.is_empty());
    Ok(())
}
