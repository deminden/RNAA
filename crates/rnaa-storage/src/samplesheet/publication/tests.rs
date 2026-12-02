use super::*;
use crate::test_support::run_record;
use crate::{ProjectConfig, RunState, error::condition};
use anyhow::bail;
use std::collections::BTreeMap;

fn run(db: &Database, condition: &str) -> RunRecord {
    RunRecord {
        study_accession: "STUDY1".into(),
        sample_accession: Some("BIO1".into()),
        metadata: BTreeMap::from([("condition".into(), condition.into())]),
        ..run_record(db, "RUN1", RunState::Resolved)
    }
}
fn setup() -> Result<(tempfile::TempDir, ProjectPaths, Database, ColumnMap)> {
    let temp = tempfile::tempdir()?;
    let paths = ProjectPaths::new(temp.path());
    paths.ensure_layout()?;
    let db = Database::create(temp.path(), &ProjectConfig::default())?;
    let map =
        super::super::load_or_init_column_map(&paths.column_map_path(), &["condition".into()])?;
    Ok((temp, paths, db, map))
}
fn prepare(
    db: &Database,
    paths: &ProjectPaths,
    map: &ColumnMap,
    condition: &str,
    policy: ConflictPolicy,
) -> Result<PreparedPublication> {
    PreparedPublication::prepare(db, paths, &[run(db, condition)], &[], map, policy, &[])
}

fn commit(prepared: &PreparedPublication, db: &Database, paths: &ProjectPaths) -> Result<()> {
    prepared.verify_sources(paths)?;
    prepared.publication().verify()?;
    prepared.commit_catalog_preverified(db)
}

fn publish(
    db: &Database,
    paths: &ProjectPaths,
    map: &ColumnMap,
    condition: &str,
    policy: ConflictPolicy,
) -> Result<PreparedPublication> {
    let revision = prepare(db, paths, map, condition, policy)?;
    commit(&revision, db, paths)?;
    recover_view(db, paths, ConflictPolicy::Fail, &db.job_fence())?;
    Ok(revision)
}

fn replace(path: &Path, old: &str, new: &str) -> Result<()> {
    let bytes = fs::read_to_string(path)?;
    assert!(bytes.contains(old));
    fs::write(path, bytes.replace(old, new))?;
    Ok(())
}

fn rows(path: impl AsRef<Path>) -> Result<Vec<BTreeMap<String, String>>> {
    Ok(csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(path)?
        .deserialize()
        .collect::<csv::Result<_>>()?)
}

fn row(path: impl AsRef<Path>) -> Result<BTreeMap<String, String>> {
    let [row] = rows(path)?.try_into().expect("one sample");
    Ok(row)
}

#[track_caller]
fn assert_failure<T>(result: Result<T>, expected: Condition) {
    let error = result.err().expect("metadata operation should fail");
    assert_eq!(condition(&error), Some(expected), "{error:#}");
}

#[test]
fn edits_survive_refresh_conflicts_preserve_heads_and_explicit_policy_resolves() -> Result<()> {
    let (_temp, paths, db, map) = setup()?;
    let first = publish(&db, &paths, &map, "control", ConflictPolicy::Fail)?;
    replace(&paths.samplesheet_path(), "control", "edited")?;
    publish(&db, &paths, &map, "control", ConflictPolicy::Fail)?;
    assert_eq!(row(paths.samplesheet_path())?["condition"], "edited");
    let id = db.metadata_publication()?.unwrap().publication_id;
    assert_failure(
        prepare(&db, &paths, &map, "source-update", ConflictPolicy::Fail),
        Condition::InputChanged,
    );
    assert_eq!(db.metadata_publication()?.unwrap().publication_id, id);
    assert_eq!(row(paths.samplesheet_path())?["condition"], "edited");
    let chosen = prepare(
        &db,
        &paths,
        &map,
        "source-update",
        ConflictPolicy::KeepLocal,
    )?;
    commit(&chosen, &db, &paths)?;
    recover_view(&db, &paths, ConflictPolicy::Fail, &db.job_fence())?;
    assert_eq!(row(paths.samplesheet_path())?["condition"], "edited");
    first.publication.verify()?;
    assert_eq!(row(&first.publication.merged.path)?["condition"], "control");
    publish(&db, &paths, &map, "next-update", ConflictPolicy::UseSource)?;
    assert_eq!(row(paths.samplesheet_path())?["condition"], "next-update");
    Ok(())
}

#[test]
fn cancellation_at_view_replacement_preserves_the_installed_view_and_allows_recovery() -> Result<()>
{
    let (_temp, paths, db, map) = setup()?;
    publish(&db, &paths, &map, "control", ConflictPolicy::Fail)?;
    let path = paths.samplesheet_path();
    let old = fs::read(&path)?;

    let pending = prepare(&db, &paths, &map, "updated", ConflictPolicy::Fail)?;
    commit(&pending, &db, &paths)?;
    let parent = path.parent().context("samplesheet has no parent")?;
    let entries = fs::read_dir(parent)?.count();
    let probe = || {
        if fs::read_dir(parent)?.count() != entries {
            return Err(Condition::Cancelled.into());
        }
        Ok(())
    };
    let fence = Fence::new(&probe);
    assert_failure(
        recover_view(&db, &paths, ConflictPolicy::Fail, &fence),
        Condition::Cancelled,
    );
    assert_eq!(fs::read(&path)?, old);
    assert_eq!(fs::read_dir(parent)?.count(), entries);
    assert_eq!(db.metadata_publication()?, Some(pending.publication));

    recover_view(&db, &paths, ConflictPolicy::Fail, &db.job_fence())?;
    assert_eq!(row(&path)?["condition"], "updated");
    Ok(())
}

#[test]
fn recovery_authenticates_the_view_after_staging_begins() -> Result<()> {
    let (_temp, paths, db, map) = setup()?;
    publish(&db, &paths, &map, "control", ConflictPolicy::Fail)?;
    let path = paths.samplesheet_path();
    let installed = fs::read(&path)?;
    let pending = prepare(&db, &paths, &map, "updated", ConflictPolicy::Fail)?;
    commit(&pending, &db, &paths)?;
    let merged = Path::new(&pending.publication.merged.path);
    let parent = path.parent().context("samplesheet has no parent")?;
    let entries = fs::read_dir(parent)?.count();
    use std::sync::atomic::{AtomicBool, Ordering::Relaxed};
    let changed = AtomicBool::new(false);
    let probe = || {
        if !changed.load(Relaxed) && fs::read_dir(parent)?.count() > entries {
            replace(merged, "updated", "changed")?;
            changed.store(true, Relaxed);
        }
        Ok(())
    };
    assert_failure(
        recover_view(
            &db,
            &paths,
            ConflictPolicy::Fail,
            &Fence::unthrottled(&probe),
        ),
        Condition::InputChanged,
    );
    assert!(changed.load(Relaxed));
    assert_eq!(fs::read(path)?, installed);
    assert_eq!(db.metadata_publication()?, Some(pending.publication));
    Ok(())
}

#[test]
fn source_changes_stale_candidates_and_transaction_failures_cannot_publish() -> Result<()> {
    let (_temp, paths, db, map) = setup()?;
    let first = prepare(&db, &paths, &map, "control", ConflictPolicy::Fail)?;
    let (_other, _, other, _) = setup()?;
    assert_failure(
        first.commit_catalog_preverified(&other),
        Condition::InvalidInput,
    );
    assert!(other.metadata_publication()?.is_none());
    fs::write(
        paths.samplesheet_path(),
        "run_accession\tcondition\nRUN1\tedited\n",
    )?;
    assert_failure(commit(&first, &db, &paths), Condition::InputChanged);
    assert!(db.metadata_publication()?.is_none());
    let second = prepare(&db, &paths, &map, "control", ConflictPolicy::Fail)?;
    let failed: Result<()> = db.atomic(|db| {
        commit(&second, db, &paths)?;
        bail!("injected failure after metadata publication");
    });
    assert!(failed.is_err());
    assert!(db.metadata_publication()?.is_none());
    assert_eq!(row(paths.samplesheet_path())?["condition"], "edited");
    Ok(())
}

#[test]
fn committed_views_recover_and_preserve_later_nonconflicting_edits() -> Result<()> {
    let (_temp, paths, db, map) = setup()?;
    let first = prepare(&db, &paths, &map, "control", ConflictPolicy::Fail)?;
    commit(&first, &db, &paths)?;
    assert!(!paths.samplesheet_path().exists());
    recover_view(&db, &paths, ConflictPolicy::Fail, &db.job_fence())?;
    let mut record = run(&db, "updated");
    record.metadata.insert("donor".into(), "D1".into());
    let pending =
        PreparedPublication::prepare(&db, &paths, &[record], &[], &map, ConflictPolicy::Fail, &[])?;
    commit(&pending, &db, &paths)?;
    // A later editor adds an unrelated field before recovery.
    let text = fs::read_to_string(paths.samplesheet_path())?;
    let lines = text
        .lines()
        .enumerate()
        .map(|(i, line)| format!("{line}\t{}\n", if i == 0 { "notes" } else { "kept" }))
        .collect::<String>();
    fs::write(paths.samplesheet_path(), lines)?;
    recover_view(&db, &paths, ConflictPolicy::Fail, &db.job_fence())?;
    let recovered = row(paths.samplesheet_path())?;
    assert_eq!(recovered["condition"], "updated");
    assert_eq!(recovered["notes"], "kept");
    assert_eq!(recovered["donor"], "D1");
    // Crash after installing bytes but before recording installed_id.
    db.write(|conn| {
        conn.execute("UPDATE metadata_heads SET installed_id = NULL", [])?;
        Ok(())
    })?;
    recover_view(&db, &paths, ConflictPolicy::Fail, &db.job_fence())?;
    assert_eq!(row(paths.samplesheet_path())?, recovered);
    Ok(())
}

#[test]
fn identity_edits_and_corrupt_witnesses_fail_without_overwriting_views() -> Result<()> {
    let (_temp, paths, db, map) = setup()?;
    let first = publish(&db, &paths, &map, "control", ConflictPolicy::Fail)?;
    replace(&paths.samplesheet_path(), "BIO1", "BIO2")?;
    assert_failure(
        prepare(&db, &paths, &map, "control", ConflictPolicy::KeepLocal),
        Condition::InvalidInput,
    );
    replace(&paths.samplesheet_path(), "BIO2", "BIO1")?;
    fs::write(&first.publication.generated.path, b"corrupt")?;
    assert_failure(
        prepare(&db, &paths, &map, "control", ConflictPolicy::Fail),
        Condition::InputChanged,
    );
    assert_eq!(row(paths.samplesheet_path())?["condition"], "control");
    Ok(())
}

#[test]
fn narrowing_to_empty_and_reincluding_runs_preserves_their_deliberate_edits() -> Result<()> {
    let (_temp, paths, db, map) = setup()?;
    publish(&db, &paths, &map, "control", ConflictPolicy::Fail)?;
    let edited = "edited\tfirst\nsecond";
    replace(
        &paths.samplesheet_path(),
        "control",
        &format!("\"{edited}\""),
    )?;
    let empty =
        PreparedPublication::prepare(&db, &paths, &[], &[], &map, ConflictPolicy::Fail, &[])?;
    commit(&empty, &db, &paths)?;
    recover_view(&db, &paths, ConflictPolicy::Fail, &db.job_fence())?;
    assert!(rows(paths.samplesheet_path())?.is_empty());
    publish(&db, &paths, &map, "control", ConflictPolicy::Fail)?;
    assert_eq!(row(paths.samplesheet_path())?["condition"], edited);
    fs::remove_file(paths.samplesheet_path())?;
    recover_view(&db, &paths, ConflictPolicy::Fail, &db.job_fence())?;
    assert_eq!(row(paths.samplesheet_path())?["condition"], edited);
    Ok(())
}

#[test]
fn pending_conflicting_edits_are_not_overwritten_and_superseded_candidates_cannot_commit()
-> Result<()> {
    let (_temp, paths, db, map) = setup()?;
    let first = prepare(&db, &paths, &map, "control", ConflictPolicy::Fail)?;
    let superseded = prepare(&db, &paths, &map, "control", ConflictPolicy::Fail)?;
    commit(&first, &db, &paths)?;
    assert_failure(commit(&superseded, &db, &paths), Condition::InputChanged);
    recover_view(&db, &paths, ConflictPolicy::Fail, &db.job_fence())?;
    let pending = prepare(&db, &paths, &map, "source-update", ConflictPolicy::Fail)?;
    commit(&pending, &db, &paths)?;
    replace(&paths.samplesheet_path(), "control", "later-edit")?;
    let view = fs::read(paths.samplesheet_path())?;
    assert_failure(
        recover_view(&db, &paths, ConflictPolicy::Fail, &db.job_fence()),
        Condition::InputChanged,
    );
    assert_eq!(fs::read(paths.samplesheet_path())?, view);
    recover_view(&db, &paths, ConflictPolicy::KeepLocal, &db.job_fence())?;
    assert_eq!(fs::read(paths.samplesheet_path())?, view);
    Ok(())
}

#[test]
fn override_witnesses_remain_valid_after_original_sources_change() -> Result<()> {
    let (_temp, paths, db, map) = setup()?;
    let original = paths.overrides_dir.join("source.tsv");
    fs::write(&original, "run_accession\tcondition\nRUN1\tcontrol\n")?;
    let observed = ManifestArtifact::snapshot("METADATA_OVERRIDE", &original)?;
    let first = PreparedPublication::prepare(
        &db,
        &paths,
        &[run(&db, "control")],
        &[],
        &map,
        ConflictPolicy::Fail,
        &[observed],
    )?;
    commit(&first, &db, &paths)?;
    recover_view(&db, &paths, ConflictPolicy::Fail, &db.job_fence())?;
    fs::write(&original, "run_accession\tcondition\nRUN1\tedited\n")?;
    first.publication.verify()?;
    assert_failure(first.verify_sources(&paths), Condition::InputChanged);
    let frozen = &first.publication.sources[1];
    assert_eq!(row(&frozen.path)?["condition"], "control");
    fs::write(&frozen.path, b"corrupt")?;
    assert_failure(first.publication.verify(), Condition::InputChanged);
    Ok(())
}

#[test]
fn metadata_head_event_and_success_roll_back_together_and_stale_owners_cannot_publish() -> Result<()>
{
    use crate::jobs::{JobLease, JobOutcome};
    let (_temp, paths, db, map) = setup()?;
    let candidate = prepare(&db, &paths, &map, "control", ConflictPolicy::Fail)?;
    let mut lease =
        JobLease::try_acquire(&db, crate::jobs::JobStage::Metadata, None, &[])?.unwrap();
    let owned = lease.database();
    let failed: Result<()> = owned.atomic(|db| {
        candidate.commit_catalog_preverified(db)?;
        db.complete_owned_job(JobOutcome::Succeeded, None)?;
        bail!("injected catalog failure after head/event/success");
    });
    assert!(failed.is_err());
    assert!(db.metadata_publication()?.is_none());
    assert_eq!(db.list_job_attempts(10)?[0].state, "RUNNING");
    let published_events = || {
        db.read(|conn| Ok(conn.query_row("SELECT COUNT(*) FROM events WHERE stage = 'metadata' AND message = 'published metadata revision'", [], |row| row.get::<_, i64>(0))?))
    };
    assert_eq!(published_events()?, 0);
    assert!(!paths.samplesheet_path().exists());
    owned.atomic(|db| {
        candidate.commit_catalog_preverified(db)?;
        db.complete_owned_job(JobOutcome::Succeeded, None)
    })?;
    assert_eq!(db.list_job_attempts(10)?[0].state, "SUCCEEDED");
    assert_eq!(published_events()?, 1);
    assert_eq!(
        db.metadata_publication()?.unwrap().publication_id,
        candidate.publication.publication_id
    );
    assert_failure(
        candidate.commit_catalog_preverified(&owned),
        Condition::InputChanged,
    );
    recover_view(&db, &paths, ConflictPolicy::Fail, &db.job_fence())?;
    let later = prepare(&db, &paths, &map, "treated", ConflictPolicy::Fail)?;
    assert_failure(
        later.commit_catalog_preverified(&owned),
        Condition::Cancelled,
    );
    assert_eq!(
        db.metadata_publication()?.unwrap().publication_id,
        candidate.publication.publication_id
    );
    lease.finish(JobOutcome::Succeeded, None)?;
    Ok(())
}
