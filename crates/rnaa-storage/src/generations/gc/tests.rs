use super::*;
use crate::test_support::write_artifact;
use crate::{
    ArtifactKind, ProjectPaths,
    generations::{
        GenerationHead, OutputGroup,
        tests::{
            assert_selected, counts_input as input, maintenance_fixture,
            publish_counts_fixture as publish, replace_catalog_inventory, setup,
        },
    },
    jobs::{JobLease, JobOutcome},
};
use rnaa_runtime::test_wait::{park_ready, spawn_logged};

pub(super) fn options(apply: bool) -> GenerationGcOptions {
    GenerationGcOptions {
        apply,
        purge_expired: false,
        trash_days: 7,
    }
}
fn entry<'a>(report: &'a GenerationGcReport, head: &GenerationHead) -> &'a GenerationGcEntry {
    assert!(!report.busy, "cleanup returned busy instead of a report");
    report
        .entries
        .iter()
        .find(|row| row.generation_id == head.generation_id)
        .unwrap_or_else(|| {
            panic!(
                "cleanup report omitted generation {}: {}",
                head.generation_id,
                serde_json::to_string(&report.entries).unwrap_or_default()
            )
        })
}

fn collect_when_idle(db: &Database, opts: GenerationGcOptions) -> Result<GenerationGcReport> {
    crate::test_support::retry_while_busy(|| db.generation_gc(opts), |report| report.busy)
}

#[test]
fn current_heads_and_transitive_producers_survive_while_unreachable_history_is_reversible()
-> Result<()> {
    let (root, db) = setup()?;
    let first = publish(&db, "first", &[])?;
    let second = publish(&db, "second", &[input(&first)?])?;
    let current = publish(&db, "current", &[input(&second)?])?;
    let report = collect_when_idle(&db, options(false))?;
    assert!(
        report
            .entries
            .iter()
            .all(|row| row.action == "held_reachable")
    );
    let independent = publish(&db, "new independent current", &[])?;
    let seal = fs::read(first.payload_path.parent().unwrap().join("seal.json"))?;
    let report = collect_when_idle(&db, options(false))?;
    assert_eq!(entry(&report, &first).action, "trash");
    assert!(first.payload_path.exists());
    assert!(Retirement::all(&db)?.is_empty());
    let report = collect_when_idle(&db, options(true))?;
    assert!(report.errors.is_empty(), "{:?}", report.errors);
    assert_eq!(entry(&report, &independent).action, "held_reachable");
    assert_eq!(entry(&report, &first).state, "TRASHED");
    assert!(!first.payload_path.exists());
    assert!(db.verify_generation_head(&independent)?);
    let paths = ProjectPaths::new(root.path());
    assert!(first.paths(&paths).is_err());
    db.atomic(|db| {
        let select = |id| {
            db.write(|conn| {
                conn.execute(
                    "UPDATE generation_heads SET generation_id=?1 WHERE output_group='de'",
                    [id],
                )?;
                Ok(())
            })
        };
        select(&first.generation_id)?;
        assert_eq!(
            crate::error::condition(&paths.with_generation_heads(db).unwrap_err()),
            Some(Condition::InputChanged)
        );
        select(&independent.generation_id)
    })?;
    assert!(
        db.prepare_generation_reuse(&first, &crate::Fence::never())?
            .is_none()
    );
    assert_eq!(
        db.committed_generation_history(OutputGroup::De, db.project_id())?,
        vec![independent.clone()]
    );
    db.generation_restore(&current.generation_id)?;
    for head in [&first, &second, &current] {
        assert!(db.verify_generation_head(head)?);
    }
    assert_eq!(
        fs::read(first.payload_path.parent().unwrap().join("seal.json"))?,
        seal
    );
    assert_selected(&db, OutputGroup::De, db.project_id(), &independent)?;
    Ok(())
}
#[test]
fn snapshots_and_workers_block_collection_and_keeps_retain_history() -> Result<()> {
    let (root, db) = setup()?;
    let first = publish(&db, "old", &[])?;
    let _current = publish(&db, "current", &[])?;
    let snapshot = first.paths(&ProjectPaths::new(root.path()))?;
    assert!(db.generation_gc(options(true))?.busy);
    let cloned = snapshot.clone();
    drop(snapshot);
    assert!(db.generation_gc(options(true))?.busy);
    drop(cloned);
    let prepared = db
        .prepare_generation_reuse(&first, &crate::Fence::never())?
        .unwrap();
    assert!(db.generation_gc(options(true))?.busy);
    drop(prepared);
    let mut job = JobLease::try_acquire(&db, crate::jobs::JobStage::Normalize, None, &[])?.unwrap();
    assert!(db.generation_gc(options(true))?.busy);
    job.finish(JobOutcome::Succeeded, None)?;
    drop(job);
    db.generation_keep(&first.generation_id, Some("publication"))?;
    assert_eq!(
        entry(&collect_when_idle(&db, options(true))?, &first).action,
        "held_reachable"
    );
    db.generation_keep(&first.generation_id, None)?;
    assert_eq!(
        entry(&collect_when_idle(&db, options(true))?, &first).state,
        "TRASHED"
    );
    Ok(())
}
#[test]
fn purge_uses_recorded_deadline_and_keeps_required_trash_dependencies() -> Result<()> {
    let (_root, db) = setup()?;
    let first = publish(&db, "producer", &[])?;
    let consumer = publish(&db, "consumer", &[input(&first)?])?;
    publish(&db, "current", &[])?;
    collect_when_idle(&db, options(true))?;
    let mut purge = options(true);
    purge.purge_expired = true;
    purge.trash_days = 0;
    assert!(
        collect_when_idle(&db, purge)?
            .entries
            .iter()
            .all(|row| row.action != "purge")
    );
    db.write(|conn|{conn.execute("UPDATE generation_retirements SET trashed_at_ms=0,purge_after_ms=1 WHERE generation_id=?1",[&first.generation_id])?;Ok(())})?;
    assert_ne!(
        entry(&collect_when_idle(&db, purge)?, &first).action,
        "purge"
    );
    db.write(|conn|{conn.execute("UPDATE generation_retirements SET trashed_at_ms=0,purge_after_ms=1 WHERE generation_id=?1",[&consumer.generation_id])?;Ok(())})?;
    let report = collect_when_idle(&db, purge)?;
    assert_eq!(entry(&report, &first).state, "PURGED");
    assert_eq!(entry(&report, &consumer).state, "PURGED");
    assert!(db.generation_restore(&consumer.generation_id).is_err());
    assert!(
        db.committed_generation_head(&first.generation_id)?
            .is_some(),
        "metadata remains an inspectable tombstone"
    );
    Ok(())
}
#[test]
fn corrupted_unreachable_payloads_keep_their_dependencies_and_are_not_deleted() -> Result<()> {
    let (_root, db) = setup()?;
    let first = publish(&db, "producer", &[])?;
    let broken = publish(&db, "broken consumer", &[input(&first)?])?;
    publish(&db, "current", &[])?;
    let corrupted = broken.payload_path.join("counts.tsv");
    crate::generations::tests::make_payload_writable(&corrupted)?;
    fs::write(&corrupted, "corrupted")?;
    let report = collect_when_idle(&db, options(true))?;
    assert!(!report.errors.is_empty());
    assert_eq!(entry(&report, &broken).action, "held_invalid");
    assert_eq!(entry(&report, &first).action, "held_reachable");
    assert!(first.payload_path.exists());
    assert!(broken.payload_path.exists());
    Ok(())
}

#[test]
fn retirement_preserves_the_seal_bytes_verified_during_observation() -> Result<()> {
    let (_root, db) = setup()?;
    let old = publish(&db, "unreachable", &[])?;
    publish(&db, "current", &[])?;
    let (_lock, db) = maintenance_fixture(&db)?;
    let graph = Graph::capture(&db, |_| Ok(()))?;
    let id = &old.generation_id;
    let seal_path = old.payload_path.parent().unwrap().join("seal.json");
    let original = fs::read(&seal_path)?;
    let observed = BTreeMap::from([(id.clone(), db.observe_live_generation(&graph, id)?)]);
    // A different serialization of the same seal must not replace the observed bytes.
    let mut modified = original.clone();
    modified.push(b'\n');
    super::super::tests::make_payload_writable(&seal_path)?;
    fs::write(&seal_path, modified)?;
    let rows = db.mark_generation_trash(&graph, std::slice::from_ref(id), &observed, 7)?;
    let error = db.finish_generation_trash(&graph, &rows[0]).unwrap_err();
    assert_eq!(
        crate::error::condition(&error),
        Some(crate::error::Condition::InputChanged)
    );
    assert!(old.payload_path.join("counts.tsv").is_file());
    assert_eq!(Retirement::all(&db)?[id].seal_sha256, digest(&original));

    fs::write(&seal_path, original)?;
    let payload = old.payload_path.join("counts.tsv");
    let original = fs::read(&payload)?;
    let mut changed = original.clone();
    changed[0] ^= 1;
    super::super::tests::make_payload_writable(&payload)?;
    fs::write(&payload, changed)?;
    assert!(db.recover_retirements().is_err());
    assert!(payload.exists());
    assert_eq!(Retirement::all(&db)?[id].state, "TRASHING");
    fs::remove_file(&payload)?;
    let error = db.recover_retirements().unwrap_err();
    assert_eq!(
        crate::error::condition(&error),
        Some(Condition::InputChanged)
    );
    assert_eq!(Retirement::all(&db)?[id].state, "TRASHING");
    fs::write(&payload, original)?;
    let extra = old.payload_path.join("unrecorded");
    fs::write(&extra, b"preserve")?;
    let error = db.recover_retirements().unwrap_err();
    assert_eq!(
        crate::error::condition(&error),
        Some(Condition::InputChanged)
    );
    assert_eq!(fs::read(&extra)?, b"preserve");
    assert_eq!(Retirement::all(&db)?[id].state, "TRASHING");
    fs::remove_file(extra)?;
    db.recover_retirements()?;
    assert_eq!(Retirement::all(&db)?[id].state, "TRASHED");
    assert!(!old.payload_path.exists());
    Ok(())
}

#[test]
fn pre_epoch_lineage_and_broken_catalog_indexes_never_authorize_collection() -> Result<()> {
    let (_root, db) = setup()?;
    let old = publish(&db, "legacy", &[])?;
    let current = publish(&db, "current", &[input(&old)?])?;
    let rejects = |scenario: &str| -> Result<()> {
        let error = collect_when_idle(&db, options(true))
            .err()
            .with_context(|| format!("cleanup accepted {scenario}"))?;
        assert_eq!(
            crate::error::condition(&error),
            Some(Condition::InputChanged)
        );
        assert!(old.payload_path.exists());
        assert!(Retirement::all(&db)?.is_empty());
        Ok(())
    };
    db.write(|conn| {
        conn.execute(
            "UPDATE generation_heads SET subject='wrong project' WHERE generation_id=?1",
            [&current.generation_id],
        )?;
        Ok(())
    })?;
    rejects("an inconsistent selected head")?;
    db.write(|conn| {
        conn.execute(
            "UPDATE generation_heads SET subject=?1 WHERE generation_id=?2",
            params![current.subject, current.generation_id],
        )?;
        Ok(())
    })?;
    let mut consumer = db.committed_seal(&current.generation_id)?.unwrap();
    let fingerprint = consumer.dependencies[0].producer_seal_sha256.clone();
    for (digest, altered) in [("0".repeat(64), true), (fingerprint, false)] {
        consumer.dependencies[0]
            .producer_seal_sha256
            .clone_from(&digest);
        replace_catalog_inventory(&db, &current, &serde_json::to_string(&consumer)?)?;
        db.write(|conn| {
            conn.execute(
                "UPDATE generation_dependencies SET producer_seal_sha256=?1 WHERE consumer_generation_id=?2",
                params![digest, current.generation_id],
            )?;
            Ok(())
        })?;
        if altered {
            rejects("a mismatched producer seal digest with a consistent dependency index")?;
        }
    }
    let mut seal = db.committed_seal(&old.generation_id)?.unwrap();
    let original = serde_json::to_string(&seal)?;
    seal.lineage_version = 0;
    replace_catalog_inventory(&db, &old, &serde_json::to_string(&seal)?)?;
    crate::util::write_json_pretty(&old.payload_path.parent().unwrap().join("seal.json"), &seal)?;
    rejects("an unsupported lineage version")?;
    fs::write(
        old.payload_path.parent().unwrap().join("seal.json"),
        &original,
    )?;
    db.write(|conn| {
        conn.execute(
            "UPDATE artifact_generations SET inventory_json=?1 WHERE generation_id=?2",
            params![original, old.generation_id],
        )?;
        conn.execute(
            "UPDATE generation_files SET sha256=?1 WHERE generation_id=?2",
            params!["0".repeat(64), old.generation_id],
        )?;
        Ok(())
    })?;
    let reader =
        crate::generations::GenerationStorePin::acquire(db.path(), &crate::Fence::never())?;
    assert!(db.generation_gc(options(true))?.busy);
    drop(reader);
    rejects("a mismatched payload index")
}

#[test]
#[cfg(unix)]
fn retargeted_recorded_source_alias_protects_current_data_without_rewriting_history() -> Result<()>
{
    let (root, db) = setup()?;
    let external = tempfile::tempdir()?;
    let source = external.path().join("source");
    fs::write(&source, "original external data")?;
    let old = publish(&db, "older managed data", &[])?;
    let alias = root.path().join("source-alias");
    std::os::unix::fs::symlink(&source, &alias)?;
    let snapshot = ManifestArtifact::snapshot("SOURCE", &alias)?;
    let current = publish(&db, "current result", &[snapshot])?;
    let before = db.generation_lineage(&current)?;
    assert!(before.dependencies.is_empty());
    fs::remove_file(&alias)?;
    std::os::unix::fs::symlink(old.payload_path.join("counts.tsv"), &alias)?;
    let report = collect_when_idle(&db, options(true))?;
    assert_eq!(entry(&report, &old).action, "held_reachable");
    assert!(old.payload_path.exists());
    assert_eq!(db.generation_lineage(&current)?, before);
    Ok(())
}

#[cfg(unix)]
#[test]
fn active_aliases_keep_their_generation_and_dangling_aliases_cannot_reactivate_trash() -> Result<()>
{
    let (root, db) = setup()?;
    let old = publish(&db, "old", &[])?;
    publish(&db, "current", &[])?;
    let alias = root.path().join("view");
    std::os::unix::fs::symlink(&old.payload_path, &alias)?;
    let record = ArtifactRecord::local(
        db.project_id(),
        None,
        ArtifactKind::Counts,
        input(&old)?.at_path(&alias.join("counts.tsv")),
    );
    db.record_artifact(&record)?;
    assert_eq!(
        entry(&collect_when_idle(&db, options(true))?, &old).action,
        "held_reachable"
    );
    db.delete_artifact(&record.path)?;
    assert_eq!(
        entry(&collect_when_idle(&db, options(true))?, &old).state,
        "TRASHED"
    );
    assert!(db.record_artifact(&record).is_err());
    let new_path = root.path().join("other-counts.tsv");
    let new_record = write_artifact(&db, ArtifactKind::Counts, &new_path, None, b"other counts")?;
    let registered = db.list_artifacts()?;
    assert!(db.record_artifacts([&new_record, &record]).is_err());
    assert_eq!(db.list_artifacts()?, registered);
    assert!(!old.payload_path.exists());
    db.generation_restore(&old.generation_id)?;
    db.record_artifact(&record)?;
    assert_eq!(
        entry(&collect_when_idle(&db, options(true))?, &old).action,
        "held_reachable"
    );
    Ok(())
}

#[test]
fn maintenance_crash_worker() -> Result<()> {
    let Ok(root) = std::env::var("RNAA_GENERATION_GC_TEST_ROOT") else {
        return Ok(());
    };
    let root = Path::new(&root);
    let db = Database::open(root)?;
    let phase = std::env::var("RNAA_GENERATION_GC_TEST_PHASE")?;
    let id = std::env::var("RNAA_GENERATION_GC_TEST_ID")?;
    if phase == "reader" {
        let _reader = super::super::GenerationStorePin::acquire(db.path(), &crate::Fence::never())?;
        return park_ready(&phase);
    }
    let (_lock, db) = maintenance_fixture(&db)?;
    let graph = Graph::capture(&db, |_| Ok(()))?;
    if phase.starts_with("trash") {
        let observed = BTreeMap::from([(id.clone(), db.observe_live_generation(&graph, &id)?)]);
        let rows = db.mark_generation_trash(&graph, std::slice::from_ref(&id), &observed, 7)?;
        if phase == "trash_moved" {
            db.move_generation(&graph, &rows[0], false)?;
        }
    } else if phase == "restore_moved" {
        db.write(|conn| {
            conn.execute(
                "UPDATE generation_retirements SET state='RESTORING' WHERE generation_id=?1",
                [&id],
            )?;
            Ok(())
        })?;
        let graph = Graph::capture(&db, |_| Ok(()))?;
        db.move_generation(&graph, &graph.retired[&id], true)?;
    } else if phase == "purge_partial" {
        db.mark_generation_transition(&graph, &[&graph.retired[&id]], "PURGING")?;
        fs::remove_file(
            db.generation_container(&id, true, false)?
                .join("payload/counts.tsv"),
        )?;
    } else {
        bail!("unknown cleanup crash phase");
    }
    park_ready(&phase)
}

#[test]
fn killed_readers_and_collectors_resume_durable_move_restore_and_partial_purge_intents()
-> Result<()> {
    for phase in [
        "reader",
        "trash",
        "trash_moved",
        "restore_moved",
        "purge_partial",
    ] {
        let (root, db) = setup()?;
        // Keep one payload file present after the interrupted purge removes
        // counts.tsv. The resumed verifier must check the surviving witness.
        let fixture = super::super::tests::preparing_counts(
            &db,
            "old",
            &["counts.tsv", "normalized.tsv"],
            false,
        )?;
        let (old, _) =
            super::super::tests::commit_fixture(fixture, &[], &"a".repeat(64), |_| Ok(()))?;
        let current = publish(&db, "current", &[])?;
        if matches!(phase, "restore_moved" | "purge_partial") {
            let mut opts = options(true);
            opts.trash_days = 0;
            let report = collect_when_idle(&db, opts)?;
            assert_eq!(entry(&report, &old).state, "TRASHED");
        }
        let (mut child, reached) = spawn_logged(
            root.path(),
            "generations::gc::tests::maintenance_crash_worker",
            |command| {
                command
                    .env("RNAA_GENERATION_GC_TEST_ROOT", root.path())
                    .env("RNAA_GENERATION_GC_TEST_PHASE", phase)
                    .env("RNAA_GENERATION_GC_TEST_ID", &old.generation_id);
            },
        )?;
        assert_eq!(reached, phase);
        assert!(db.generation_gc(options(false))?.busy);
        assert_eq!(db.generation_storage_status()?["busy"], true);
        child.terminate()?;
        assert_eq!(db.generation_storage_status()?["busy"], false);
        if phase == "trash" {
            assert!(old.payload_path.is_dir());
            assert!(!db.verify_generation_head(&old)?);
            assert!(
                db.verified_generation_outputs(&old, &crate::Fence::never())?
                    .is_none()
            );
        }
        if phase == "purge_partial" {
            let original = &Retirement::all(&db)?[&old.generation_id].payload_inventory_json;
            let mut files: Vec<ManifestArtifact> = serde_json::from_str(original)?;
            files.swap(0, 1);
            let set_inventory = |json: &str| {
                db.write(|conn| {
                    conn.execute(
                        "UPDATE generation_retirements SET payload_inventory_json=?1 WHERE generation_id=?2",
                        params![json, old.generation_id],
                    )?;
                    Ok(())
                })
            };
            set_inventory(&serde_json::to_string(&files)?)?;
            assert!(db.generation_gc(options(true)).is_err());
            let survivor = db
                .generation_container(&old.generation_id, true, false)?
                .join("payload/normalized.tsv");
            assert!(survivor.is_file());
            set_inventory(original)?;
        }
        if phase == "restore_moved" {
            db.generation_restore(&old.generation_id)?;
            assert!(db.verify_generation_head(&old)?);
        } else {
            let report = collect_when_idle(&db, options(true))?;
            assert!(report.errors.is_empty(), "{:?}", report.errors);
            assert_eq!(
                entry(&report, &old).state,
                if phase == "purge_partial" {
                    "PURGED"
                } else {
                    "TRASHED"
                }
            );
        }
        assert!(db.verify_generation_head(&current)?);
    }
    Ok(())
}
