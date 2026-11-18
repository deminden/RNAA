use super::*;

#[test]
fn migrated_input_views_keep_owners_until_verified_file_purge() -> Result<()> {
    use crate::shared_store::{GcOptions, SharedStore};
    let (root, db, producer, counts) = setup()?;
    let store_root = root.path().join("global");
    let resources = crate::resources::ResourceConfig {
        pool_root: root.path().join("pool").display().to_string(),
        cpu_threads: 1,
        memory_mb: 512,
        disk_headroom_mb: 0,
        wait_seconds: 2,
    };
    let original = db.generation_output_artifacts(&producer)?;
    let original_data = original
        .iter()
        .map(|f| Ok((f.path.clone(), fs::read(&f.path)?)))
        .collect::<Result<Vec<_>>>()?;
    let migrated = db.migrate_retained_views(
        &store_root,
        std::slice::from_ref(&producer.generation_id),
        true,
        &resources,
        &|| Ok(()),
    )?;
    assert_eq!(migrated.report().entries.len(), 2);
    drop(migrated);
    let store = SharedStore::open(&store_root)?;
    let collect = || {
        store.gc(GcOptions {
            apply: true,
            purge_expired: true,
            trash_days: 0,
        })
    };
    assert_eq!(store.status()?.iter().map(|b| b.owners).sum::<u64>(), 2);
    let trashed = cleanup_when_idle(
        &db,
        FileCleanupOptions {
            trash_days: 0,
            ..options(true)
        },
    )?;
    assert!(trashed.errors.is_empty(), "{:?}", trashed.errors);
    assert_eq!(
        trashed
            .entries
            .iter()
            .filter(|e| e.state == "TRASHED")
            .count(),
        2
    );
    assert!(collect()?.errors.is_empty());
    assert_eq!(store.status()?.iter().map(|b| b.owners).sum::<u64>(), 2);
    let skipped = db.migrate_retained_views(
        &store_root,
        std::slice::from_ref(&producer.generation_id),
        true,
        &resources,
        &|| Ok(()),
    )?;
    assert!(skipped.report().entries.is_empty());
    assert_eq!(skipped.report().skipped_files.len(), 2);
    assert!(
        skipped
            .report()
            .skipped_files
            .values()
            .all(|r| r.contains("restore"))
    );
    drop(skipped);
    let id = trashed
        .entries
        .iter()
        .find_map(|e| e.trash_id.as_deref())
        .unwrap();
    db.restore_file_trash(id)?;
    assert!(db.verify_generation_head(&producer)?);
    assert!(db.verify_generation_head(&counts)?);
    assert_eq!(db.generation_output_artifacts(&producer)?, original);
    assert!(collect()?.errors.is_empty());
    assert_eq!(store.status()?.iter().map(|b| b.owners).sum::<u64>(), 2);
    let trashed = cleanup_when_idle(
        &db,
        FileCleanupOptions {
            trash_days: 0,
            ..options(true)
        },
    )?;
    assert!(trashed.errors.is_empty(), "{:?}", trashed.errors);
    let purged = cleanup_when_idle(
        &db,
        FileCleanupOptions {
            purge_expired: true,
            trash_days: 0,
            ..options(true)
        },
    )?;
    assert!(purged.errors.is_empty(), "{:?}", purged.errors);
    assert_eq!(
        purged
            .entries
            .iter()
            .filter(|e| e.state == "PURGED")
            .count(),
        2
    );
    let skipped = db.migrate_retained_views(
        &store_root,
        std::slice::from_ref(&producer.generation_id),
        true,
        &resources,
        &|| Ok(()),
    )?;
    assert!(skipped.report().entries.is_empty());
    assert_eq!(skipped.report().skipped_files.len(), 2);
    assert!(
        skipped
            .report()
            .skipped_files
            .values()
            .all(|r| r.contains("permanently purged"))
    );
    drop(skipped);
    let rows = db.file_trash_rows()?;
    let witnesses = rows
        .iter()
        .filter(|row| row.state == "PURGED")
        .map(|row| {
            let path = db.file_receipt_path(&row.descriptor.trash_id, false)?;
            Ok((path.clone(), fs::read(path)?))
        })
        .collect::<Result<Vec<_>>>()?;
    for (path, _) in &witnesses {
        fs::write(path, b"{}")?;
    }
    assert!(
        collect()?
            .entries
            .iter()
            .all(|e| e.action == "held_owned" && !e.diagnostics.is_empty())
    );
    assert_eq!(store.status()?.iter().map(|b| b.owners).sum::<u64>(), 2);
    for (path, bytes) in &witnesses {
        fs::write(path, bytes)?;
    }
    // Byte-identical unowned replacement is not a new view incarnation.
    for (path, bytes) in &original_data {
        fs::write(path, bytes)?;
    }
    let skipped = db.migrate_retained_views(
        &store_root,
        std::slice::from_ref(&producer.generation_id),
        true,
        &resources,
        &|| Ok(()),
    )?;
    assert!(skipped.report().entries.is_empty());
    assert_eq!(skipped.report().skipped_files.len(), 2);
    drop(skipped);
    assert!(
        collect()?
            .entries
            .iter()
            .all(|e| e.action == "held_owned" && !e.diagnostics.is_empty())
    );
    assert_eq!(store.status()?.iter().map(|b| b.owners).sum::<u64>(), 2);
    for file in &original {
        fs::remove_file(&file.path)?;
    }
    let payload = producer.payload_path.clone();
    let saved = payload.with_file_name("saved-payload");
    let foreign = root.path().join("foreign-empty");
    fs::create_dir(&foreign)?;
    fs::rename(&payload, &saved)?;
    std::os::unix::fs::symlink(&foreign, &payload)?;
    assert!(
        collect()?
            .entries
            .iter()
            .all(|e| e.action == "held_owned" && !e.diagnostics.is_empty())
    );
    assert_eq!(store.status()?.iter().map(|b| b.owners).sum::<u64>(), 2);
    fs::remove_file(&payload)?;
    fs::rename(saved, &payload)?;
    assert!(foreign.is_dir());
    let maintenance = super::super::super::pins::maintenance_lock(&db)?.unwrap();
    assert!(
        collect()?
            .entries
            .iter()
            .all(|e| e.action == "held_owned" && !e.diagnostics.is_empty())
    );
    assert_eq!(store.status()?.iter().map(|b| b.owners).sum::<u64>(), 2);
    drop(maintenance);
    assert!(collect()?.errors.is_empty());
    assert_eq!(store.status()?.iter().map(|b| b.owners).sum::<u64>(), 0);
    assert_eq!(db.generation_output_artifacts(&producer)?, original);
    assert!(db.verify_generation_head(&producer)?);
    assert!(db.verify_generation_head(&counts)?);
    Ok(())
}

#[test]
fn purged_input_proof_survives_replacement_of_both_current_heads() -> Result<()> {
    use crate::{
        generations::GenerationGcOptions,
        shared_store::{GcOptions, SharedStore},
    };
    let (root, db, producer, counts) = setup()?;
    let shared = root.path().join("global");
    let resources = crate::resources::ResourceConfig {
        pool_root: root.path().join("pool").display().to_string(),
        cpu_threads: 1,
        memory_mb: 512,
        disk_headroom_mb: 0,
        wait_seconds: 2,
    };
    drop(db.migrate_retained_views(
        &shared,
        std::slice::from_ref(&producer.generation_id),
        true,
        &resources,
        &|| Ok(()),
    )?);
    for purge_expired in [false, true] {
        let report = cleanup_when_idle(
            &db,
            FileCleanupOptions {
                purge_expired,
                trash_days: 0,
                ..options(true)
            },
        )?;
        assert!(report.errors.is_empty(), "{:?}", report.errors);
        assert_eq!(report.entries.len(), 2);
        assert!(
            report
                .entries
                .iter()
                .all(|entry| entry.state == if purge_expired { "PURGED" } else { "TRASHED" })
        );
    }
    // Supersede both heads through normal publication. The old count consumer
    // must remain reachable as absence evidence even after its payload owners
    // can be collected; physical sharing does not authorize pruning that proof.
    let lease = JobLease::try_acquire(
        &db,
        crate::jobs::JobStage::Download,
        Some("RUN1"),
        &[RunState::QuantDone],
    )?
    .unwrap();
    let owned = lease.database();
    owned.set_job_request(&"c".repeat(64))?;
    let mut generation = Generation::begin(&owned, OutputGroup::Download, "download")?;
    let mut paths = Vec::new();
    let mut records = Vec::new();
    for (kind, name) in [
        (ArtifactKind::FastqR1, "R1.fastq"),
        (ArtifactKind::FastqR2, "R2.fastq"),
    ] {
        let path = generation.head().payload_path.join(name);
        fs::write(&path, format!("new {name}"))?;
        records.push(record(&db, kind, &path)?);
        paths.push(path);
    }
    generation.seal(&paths, &"c".repeat(64))?;
    generation.commit(&records, |db| {
        db.set_run_state("RUN1", RunState::Verified, None)
    })?;
    lease.finish_and_release(JobOutcome::Succeeded, None)?;
    drop(generation);
    drop(owned);
    let current = publish_counts(&db, &[], "independent counts")?;
    let store = SharedStore::open(&shared)?;
    assert_eq!(store.status()?.iter().map(|b| b.owners).sum::<u64>(), 2);
    for purge_expired in [false, true] {
        let retired = db.generation_gc(GenerationGcOptions {
            apply: true,
            purge_expired,
            trash_days: 0,
        })?;
        assert!(
            !retired.busy && retired.errors.is_empty(),
            "{:?}",
            retired.errors
        );
        for old in [&producer, &counts] {
            assert!(
                retired
                    .entries
                    .iter()
                    .any(|entry| entry.generation_id == old.generation_id
                        && entry.state == "LIVE"
                        && entry.action == "held_reachable")
            );
            assert!(db.verify_generation_head(old)?);
        }
        let collected = store.gc(GcOptions {
            apply: true,
            purge_expired: true,
            trash_days: 0,
        })?;
        assert!(collected.errors.is_empty());
        assert!(
            collected
                .entries
                .iter()
                .all(|entry| entry.diagnostics.is_empty())
        );
        assert_eq!(store.status()?.iter().map(|b| b.owners).sum::<u64>(), 0);
        assert!(db.verify_generation_head(&current)?);
    }
    Ok(())
}
