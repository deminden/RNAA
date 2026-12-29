//! Actual HTTP and owned worker, stopped at the shared publication boundary.
use super::*;
use crate::support::catalog::annotated_run;
use rnaa_storage::{
    Fence, ManifestArtifact,
    error::{Condition, condition},
    shared_store::SharedStore,
    util::{Sha256, file_checksum},
};
use std::{fs, path::Path};

#[test]
fn cached_download_digest_cannot_hide_same_size_corruption() -> Result<()> {
    let source = Source::new();
    let root = tempfile::tempdir()?;
    let (paths, db, config) = setup(root.path(), &source);
    spawn_worker(db.clone(), paths.clone(), config.clone(), 1)?.finish()?;
    let head = download::head(&db);
    let witness = db
        .generation_output_artifacts(&head)?
        .into_iter()
        .find(|file| file.is_raw_fastq())
        .unwrap();
    let path = Path::new(&witness.path);
    if rnaa_storage::filesystem::type_name(path).as_deref() == Some("apfs") {
        let catalog = rusqlite::Connection::open(db.path())?;
        let saved: String = catalog.query_row(
            "SELECT sha256 FROM reference_index_digests WHERE path=?1 AND generation_id=?2",
            rusqlite::params![path.to_str(), head.generation_id],
            |row| row.get(0),
        )?;
        assert_eq!(saved, witness.checksum);
    }
    assert!(db.verify_generation_head(&head)?);
    let metadata = fs::metadata(path)?;
    let mut changed = fs::read(path)?;
    changed[0] ^= 1;
    crate::support::shared_analysis::make_writable(path);
    fs::write(path, changed)?;
    fs::File::open(path)?.set_modified(metadata.modified()? + std::time::Duration::from_secs(3))?;
    fs::set_permissions(path, metadata.permissions())?;
    assert!(!db.verify_generation_head(&head)?);
    spawn_worker(db.clone(), paths, config, 1)?.finish()?;
    let recovered = download::head(&db);
    assert_ne!(recovered.generation_id, head.generation_id);
    assert!(db.verify_generation_head(&recovered)?);
    Ok(())
}

#[test]
fn actual_download_blob_wait_rechecks_current_source_or_cancellation_before_replacing_history()
-> Result<()> {
    for mode in ["release", "source", "cancel"] {
        let source = Source::new();
        let root = tempfile::tempdir()?;
        let (paths, db, mut config) = setup(root.path(), &source);
        spawn_worker(db.clone(), paths.clone(), config.clone(), 1)?.finish()?;
        let original = download::head(&db);
        let witnesses = db.generation_output_artifacts(&original)?;
        config.storage.shared_root = root.path().join("store").display().to_string();
        config.save(&paths.config_path)?;
        db.set_project_config(&config)?;
        let mut run = annotated_run(&db, "RUN1");
        run.remote_files[0].basename = "replacement.fastq".into();
        run.state = RunState::Resolved;
        db.upsert_run(&run)?;
        let holder_root = tempfile::tempdir()?;
        let holder_db = Database::create(holder_root.path(), &ProjectConfig::default())?;
        let held_file = holder_root.path().join("held.fastq");
        fs::write(&held_file, reads())?;
        let witness = ManifestArtifact::snapshot("FASTQ_SINGLE", &held_file)?;
        let checksum = witness.checksum.clone();
        let store = SharedStore::open(Path::new(&config.storage.shared_root))?;
        let held = store.prepare(&holder_db, &witness, &Fence::never())?;
        let blocker = ExecutionResources::open(
            &config.resources,
            ReservationOwner::new(holder_root.path(), "test", "publication-test", None),
        )?;
        let worker = spawn_worker(db.clone(), paths, config, 1)?;
        wait(|| {
            assert!(
                !worker.is_finished(),
                "download exited before shared publication wait"
            );
            db.list_events(30).unwrap().iter().any(|e| {
                e.message == "input publication waiting" && e.context["resource"] == "blob"
            })
        });
        let attempt = db.latest_run_job("RUN1")?.unwrap().attempt_id;
        // Acquiring the sole CPU proves publication released its work claim
        // and prevents another retry from reacquiring it during inspection.
        let capacity = blocker.reserve(
            "publication-boundary",
            ResourceRequest::compute(1, 0),
            &Fence::never(),
        )?;
        let pool = blocker.pool();
        assert!(!worker.is_finished());
        let mut own = Vec::new();
        // A retry that began before can still be giving its claim back.
        wait(|| {
            own = pool.snapshot().unwrap().reservations;
            own.retain(|reservation| reservation.owner.attempt_id == attempt);
            own.len() == 1
        });
        assert_eq!(own[0].requested.cpu_threads, 0);
        assert!(own[0].requested.memory_bytes < 8 * 1024 * 1024);
        let status = store.status()?;
        assert_eq!(status.len(), 1);
        assert_eq!(status[0].owners, 1);
        match mode {
            "source" => {
                let mut changed = annotated_run(&db, "RUN1");
                changed.remote_files[0].md5 = Some("0".repeat(32));
                db.upsert_run(&changed)?;
            }
            "cancel" => {
                assert!(db.cancel_job(&attempt)?);
            }
            _ => {}
        }
        drop(capacity);
        if mode == "release" {
            drop(held);
            worker.finish()?;
            let current = download::head(&db);
            assert_ne!(current, original);
            assert!(db.verify_generation_head(&current)?);
            let input = db
                .list_artifacts_for_run(Some("RUN1"))?
                .into_iter()
                .find(|r| r.kind == rnaa_storage::ArtifactKind::FastqSingle)
                .unwrap();
            assert!(input.blob_id.is_some() && input.shared_path.is_some());
            assert!(fs::metadata(&input.path)?.permissions().readonly());
        } else {
            // Keep exclusion until refusal so a retry cannot prepare an
            // incoming owner between the policy change and its recheck.
            let error = worker.finish().unwrap_err();
            let expected = if mode == "cancel" {
                Condition::Cancelled
            } else {
                Condition::InputChanged
            };
            assert_eq!(condition(&error), Some(expected), "{error:#}");
            drop(held);
            assert_eq!(download::head(&db), original);
            let remaining = store.status()?;
            assert_eq!(remaining.len(), 1);
            assert_eq!(remaining[0].owners, 1);
        }
        for witness in &witnesses {
            assert!(witness.matches_file()?);
        }
        assert!(db.verify_generation_head(&original)?);
        assert!(pool.snapshot()?.reservations.is_empty());
        assert_eq!(file_checksum::<Sha256>(&held_file)?, checksum);
    }
    Ok(())
}
