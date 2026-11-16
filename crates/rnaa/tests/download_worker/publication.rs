//! Actual HTTP and owned worker, stopped at the shared publication boundary.
use super::*;
use rnaa_core::{resources::ResourcePool, shared_store::SharedStore, util::compute_sha256};
use std::{fs, path::Path};

#[test]
fn actual_download_blob_wait_rechecks_current_source_or_cancellation_before_replacing_history()
-> Result<()> {
    for mode in ["release", "source", "cancel"] {
        let source = Source::new();
        let root = tempfile::tempdir()?;
        let (paths, db, mut config) = setup(root.path(), &source);
        ReqwestDownloader
            .spawn_worker(db.clone(), paths.clone(), config.clone(), 1)?
            .finish()?;
        let original = download::head(&db);
        let witnesses = db.generation_output_artifacts(&original)?;
        config.storage.shared_root = root.path().join("store").display().to_string();
        config.save(&paths.config_path)?;
        db.set_project_config(&config)?;
        let mut run = db.get_run("RUN1")?.unwrap();
        run.remote_files[0].basename = "replacement.fastq".into();
        run.state = RunState::Resolved;
        db.upsert_run(&run)?;
        let holder_root = tempfile::tempdir()?;
        let holder_db = Database::create(holder_root.path(), &ProjectConfig::default())?;
        let held_file = holder_root.path().join("held.fastq");
        fs::write(&held_file, reads())?;
        let checksum = compute_sha256(&held_file)?;
        let store = SharedStore::open(Path::new(&config.storage.shared_root))?;
        let held = store.prepare(
            &holder_db,
            &held_file,
            &checksum,
            fs::metadata(&held_file)?.len(),
        )?;
        let worker = ReqwestDownloader.spawn_worker(db.clone(), paths, config.clone(), 1)?;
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
        let pool = ResourcePool::open(Path::new(&config.resources.pool_root))?;
        let snapshot = pool.snapshot()?;
        let own = snapshot
            .reservations
            .iter()
            .filter(|r| r.owner.attempt_id == attempt)
            .collect::<Vec<_>>();
        assert_eq!(own.len(), 1);
        assert_eq!(own[0].requested.cpu_threads, 0);
        assert!(own[0].requested.memory_bytes < 8 * 1024 * 1024);
        assert_eq!(store.status()?.len(), 1);
        assert_eq!(store.status()?[0].owners, 1);
        match mode {
            "source" => {
                let mut changed = db.get_run("RUN1")?.unwrap();
                changed.remote_files[0].md5 = Some("0".repeat(32));
                db.upsert_run(&changed)?;
            }
            "cancel" => {
                assert!(db.cancel_job(&attempt)?);
            }
            _ => {}
        }
        drop(held);
        let result = worker.finish();
        if mode == "release" {
            result?;
            let current = download::head(&db);
            assert_ne!(current, original);
            assert!(db.verify_generation_head(&current)?);
            let input = db
                .list_artifacts_for_run(Some("RUN1"))?
                .into_iter()
                .find(|r| r.kind == rnaa_core::ArtifactKind::FastqSingle)
                .unwrap();
            assert!(input.blob_id.is_some() && input.shared_path.is_some());
            assert!(fs::metadata(&input.path)?.permissions().readonly());
        } else {
            assert!(result.is_err());
            assert_eq!(download::head(&db), original);
            assert_eq!(store.status()?[0].owners, 1);
        }
        for witness in &witnesses {
            assert!(witness.matches_file()?);
        }
        assert!(db.verify_generation_head(&original)?);
        assert!(pool.snapshot()?.reservations.is_empty());
        assert_eq!(compute_sha256(&held_file)?, checksum);
    }
    Ok(())
}
