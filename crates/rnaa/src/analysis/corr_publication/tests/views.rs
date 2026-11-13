//! Producer receipts must remain authoritative even before the first payload plan.
use super::*;
use rnaa_core::{ManifestArtifact, StageManifest, shared_store::SharedStore};

#[test]
fn projection_and_module_receipts_refuse_rewrites_before_any_global_view_is_prepared() -> Result<()>
{
    for mode in ["selection", "annotation", "module", "success"] {
        let Fixture {
            _root,
            db,
            paths,
            mut lease,
            mut generation,
            request,
            resources,
        } = fixture()?;
        let owned = lease.database();
        let directory = paths.corr_project_dir(db.project_id());
        let dense = directory.join("corr_dense.tsv");
        let adjusted = paths.corr_dir.join("adjusted_matrix.h5");
        let selection = paths.corr_dir.join("selected_matrix.h5");
        let annotation = directory.join("edges_topk_annotated.tsv");
        let module_data = directory.join("module_membership.tsv");
        let data = vec![
            dense.clone(),
            adjusted.clone(),
            selection.clone(),
            annotation.clone(),
            module_data.clone(),
        ];
        // Identical bytes also exercise per-file owners sharing one blob lock.
        // Native schemas and numerical values are covered by whole-command tests.
        for path in &data {
            fs::write(path, b"stable numerical output")?;
        }
        let witness = |path: &std::path::Path| ManifestArtifact::snapshot("PRODUCER_OUTPUT", path);
        let mut manifest: StageManifest =
            serde_json::from_slice(&fs::read(paths.manifest_path("corr", db.project_id()))?)?;
        manifest.id = db.project_id().into();
        manifest.output_artifacts = vec![witness(&dense)?];
        manifest.input_artifacts = vec![witness(&adjusted)?];
        write_json_pretty(&paths.manifest_path("corr", db.project_id()), &manifest)?;
        let module = StageManifest {
            schema_version: 1,
            stage: "module_gsea".into(),
            id: db.project_id().into(),
            started_at: String::new(),
            finished_at: String::new(),
            parameters: serde_json::json!({}),
            tool_versions: Default::default(),
            input_artifacts: vec![witness(&adjusted)?],
            output_artifacts: vec![witness(&module_data)?],
            notes: vec![],
        };
        write_json_pretty(&directory.join("module_fgsea_manifest.json"), &module)?;
        let producer_files = vec![witness(&selection)?, witness(&annotation)?];
        let frozen =
            request.freeze_checked(&_root.path().join("private.json"), 1024 * 1024, &|| {
                owned.check_job()
            })?;
        let changed = match mode {
            "selection" => Some(&selection),
            "annotation" => Some(&annotation),
            "module" => Some(&module_data),
            _ => None,
        };
        if let Some(path) = changed {
            let mut bytes = fs::read(path)?;
            bytes[0] ^= 1;
            fs::write(path, bytes)?;
        }
        let store = SharedStore::open(&_root.path().join("shared"))?;
        let admitted = admit_frozen(
            &resources,
            &owned,
            &mut generation,
            &paths,
            &frozen,
            Shared {
                root: Some(store.root()),
                view_paths: &data,
                producer_files: &producer_files,
                ..Default::default()
            },
        );
        if matches!(mode, "selection" | "annotation") {
            let error = admitted.err().expect("changed projection was admitted");
            assert!(format!("{error:#}").contains("execution/copy payload changed"));
        } else {
            let admitted = admitted?;
            let declared = verify_producer_outputs(&admitted.db, &paths, &data);
            if mode == "module" {
                let error = declared.expect_err("changed module data became a new witness");
                assert!(format!("{error:#}").contains("producer output changed before resealing"));
            } else {
                let declared = declared?;
                assert!(data.iter().all(|path| {
                    declared
                        .iter()
                        .chain(&producer_files)
                        .any(|file| std::path::Path::new(&file.path) == path)
                }));
                let mut records = crate::analysis::prepare_analysis_artifacts(
                    &admitted.db,
                    &data,
                    OutputGroup::Corr,
                )?;
                let views = crate::analysis::views::Prepared::prepare(
                    admitted.views.as_ref().unwrap(),
                    &data,
                    &admitted.db,
                    &store,
                    &admitted.work,
                    &mut records,
                )?;
                assert!(
                    data.iter()
                        .all(|p| fs::metadata(p).unwrap().permissions().readonly())
                );
                let status = store.status()?;
                assert_eq!(status.len(), 1);
                assert_eq!(status[0].owners, data.len() as u64);
                assert_eq!(status[0].prepared_owners, data.len() as u64);
                assert!(
                    records
                        .iter()
                        .all(|r| r.blob_id.is_some() && r.shared_path.is_some())
                );
                drop(views);
            }
            drop(admitted);
        }
        if mode != "success" {
            assert!(store.status()?.is_empty());
            assert!(
                data.iter()
                    .all(|p| !fs::metadata(p).unwrap().permissions().readonly())
            );
        }
        assert!(
            db.generation_head(OutputGroup::Corr, db.project_id())?
                .is_none()
        );
        drop(generation);
        assert!(resources.pool().snapshot()?.reservations.is_empty());
        lease.finish(JobOutcome::Failed, None)?;
    }
    Ok(())
}

#[test]
fn same_size_projection_change_during_final_capacity_wait_does_not_keep_any_partial_claim()
-> Result<()> {
    let Fixture {
        _root,
        db,
        paths,
        mut lease,
        mut generation,
        request,
        resources,
    } = fixture()?;
    let selection = paths.corr_dir.join("selected_matrix.h5");
    fs::write(&selection, b"stable selected matrix")?;
    let producer_files = vec![ManifestArtifact::snapshot("SELECTED_MATRIX", &selection)?];
    let files = vec![selection.clone()];
    let owned = lease.database();
    let frozen =
        request.freeze_checked(&_root.path().join("private.json"), 1024 * 1024, &|| {
            owned.check_job()
        })?;
    let store = SharedStore::open(&_root.path().join("shared"))?;
    let held_bytes = 128 * 1024 * 1024;
    let pool = resources.pool().clone();
    let held = match pool.try_reserve(
        resources.limits(),
        ReservationOwner {
            project_root: fs::canonicalize(&paths.root)?,
            attempt_id: "test-blocker".into(),
            stage: "test.memory".into(),
            run_accession: None,
        },
        ResourceRequest {
            memory_bytes: held_bytes,
            ..Default::default()
        },
    )? {
        Admission::Granted(held) => held,
        Admission::Wait(reason) => bail!("unexpected contention: {reason:?}"),
    };
    let worker_store = store.clone();
    let worker_paths = paths.clone();
    let worker = thread::spawn(move || {
        let result = admit_frozen(
            &resources,
            &owned,
            &mut generation,
            &worker_paths,
            &frozen,
            Shared {
                root: Some(worker_store.root()),
                view_paths: &files,
                producer_files: &producer_files,
                ..Default::default()
            },
        );
        (result, generation)
    });
    let start = Instant::now();
    loop {
        let planned = db
            .list_events(100)?
            .iter()
            .any(|event| event.message == "publication resources planned");
        if planned && pool.snapshot()?.reservations.len() == 1 {
            break;
        }
        assert!(
            !worker.is_finished(),
            "publication ended before its capacity wait"
        );
        assert!(start.elapsed() < Duration::from_secs(5));
        thread::sleep(Duration::from_millis(10));
    }
    assert_eq!(pool.snapshot()?.cpu_threads, 0);
    assert_eq!(pool.snapshot()?.memory_bytes, held_bytes);
    let mut bytes = fs::read(&selection)?;
    bytes[0] ^= 1;
    fs::write(&selection, &bytes)?;
    drop(held);
    let (result, generation) = worker.join().unwrap();
    let error = result.err().expect("changed selection was admitted");
    assert!(format!("{error:#}").contains("execution/copy payload changed"));
    assert_eq!(fs::read(&selection)?, bytes);
    assert!(!fs::metadata(&selection)?.permissions().readonly());
    assert!(store.status()?.is_empty());
    assert!(pool.snapshot()?.reservations.is_empty());
    assert!(
        db.generation_head(OutputGroup::Corr, db.project_id())?
            .is_none()
    );
    drop(generation);
    lease.finish(JobOutcome::Failed, None)?;
    Ok(())
}
