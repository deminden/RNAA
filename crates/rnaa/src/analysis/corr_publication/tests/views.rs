//! Producer receipts must remain authoritative even before the first payload plan.
use super::*;
use crate::test_support::change_first_byte;
use rnaa_storage::{ManifestArtifact, StageManifest, error::condition, shared_store::SharedStore};

#[test]
fn projection_and_module_receipts_refuse_rewrites_before_any_global_view_is_prepared() -> Result<()>
{
    for mode in [
        "selection",
        "annotation",
        "module",
        "local module",
        "module manifest",
        "success",
    ] {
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
        let dense = directory.join("corr_dense.h5");
        let adjusted = paths.corr_dir.join("adjusted_matrix.h5");
        let selection = paths.corr_dir.join("selected_matrix.h5");
        let annotation = directory.join("edges_topk_annotated.h5");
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
        let manifest_path = paths.manifest_path("corr", db.project_id());
        let module_path = directory.join("module_fgsea_manifest.json");
        let manifest = StageManifest::completed("corr", db.project_id(), String::new());
        let module = StageManifest {
            finished_at: String::new(),
            parameters: serde_json::json!({}),
            input_artifacts: vec![witness(&adjusted)?],
            output_artifacts: vec![witness(&module_data)?],
            ..StageManifest::completed("module_gsea", db.project_id(), String::new())
        };
        write_json_pretty(&module_path, &module)?;
        let producer_files = data
            .iter()
            .chain([&module_path])
            .map(|path| witness(path))
            .collect::<Result<Vec<_>>>()?;
        let frozen = request.freeze_checked(
            &_root.path().join("private.json"),
            1024 * 1024,
            &rnaa_storage::Fence::from_env(&|| owned.check_job_now()),
        )?;
        let changed = match mode {
            "selection" => Some(&selection),
            "annotation" => Some(&annotation),
            "module manifest" => Some(&module_path),
            _ => None,
        };
        if let Some(path) = changed {
            change_first_byte(path)?;
        }
        let store = SharedStore::open(&_root.path().join("shared"))?;
        let admitted = admit(
            ProjectCtx::new(&paths, &owned, &ProjectConfig::default())
                .with_execution(&resources, &Fence::never()),
            &mut generation,
            &frozen,
            &CohortSnapshot::capture(&owned)?.0,
            Shared {
                root: (mode != "local module").then_some(store.root()),
                view_paths: data.clone(),
                producer_files: &producer_files,
                manifest: Some(&manifest),
                ..Default::default()
            },
        );
        if changed.is_some() {
            let error = admitted.err().expect("changed producer file was admitted");
            assert_eq!(condition(&error), Some(Condition::InputChanged));
        } else {
            let admitted = admitted?;
            let probe = || admitted.db.check_job_now();
            let fence = &Fence::from_env(&probe);
            if matches!(mode, "module" | "local module") {
                change_first_byte(&module_data)?;
            }
            let mut witnesses = admitted.producer_witnesses(producer_files, fence)?;
            let request = frozen.load_checked(fence)?;
            assert!(data.iter().all(|path| witnesses.contains_key(path)));
            use rnaa_storage::model::ArtifactKind;
            let mut outputs = vec![
                (ArtifactKind::CorrDense, dense.clone()),
                (ArtifactKind::AdjustedMatrix, adjusted.clone()),
                (ArtifactKind::SelectedMatrix, selection.clone()),
                (ArtifactKind::CorrEdges, annotation.clone()),
                (ArtifactKind::CorrModules, module_data.clone()),
                (
                    ArtifactKind::Manifest,
                    directory.join("module_fgsea_manifest.json"),
                ),
            ];
            request.write_manifest(
                manifest,
                &mut outputs,
                &mut witnesses,
                (ArtifactKind::Manifest.as_str(), &manifest_path),
                Some(admitted.max_json_bytes),
                fence,
            )?;
            let mut records = crate::analysis::prepare_analysis_artifacts(
                &admitted.db,
                &outputs,
                witnesses,
                fence,
            )?;
            let views = admitted
                .views
                .as_ref()
                .map(|plan| {
                    crate::analysis::views::prepare(
                        plan,
                        &admitted.view_paths,
                        &admitted.db,
                        &store,
                        &admitted.work,
                        &mut records,
                        fence,
                    )
                })
                .transpose();
            if mode == "module" {
                let error = views
                    .err()
                    .expect("changed module data reached shared publication");
                assert_eq!(condition(&error), Some(Condition::InputChanged));
            } else {
                if let Some(views) = views? {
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
                            .filter(|record| record.kind != ArtifactKind::Manifest)
                            .all(|r| r.blob_id.is_some() && r.shared_path.is_some())
                    );
                    drop(views);
                    change_first_byte(&manifest_path)?;
                }
                let error = Publication::new(&mut generation, &request.request, &request.inputs)
                    .commit(&records, fence, |_| Ok(()), |_, ()| Ok(()))
                    .expect_err("rewritten correlation payload was sealed");
                assert_eq!(
                    rnaa_storage::error::condition(&error),
                    Some(Condition::InputChanged)
                );
            }
            drop(admitted);
        }
        if mode != "success" {
            assert!(store.status()?.is_empty());
            if mode != "local module" {
                assert!(
                    data.iter()
                        .all(|p| !fs::metadata(p).unwrap().permissions().readonly())
                );
            }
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
    let frozen = request.freeze_checked(
        &_root.path().join("private.json"),
        1024 * 1024,
        &rnaa_storage::Fence::from_env(&|| owned.check_job_now()),
    )?;
    let store = SharedStore::open(&_root.path().join("shared"))?;
    let held_bytes = resources.limits().memory_bytes - INSPECTION_MEMORY_BYTES;
    let pool = resources.pool().clone();
    let held = hold_memory(&resources, &paths.root, held_bytes)?;
    let worker_store = store.clone();
    let worker_paths = paths.clone();
    let worker = AdmissionWorker::spawn(move || {
        let manifest = StageManifest::completed("corr", owned.project_id(), String::new());
        let result = admit(
            ProjectCtx::new(&worker_paths, &owned, &ProjectConfig::default())
                .with_execution(&resources, &Fence::from_env(&|| owned.check_job_now())),
            &mut generation,
            &frozen,
            &CohortSnapshot::capture(&owned)?.0,
            Shared {
                root: Some(worker_store.root()),
                view_paths: files,
                producer_files: &producer_files,
                manifest: Some(&manifest),
                ..Default::default()
            },
        );
        Ok((result, generation))
    });
    worker.wait_blocked_by(&pool, &held)?;
    let bytes = change_first_byte(&selection)?;
    drop(held);
    let (result, generation) = worker.finish()?;
    let error = result.err().expect("changed selection was admitted");
    assert_eq!(condition(&error), Some(Condition::InputChanged));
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
