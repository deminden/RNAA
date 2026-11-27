use super::*;
use crate::test_support::{
    AdmissionWorker, InjectedRollback, analysis_job, change_catalog_missing_values,
    change_first_byte, de_inputs, hold_memory, project_fixture, write_fixture_manifest,
};
use rnaa_stages::analysis_request::DeOptions;
use rnaa_storage::{
    Fence, ProjectConfig, ProjectPaths,
    generations::OutputGroup,
    jobs::{JobLease, JobOutcome, JobStage},
    resources::ExecutionResources,
    shared_store::SharedStore,
};
use std::fs;
struct Fixture {
    root: tempfile::TempDir,
    paths: ProjectPaths,
    db: Database,
    lease: JobLease,
    generation: Generation,
    frozen: FrozenAnalysisRequest<DeOptions>,
    resources: ExecutionResources,
    store: SharedStore,
    files: Vec<PathBuf>,
    outputs: Vec<rnaa_storage::model::StageOutput>,
}
fn fixture() -> Result<Fixture> {
    let (root, paths, db, config) = project_fixture(|config| config.resources.wait_seconds = 30)?;
    let sheet = root.path().join("samples.tsv");
    fs::write(
        &sheet,
        "run_accession\tcondition\nR0\tA\nR1\tA\nR2\tB\nR3\tB\n",
    )?;
    let reference = de_inputs(&paths, 4, "mapping.tsv")?;
    let fence = &rnaa_storage::Fence::never();
    let input = rnaa_stages::corr::MetadataInputPlan::capture_checked(&sheet, None, fence)?;
    let request = rnaa_stages::analysis_request::deseq_request_with_plan_checked(
        &paths,
        &input,
        rnaa_stages::analysis_request::DeModel {
            reference: &reference,
            design: "~ condition",
            contrasts: &[],
        },
        &config,
        "normalize",
        fence,
    )?;
    let (lease, resources) = analysis_job(&paths, &db, &config, JobStage::Normalize)?;
    let owned = lease.database();
    owned.set_job_request(&request.request.digest()?)?;
    let generation = Generation::begin(&owned, OutputGroup::De)?;
    let paths = generation.paths(&paths)?;
    let dir = paths.de_project_dir(db.project_id());
    fs::create_dir_all(&dir)?;
    let outputs = super::super::shared_de::data_outputs(&[], false)?
        .into_iter()
        .map(|(kind, name)| (kind, dir.join(name)))
        .collect::<Vec<_>>();
    let files = outputs
        .iter()
        .map(|(_, path)| path.clone())
        .collect::<Vec<_>>();
    // Equal bytes deliberately exercise duplicate-blob ownership. Actual HDF5
    // schemas/values are covered by whole-command native/shared DE tests.
    for file in &files {
        fs::write(file, b"stable numerical payload")?;
    }
    write_fixture_manifest(&dir.join("deseq2_manifest.json"), "deseq2", db.project_id())?;
    let frozen = request.freeze_checked(
        &root.path().join("private.json"),
        1024 * 1024,
        &rnaa_storage::Fence::from_env(&|| owned.check_job_now()),
    )?;
    let store = SharedStore::open(&root.path().join("shared"))?;
    Ok(Fixture {
        root,
        paths,
        db,
        lease,
        generation,
        frozen,
        resources,
        store,
        files,
        outputs,
    })
}

#[test]
fn publication_rejects_a_rewritten_fit_before_the_first_inventory_scan() -> Result<()> {
    let mut fixture = fixture()?;
    let db = fixture.lease.database();
    let fence = db.job_fence();
    let path = &fixture.files[0];
    let witness = ManifestArtifact::snapshot_checked("ANALYSIS_OUTPUT", path, &fence)?;
    change_first_byte(path)?;
    let error = admit(
        ProjectCtx::new(&fixture.paths, &db, &ProjectConfig::default())
            .with_execution(&fixture.resources, &fence),
        &mut fixture.generation,
        &fixture.frozen,
        &CohortSnapshot::capture(&db)?.0,
        Shared {
            producer_files: &[witness],
            ..Default::default()
        },
    )
    .err()
    .context("changed output admitted for publication")?;
    assert_eq!(
        rnaa_storage::error::condition(&error),
        Some(Condition::InputChanged)
    );
    assert!(fixture.resources.pool().snapshot()?.reservations.is_empty());
    assert!(
        fixture
            .db
            .generation_head(OutputGroup::De, fixture.db.project_id())?
            .is_none()
    );
    Ok(())
}

#[test]
fn final_de_wait_releases_capacity_rechecks_bytes_and_keeps_claims_through_commit_or_rollback()
-> Result<()> {
    for mode in ["cancel", "file", "catalog", "commit", "rollback"] {
        let Fixture {
            root: _root,
            paths,
            db,
            mut lease,
            mut generation,
            frozen,
            resources,
            store,
            files,
            outputs,
        } = fixture()?;
        let pool = resources.pool().clone();
        let held_bytes = resources.limits().memory_bytes - INSPECTION_MEMORY_BYTES;
        let held = hold_memory(&resources, &paths.root, held_bytes)?;
        let owned = lease.database();
        let worker_paths = paths.clone();
        let worker_files = files.clone();
        let worker_store = store.clone();
        let worker = AdmissionWorker::spawn(move || {
            let fence = owned.job_fence();
            let config = ProjectConfig::default();
            let result = admit(
                ProjectCtx::new(&worker_paths, &owned, &config).with_execution(&resources, &fence),
                &mut generation,
                &frozen,
                &CohortSnapshot::capture(&owned)?.0,
                Shared {
                    root: Some(worker_store.root()),
                    source: None,
                    view_paths: &worker_files,
                    ..Default::default()
                },
            );
            Ok((result, generation, frozen))
        });
        worker.wait_blocked_by(&pool, &held)?;
        assert!(store.status()?.is_empty());
        match mode {
            "cancel" => {
                assert!(db.cancel_job(lease.attempt_id())?);
            }
            "file" => {
                change_first_byte(&files[0])?;
            }
            "catalog" => change_catalog_missing_values(&db, &paths.config_path)?,
            _ => {}
        }
        drop(held);
        let (admitted, mut generation, frozen) = worker.finish()?;
        if matches!(mode, "commit" | "rollback") {
            let admitted = admitted?;
            let owned = &admitted.db;
            let probe = || owned.check_job_now();
            let fence = &Fence::from_env(&probe);
            let mut records = crate::analysis::prepare_analysis_artifacts(
                owned,
                &outputs,
                &Default::default(),
                fence,
            )?;
            let views = crate::analysis::views::prepare(
                admitted.views.as_ref().unwrap(),
                &files,
                owned,
                &store,
                &admitted.work,
                &mut records,
                fence,
            )?;
            let request = frozen.load_checked(fence)?;
            generation.seal_prepared_request(
                &request.request,
                &request.inputs,
                &records,
                None,
                fence,
            )?;
            let result = generation.commit_outcome_checked(
                &records,
                |_| {
                    if mode == "rollback" {
                        return Err(InjectedRollback.into());
                    }
                    Ok(())
                },
                rnaa_storage::jobs::JobOutcome::Succeeded,
                None,
                fence,
            );
            if mode == "commit" {
                result?;
                views.finish()?;
                assert!(db.verify_generation(OutputGroup::De, db.project_id())?);
            } else {
                assert!(result.unwrap_err().is::<InjectedRollback>());
            }
            assert!(
                files
                    .iter()
                    .all(|p| fs::metadata(p).unwrap().permissions().readonly())
            );
            drop(views);
            drop(admitted);
            assert_eq!(
                pool.snapshot()?.reservations.len(),
                1,
                "generation retains the publication allowance"
            );
        } else {
            let error = admitted
                .err()
                .expect("changed/cancelled admission must fail");
            assert_eq!(
                rnaa_storage::error::condition(&error),
                Some(if mode == "cancel" {
                    Condition::Cancelled
                } else {
                    Condition::InputChanged
                })
            );
            assert!(store.status()?.is_empty());
            assert!(
                files
                    .iter()
                    .all(|p| !fs::metadata(p).unwrap().permissions().readonly())
            );
            assert!(pool.snapshot()?.reservations.is_empty());
        }
        drop(generation);
        assert!(pool.snapshot()?.reservations.is_empty());
        if mode != "commit" {
            assert!(
                db.generation_head(OutputGroup::De, db.project_id())?
                    .is_none()
            );
            lease.finish(JobOutcome::Failed, None)?;
        }
    }
    Ok(())
}

#[test]
fn view_preparation_requires_current_bytes_and_complete_fallback_allowances() -> Result<()> {
    for case in [
        "memory",
        "cpu",
        "local_disk",
        "shared_disk",
        "overlapping_disk",
        "changed_file",
    ] {
        let fixture = fixture()?;
        let db = fixture.lease.database();
        let probe = || db.check_job_now();
        let fence = &Fence::from_env(&probe);
        let plan = crate::analysis::views::Plan::capture(&fixture.files, &[], fence)?;
        let mut request = ResourceRequest::new(
            if case == "cpu" { 0 } else { 1 },
            plan.budget.memory_bytes - u64::from(case == "memory"),
            plan.budget
                .disk_requests(&fixture.paths.root, fixture.store.root())
                .into(),
        );
        match case {
            "local_disk" => request.disks[0].bytes -= 1,
            "shared_disk" => request.disks[1].bytes = 1,
            "overlapping_disk" => {
                request.disks.truncate(1);
                request.disks[0].bytes = plan.budget.local_bytes.max(plan.budget.shared_bytes);
            }
            _ => {}
        }
        let claim = fixture.resources.reserve(
            "incomplete",
            request,
            &rnaa_storage::Fence::from_env(&|| db.check_job_now()),
        )?;
        let mut records = crate::analysis::prepare_analysis_artifacts(
            &db,
            &fixture.outputs,
            &Default::default(),
            fence,
        )?;
        let expected = if case == "changed_file" {
            change_first_byte(&fixture.files[0])?;
            Condition::InputChanged
        } else {
            Condition::ResourceRefused
        };
        let result = crate::analysis::views::prepare(
            &plan,
            &fixture.files,
            &db,
            &fixture.store,
            &claim,
            &mut records,
            fence,
        );
        let error = result.err().expect("invalid view preparation was accepted");
        assert_eq!(
            rnaa_storage::error::condition(&error),
            Some(expected),
            "{case}"
        );
        assert!(fixture.store.status()?.is_empty(), "{case}");
        assert!(
            fixture
                .files
                .iter()
                .all(|p| !fs::metadata(p).unwrap().permissions().readonly())
        );
        assert!(
            records
                .iter()
                .all(|r| r.blob_id.is_none() && r.shared_path.is_none())
        );
    }
    Ok(())
}
