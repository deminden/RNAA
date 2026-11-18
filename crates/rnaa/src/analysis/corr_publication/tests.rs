use super::*;
use rnaa_core::{
    ProjectConfig,
    generations::OutputGroup,
    jobs::{JobLease, JobOutcome},
    resources::{Admission, ReservationOwner, ResourcePool},
    util::write_json_pretty,
};
use std::{
    fs, thread,
    time::{Duration, Instant},
};

#[test]
fn retained_shared_source_cannot_make_publication_wait_for_its_own_memory() -> Result<()> {
    let Fixture {
        _root,
        db,
        paths,
        mut lease,
        mut generation,
        request,
        resources,
    } = fixture()?;
    let manifest = paths.manifest_path("corr", db.project_id());
    let original = fs::read(&manifest)?;
    let frozen = request.freeze_checked(
        &paths.root.join("private_request.json"),
        1024 * 1024,
        &|| db.check_job(),
    )?;
    let retained = 190 * 1024 * 1024;
    let held = resources.reserve(
        "test.shared-source",
        ResourceRequest {
            memory_bytes: retained,
            ..Default::default()
        },
        &|| db.check_job(),
    )?;
    let start = Instant::now();
    let error = admit_frozen(
        &resources,
        &lease.database(),
        &mut generation,
        &paths,
        &frozen,
        Shared {
            root: None,
            retained_memory: retained,
            ..Default::default()
        },
    )
    .err()
    .expect("combined self-owned memory cannot fit");
    assert!(
        format!("{error:#}")
            .contains("shared source and correlation publication exceed available memory")
    );
    assert!(
        start.elapsed() < Duration::from_secs(2),
        "must refuse before the configured 30-second capacity wait"
    );
    assert_eq!(fs::read(&manifest)?, original);
    let snapshot = resources.pool().snapshot()?;
    assert_eq!(snapshot.cpu_threads, 0);
    assert_eq!(snapshot.memory_bytes, retained);
    assert_eq!(
        snapshot.reservations.len(),
        1,
        "only source retention remains"
    );
    assert!(
        db.generation_head(OutputGroup::Corr, db.project_id())?
            .is_none()
    );
    drop(held);
    drop(generation);
    assert!(resources.pool().snapshot()?.reservations.is_empty());
    lease.finish(JobOutcome::Failed, None)?;
    Ok(())
}

#[test]
fn final_publication_requests_disk_capacity_before_writing_metadata() -> Result<()> {
    let Fixture {
        _root,
        db,
        paths,
        mut lease,
        mut generation,
        request,
        resources: _resources,
    } = fixture()?;
    let mut config = ProjectConfig::load(&paths.config_path)?;
    config.resources.disk_headroom_mb = 1_000_000_000;
    config.resources.wait_seconds = 1;
    config.save(&paths.config_path)?;
    let resources = ExecutionResources::open(
        &config.resources,
        ReservationOwner {
            project_root: fs::canonicalize(&paths.root)?,
            attempt_id: lease.attempt_id().into(),
            stage: "corr".into(),
            run_accession: None,
        },
    )?;
    let manifest = paths.manifest_path("corr", db.project_id());
    let original = fs::read(&manifest)?;
    let error = admit(
        &resources,
        &lease.database(),
        &mut generation,
        &paths,
        &request,
    )
    .err()
    .expect("disk headroom must be refused");
    assert!(format!("{error:#}").contains("disk"));
    assert_eq!(fs::read(&manifest)?, original);
    assert!(resources.pool().snapshot()?.reservations.is_empty());
    assert!(
        db.generation_head(OutputGroup::Corr, db.project_id())?
            .is_none()
    );
    drop(generation);
    lease.finish(JobOutcome::Failed, None)?;
    Ok(())
}

struct Fixture {
    db: Database,
    paths: ProjectPaths,
    lease: JobLease,
    generation: Generation,
    request: AnalysisRequest<CorrOptions>,
    resources: ExecutionResources,
    _root: tempfile::TempDir,
}

fn fixture() -> Result<Fixture> {
    let root = tempfile::tempdir()?;
    let paths = ProjectPaths::new(root.path());
    let mut config = ProjectConfig::default();
    config.corr.adjust = "none".into();
    config.resources.cpu_threads = 1;
    config.resources.memory_mb = 256;
    config.resources.disk_headroom_mb = 0;
    config.resources.wait_seconds = 30;
    config.resources.pool_root = root.path().join("pool").display().to_string();
    config.save(&paths.config_path)?;
    let db = Database::create(root.path(), &config)?;
    let matrix = root.path().join("matrix.tsv");
    let sheet = root.path().join("samples.tsv");
    fs::write(&matrix, "gene_id\tA\tB\ng1\t1\t2\ng2\t3\t4\n")?;
    fs::write(&sheet, "sample_id\nA\nB\n")?;
    let request =
        rnaa_stages::analysis_request::correlation_request(&matrix, &sheet, None, &config, None)?;
    let lease = JobLease::try_acquire(&db, rnaa_core::jobs::JobStage::Corr, None, &[])?.unwrap();
    let owned = lease.database();
    owned.set_job_request(&request.request.digest()?)?;
    let generation = Generation::begin(&owned, OutputGroup::Corr, "corr")?;
    let output_paths = generation.paths(&paths)?;
    fs::create_dir_all(output_paths.corr_project_dir(db.project_id()))?;
    fs::write(
        output_paths
            .corr_project_dir(db.project_id())
            .join("corr_dense.tsv"),
        "gene_id\tg1\ng1\t1\n",
    )?;
    write_json_pretty(
        &output_paths.manifest_path("corr", db.project_id()),
        &rnaa_core::StageManifest {
            schema_version: 1,
            stage: "corr".into(),
            id: "original".into(),
            started_at: String::new(),
            finished_at: String::new(),
            parameters: serde_json::json!({}),
            tool_versions: Default::default(),
            input_artifacts: vec![],
            output_artifacts: vec![],
            notes: vec![],
        },
    )?;
    let resources = ExecutionResources::open(
        &config.resources,
        ReservationOwner {
            project_root: fs::canonicalize(root.path())?,
            attempt_id: lease.attempt_id().into(),
            stage: "corr".into(),
            run_accession: None,
        },
    )?;
    Ok(Fixture {
        _root: root,
        db,
        paths: output_paths,
        lease,
        generation,
        request,
        resources,
    })
}

#[test]
fn waiting_has_no_partial_claim_and_cancel_or_replanning_failure_releases_capacity() -> Result<()> {
    for mode in ["cancel", "file", "catalog", "success"] {
        let Fixture {
            _root,
            db,
            paths,
            mut lease,
            mut generation,
            request,
            resources,
        } = fixture()?;
        let plan = Plan::capture(
            &lease.database(),
            &generation,
            &paths,
            request.publication_metadata_bytes(&|| db.check_job())?,
        )?;
        assert!(plan.metadata.memory_bytes > 64 * 1024 * 1024);
        let pool = ResourcePool::open(std::path::Path::new(
            &ProjectConfig::load(&paths.config_path)?.resources.pool_root,
        ))?;
        let held_bytes = resources.limits().memory_bytes - plan.metadata.memory_bytes + 1;
        let held = match pool.try_reserve(
            resources.limits(),
            ReservationOwner {
                project_root: paths.root.clone(),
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
            Admission::Wait(reason) => bail!("unexpected blocker contention: {reason:?}"),
        };
        let owned = lease.database();
        let worker_paths = paths.clone();
        let worker = thread::spawn(move || {
            let result = admit(&resources, &owned, &mut generation, &worker_paths, &request);
            (result, generation, request)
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
                "worker ended before its capacity wait"
            );
            assert!(start.elapsed() < Duration::from_secs(5));
            rnaa_runtime::test_wait::poll();
        }
        assert!(!worker.is_finished());
        assert_eq!(pool.snapshot()?.cpu_threads, 0);
        assert_eq!(pool.snapshot()?.memory_bytes, held_bytes);
        match mode {
            "cancel" => {
                assert!(db.cancel_job(lease.attempt_id())?);
            }
            "file" => {
                let manifest = paths.manifest_path("corr", db.project_id());
                let text = fs::read_to_string(&manifest)?.replace("original", "modified");
                fs::write(manifest, text)?;
            }
            "catalog" => {
                let mut config = ProjectConfig::load(&paths.config_path)?;
                config
                    .metadata
                    .missing_values
                    .push("another-missing-value".into());
                db.set_project_config(&config)?;
            }
            _ => {}
        }
        drop(held);
        let (result, mut generation, request) = worker.join().unwrap();
        if mode == "success" {
            let admitted = result?;
            assert_eq!(pool.snapshot()?.reservations.len(), 1);
            drop(admitted);
            assert_eq!(
                pool.snapshot()?.reservations.len(),
                1,
                "the generation owns the lifetime claim"
            );
            let outputs = vec![
                paths
                    .corr_project_dir(db.project_id())
                    .join("corr_dense.tsv"),
                paths.manifest_path("corr", db.project_id()),
            ];
            let records = crate::analysis::prepare_analysis_artifacts(
                &lease.database(),
                &outputs,
                OutputGroup::Corr,
            )?;
            generation.seal_request(&outputs, &request.request, &request.inputs)?;
            let failed: Result<()> =
                generation.commit(&records, |_| bail!("injected publication rollback"));
            assert!(format!("{:#}", failed.unwrap_err()).contains("injected publication rollback"));
            assert_eq!(
                pool.snapshot()?.reservations.len(),
                1,
                "rollback retains the claim until decoded generation data is dropped"
            );
        } else {
            let error = result.err().expect("admission should fail");
            if mode != "cancel" {
                assert!(format!("{error:#}").contains("changed after shared admission"));
            }
            assert!(pool.snapshot()?.reservations.is_empty());
        }
        drop(generation);
        assert!(pool.snapshot()?.reservations.is_empty());
        assert!(
            db.generation_head(OutputGroup::Corr, db.project_id())?
                .is_none()
        );
        lease.finish(JobOutcome::Failed, None)?;
    }
    Ok(())
}

mod views;
