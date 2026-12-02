use crate::{
    analysis::publication::{Admitted, INSPECTION_MEMORY_BYTES, Shared, admit},
    context::ProjectCtx,
    test_support::{
        AdmissionWorker, InjectedRollback, analysis_job, correlation_request, hold_memory,
        project_fixture,
    },
};
use anyhow::Result;
use rnaa_stages::analysis_request::{AnalysisRequest, CorrOptions};
use rnaa_storage::{
    ArtifactKind, Database, Fence, ManifestArtifact, ProjectConfig, ProjectPaths, StageManifest,
    cohorts::CohortSnapshot,
    error::{Condition, condition},
    generations::{Generation, OutputGroup},
    jobs::{JobLease, JobOutcome, JobStage, lifecycle::Publication},
    resources::ExecutionResources,
    util::write_json_pretty,
};
use std::fs;

fn admit_fixture(
    resources: &ExecutionResources,
    db: &Database,
    generation: &mut Generation,
    paths: &ProjectPaths,
    request: &AnalysisRequest<CorrOptions>,
) -> Result<Admitted> {
    let fence = db.job_fence();
    let frozen = request.clone().freeze_checked(
        &paths.root.join("private_request.json"),
        1024 * 1024,
        &fence,
    )?;
    let config = ProjectConfig::default();
    let payload = paths
        .corr_project_dir(db.project_id())
        .join("corr_dense.tsv");
    let producer_files = [ManifestArtifact::snapshot_checked(
        "CORR_OUTPUT",
        &payload,
        &fence,
    )?];
    let mut manifest = StageManifest::completed("corr", db.project_id(), String::new());
    // The final reservation must exceed the inspection allowance.
    manifest.notes.push("x".repeat(192 * 1024));
    admit(
        ProjectCtx::new(paths, db, &config).with_execution(resources, &fence),
        generation,
        &frozen,
        &CohortSnapshot::capture(db)?.0,
        Shared {
            producer_files: &producer_files,
            manifest: Some(&manifest),
            ..Shared::default()
        },
    )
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
    let resources = ProjectCtx::new(&paths, &lease.database(), &config).open_resources(
        "corr",
        lease.attempt_id(),
        None,
    )?;
    let manifest = paths.manifest_path("corr", db.project_id());
    let error = admit_fixture(
        &resources,
        &lease.database(),
        &mut generation,
        &paths,
        &request,
    )
    .err()
    .expect("disk headroom must be refused");
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    assert!(!manifest.exists());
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
    let (root, paths, db, config) = project_fixture(|config| {
        config.corr.adjust = rnaa_storage::config::Adjustment::None;
        config.resources.wait_seconds = 30;
    })?;
    let matrix = root.path().join("matrix.tsv");
    let sheet = root.path().join("samples.tsv");
    fs::write(&matrix, "gene_id\tA\tB\ng1\t1\t2\ng2\t3\t4\n")?;
    fs::write(&sheet, "sample_id\nA\nB\n")?;
    let request = correlation_request(&matrix, &sheet, &config)?;
    let (lease, resources) = analysis_job(&paths, &db, &config, JobStage::Corr)?;
    let owned = lease.database();
    owned.set_job_request(&request.request.digest()?)?;
    let generation = Generation::begin(&owned, OutputGroup::Corr)?;
    let output_paths = generation.paths(&paths)?;
    fs::create_dir_all(output_paths.corr_project_dir(db.project_id()))?;
    fs::write(
        output_paths
            .corr_project_dir(db.project_id())
            .join("corr_dense.tsv"),
        "gene_id\tg1\ng1\t1\n",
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
fn correlation_manifest_waits_for_capacity_and_rollback_releases_it_with_the_generation()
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
    let manifest_path = paths.manifest_path("corr", db.project_id());
    let payload = paths
        .corr_project_dir(db.project_id())
        .join("corr_dense.tsv");
    let pool = resources.pool().clone();
    let held_bytes = resources.limits().memory_bytes - INSPECTION_MEMORY_BYTES;
    let held = hold_memory(&resources, &paths.root, held_bytes)?;
    let owned = lease.database();
    let worker_paths = paths.clone();
    let worker = AdmissionWorker::spawn(move || {
        let admitted = admit_fixture(&resources, &owned, &mut generation, &worker_paths, &request)?;
        Ok((admitted, generation, request))
    });
    worker.wait_blocked_by(&pool, &held)?;
    assert!(!manifest_path.exists());
    drop(held);
    let (admitted, mut generation, request) = worker.finish()?;
    assert_eq!(pool.snapshot()?.reservations.len(), 1);
    let owned = lease.database();
    let fence = &owned.job_fence();
    let mut outputs = vec![(ArtifactKind::CorrDense, payload)];
    let mut witnesses = crate::test_support::analysis_witnesses(&outputs, fence)?;
    request.write_manifest(
        StageManifest::completed("corr", db.project_id(), String::new()),
        &mut outputs,
        &mut witnesses,
        (ArtifactKind::Manifest.as_str(), &manifest_path),
        Some(admitted.max_json_bytes),
        fence,
    )?;
    let records =
        crate::analysis::prepare_analysis_artifacts(&admitted.db, &outputs, witnesses, fence)?;
    drop(admitted);
    assert_eq!(
        pool.snapshot()?.reservations.len(),
        1,
        "the generation owns the lifetime claim"
    );
    let failed = Publication::new(&mut generation, &request.request, &request.inputs).commit(
        &records,
        &Fence::never(),
        |_| Ok(()),
        |_, ()| Err(InjectedRollback.into()),
    );
    assert!(failed.unwrap_err().is::<InjectedRollback>());
    assert_eq!(
        pool.snapshot()?.reservations.len(),
        1,
        "rollback retains the claim until decoded generation data is dropped"
    );
    drop(generation);
    assert!(pool.snapshot()?.reservations.is_empty());
    assert!(
        db.generation_head(OutputGroup::Corr, db.project_id())?
            .is_none()
    );
    lease.finish(JobOutcome::Failed, None)?;
    Ok(())
}

mod views;
