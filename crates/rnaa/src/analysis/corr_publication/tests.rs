use super::*;
use crate::{
    analysis::publication::{Admitted, INSPECTION_MEMORY_BYTES, Shared, admit},
    context::ProjectCtx,
    test_support::{
        AdmissionWorker, InjectedRollback, analysis_job, change_catalog_missing_values,
        correlation_request, hold_memory, project_fixture, write_fixture_manifest,
    },
};
use anyhow::Result;
use rnaa_stages::analysis_request::{AnalysisRequest, CorrOptions};
use rnaa_storage::{
    Database, Fence, ProjectConfig, ProjectPaths,
    cohorts::CohortSnapshot,
    error::{Condition, condition},
    generations::{Generation, OutputGroup},
    jobs::{JobLease, JobOutcome, JobStage},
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
    admit(
        ProjectCtx::new(paths, db, &config).with_execution(resources, &fence),
        generation,
        &frozen,
        &CohortSnapshot::capture(db)?.0,
        Shared::default(),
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
    let original = fs::read(&manifest)?;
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
    write_fixture_manifest(
        &output_paths.manifest_path("corr", db.project_id()),
        "corr",
        "original",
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
        let manifest = paths.manifest_path("corr", db.project_id());
        let mut metadata: rnaa_storage::StageManifest =
            serde_json::from_slice(&fs::read(&manifest)?)?;
        // The final reservation must exceed the inspection allowance.
        metadata.notes.push("x".repeat(192 * 1024));
        write_json_pretty(&manifest, &metadata)?;
        let pool = resources.pool().clone();
        let held_bytes = resources.limits().memory_bytes - INSPECTION_MEMORY_BYTES;
        let held = hold_memory(&resources, &paths.root, held_bytes)?;
        let owned = lease.database();
        let worker_paths = paths.clone();
        let worker = AdmissionWorker::spawn(move || {
            let result =
                admit_fixture(&resources, &owned, &mut generation, &worker_paths, &request);
            Ok((result, generation, request))
        });
        worker.wait_blocked_by(&pool, &held)?;
        match mode {
            "cancel" => {
                assert!(db.cancel_job(lease.attempt_id())?);
            }
            "file" => {
                let text = fs::read_to_string(&manifest)?.replace("original", "modified");
                fs::write(manifest, text)?;
            }
            "catalog" => change_catalog_missing_values(&db, &paths.config_path)?,
            _ => {}
        }
        drop(held);
        let (result, mut generation, request) = worker.finish()?;
        if mode == "success" {
            let admitted = result?;
            assert_eq!(pool.snapshot()?.reservations.len(), 1);
            drop(admitted);
            assert_eq!(
                pool.snapshot()?.reservations.len(),
                1,
                "the generation owns the lifetime claim"
            );
            let outputs = [
                paths
                    .corr_project_dir(db.project_id())
                    .join("corr_dense.tsv"),
                paths.manifest_path("corr", db.project_id()),
            ];
            let records = crate::analysis::prepare_analysis_artifacts(
                &lease.database(),
                &[
                    (
                        rnaa_storage::model::ArtifactKind::CorrDense,
                        outputs[0].clone(),
                    ),
                    (
                        rnaa_storage::model::ArtifactKind::Manifest,
                        outputs[1].clone(),
                    ),
                ],
                &Default::default(),
                &Fence::from_env(&|| lease.database().check_job_now()),
            )?;
            generation.seal_prepared_request(
                &request.request,
                &request.inputs,
                &records,
                None,
                &Fence::never(),
            )?;
            let failed: Result<()> = generation.commit(&records, |_| Err(InjectedRollback.into()));
            assert!(failed.unwrap_err().is::<InjectedRollback>());
            assert_eq!(
                pool.snapshot()?.reservations.len(),
                1,
                "rollback retains the claim until decoded generation data is dropped"
            );
        } else {
            let error = result.err().expect("admission should fail");
            assert_eq!(
                condition(&error),
                Some(if mode == "cancel" {
                    Condition::Cancelled
                } else {
                    Condition::InputChanged
                })
            );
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
