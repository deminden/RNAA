//! Execution waits own no partial claims and fence inputs before publication.
use super::*;
use crate::test_support::{
    AdmissionWorker, analysis_job, block_memory, correlation_request, project_fixture,
};
use rnaa_stages::{
    analysis_request::{AnalysisRequest, CorrOptions},
    corr::preflight_adjustment,
};
use rnaa_storage::{
    Database, Fence, ProjectConfig, ProjectPaths,
    config::Adjustment,
    error::{Condition, condition},
    jobs::{JobOutcome, JobStage},
};
use std::fs;

const MATRIX: &str = "gene_id\tA\tB\tC\tD\ng1\t1\t3\t5\t8\ng2\t4\t2\t1\t3\n";
const SHEET: &str = "sample_id\tcondition\nA\tx\nB\tx\nC\ty\nD\ty\n";

fn residualization_project(
    configure: impl FnOnce(&mut ProjectConfig),
) -> Result<(tempfile::TempDir, ProjectPaths, Database, ProjectConfig)> {
    let project = project_fixture(|config| {
        config.corr.adjust = Adjustment::Residualize;
        config.corr.model = "~ condition".into();
        configure(config);
    })?;
    fs::write(project.0.path().join("matrix.tsv"), MATRIX)?;
    fs::write(project.0.path().join("samples.tsv"), SHEET)?;
    Ok(project)
}

fn freeze(request: AnalysisRequest<CorrOptions>, root: &Path) -> Result<FrozenCorrelationRequest> {
    request.freeze_checked(&root.join("request.json"), 1024 * 1024, &Fence::never())
}

#[test]
fn adjustment_waits_without_partial_claims_and_rechecks_frozen_inputs() -> Result<()> {
    for mode in [
        "cancel",
        "matrix",
        "metadata",
        "success",
        "matrix-before-plan",
    ] {
        let (root, paths, db, config) = residualization_project(|config| {
            config.corr.geneset = "all".parse().unwrap();
        })?;
        let matrix = root.path().join("matrix.tsv");
        let sheet = root.path().join("samples.tsv");
        let output = paths.corr_dir.join("adjusted_matrix.h5");
        let model_output = paths.corr_dir.join("model_design.json");
        fs::write(&output, "previous matrix")?;
        fs::write(&model_output, "previous model")?;
        let request = correlation_request(&matrix, &sheet, &config)?;
        let plan = preflight_adjustment(
            &rnaa_storage::ManifestArtifact::snapshot("MATRIX", &matrix)?,
            &sheet,
            request.correlation_design(),
            &config.metadata,
            &Fence::never(),
        )?;
        let request = freeze(request, root.path())?;
        let (mut lease, resources) = analysis_job(&paths, &db, &config, JobStage::Corr)?;
        let owned = lease.database();
        let pool = resources.pool().clone();
        let held = block_memory(
            &resources,
            root.path(),
            plan.memory_bytes() + request.decoded_memory_bytes(),
        )?;
        let worker_paths = paths.clone();
        let worker_matrix = matrix.clone();
        let worker_sheet = sheet.clone();
        if mode == "matrix-before-plan" {
            fs::write(&matrix, MATRIX.replace("5\t8", "9\t8"))?;
        }
        let worker = AdmissionWorker::spawn(move || {
            adjust(
                ProjectCtx::new(&worker_paths, &owned, &config)
                    .with_execution(&resources, &Fence::from_env(&|| owned.check_job_now())),
                &worker_matrix,
                &worker_sheet,
                &request,
                0,
            )
        });
        if mode == "matrix-before-plan" {
            let error = worker.finish().unwrap_err();
            assert_eq!(
                condition(&error),
                Some(Condition::InputChanged),
                "{error:#}"
            );
            assert_eq!(fs::read(&output)?, b"previous matrix");
            assert_eq!(fs::read(&model_output)?, b"previous model");
            assert_eq!(pool.snapshot()?.reservations, [held.snapshot().clone()]);
            drop(held);
            assert!(pool.snapshot()?.reservations.is_empty());
            lease.finish(JobOutcome::Failed, None)?;
            continue;
        }
        worker.wait_blocked_by(&pool, &held)?;
        let event = db
            .list_events(100)?
            .into_iter()
            .find(|event| event.message == "adjustment resources planned")
            .context("adjustment must finish planning before waiting for execution")?;
        assert_eq!(
            event.context["output_bytes"].as_u64(),
            Some(plan.output_bytes())
        );
        let model_bytes = event.context["model_output_bytes"].as_u64().unwrap();
        assert!(model_bytes > 0);
        assert_eq!(
            model_bytes + event.context["matrix_output_bytes"].as_u64().unwrap(),
            plan.output_bytes()
        );
        assert_eq!(fs::read(&output)?, b"previous matrix");
        match mode {
            "cancel" => {
                assert!(db.cancel_job(lease.attempt_id())?);
            }
            "matrix" => fs::write(&matrix, MATRIX.replace("5\t8", "9\t8"))?,
            "metadata" => fs::write(&sheet, SHEET.replace("A\tx", "A\ty"))?,
            _ => {}
        }
        drop(held);
        let result = worker.finish();
        if mode == "success" {
            let (adjusted, degrees) = result?;
            assert_eq!(degrees, Some(1));
            assert_eq!(adjusted, output);
            assert_ne!(fs::read(&output)?, b"previous matrix");
        } else {
            let error = result.unwrap_err();
            let expected = if mode == "cancel" {
                Condition::Cancelled
            } else {
                Condition::InputChanged
            };
            assert_eq!(condition(&error), Some(expected), "{mode}: {error:#}");
            assert_eq!(fs::read(&output)?, b"previous matrix");
            assert_eq!(fs::read(&model_output)?, b"previous model");
        }
        assert!(pool.snapshot()?.reservations.is_empty());
        lease.finish(JobOutcome::Failed, None)?;
    }
    Ok(())
}

#[test]
fn adjustment_reserves_output_disk_before_replacing_either_file() -> Result<()> {
    let (root, paths, db, config) = residualization_project(|config| {
        config.resources.disk_headroom_mb = 1_000_000_000;
        config.resources.wait_seconds = 1;
    })?;
    let matrix = root.path().join("matrix.tsv");
    let sheet = root.path().join("samples.tsv");
    for name in ["adjusted_matrix.h5", "model_design.json"] {
        fs::write(paths.corr_dir.join(name), "previous")?;
    }
    let request = freeze(correlation_request(&matrix, &sheet, &config)?, root.path())?;
    let (mut lease, resources) = analysis_job(&paths, &db, &config, JobStage::Corr)?;
    let owned = lease.database();
    let error = adjust(
        ProjectCtx::new(&paths, &owned, &config)
            .with_execution(&resources, &Fence::from_env(&|| owned.check_job_now())),
        &matrix,
        &sheet,
        &request,
        0,
    )
    .unwrap_err();
    assert_eq!(
        condition(&error),
        Some(Condition::ResourceRefused),
        "{error:#}"
    );
    assert!(resources.pool().snapshot()?.reservations.is_empty());
    for name in ["adjusted_matrix.h5", "model_design.json"] {
        assert_eq!(fs::read(paths.corr_dir.join(name))?, b"previous");
    }
    lease.finish(JobOutcome::Failed, None)?;
    Ok(())
}
