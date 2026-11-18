//! Execution waits own no partial claims and fence inputs before publication.
use super::*;
use rnaa_core::{
    ProjectConfig,
    jobs::{JobLease, JobOutcome},
    resources::{Admission, ReservationOwner, ResourcePool},
};
use rnaa_stages::analysis_request::correlation_request;
use rnaa_stages::corr::preflight_adjustment_checked;
use std::{
    fs, thread,
    time::{Duration, Instant},
};

const MATRIX: &str = "gene_id\tA\tB\tC\tD\ng1\t1\t3\t5\t8\ng2\t4\t2\t1\t3\n";
const SHEET: &str = "sample_id\tcondition\nA\tx\nB\tx\nC\ty\nD\ty\n";

#[test]
fn adjustment_waits_without_partial_claims_and_rechecks_frozen_inputs() -> Result<()> {
    for mode in [
        "cancel",
        "matrix",
        "metadata",
        "success",
        "matrix-before-plan",
    ] {
        let root = tempfile::tempdir()?;
        let paths = ProjectPaths::new(root.path());
        fs::create_dir_all(&paths.corr_dir)?;
        let mut config = ProjectConfig::default();
        config.corr.adjust = "residualize".into();
        config.corr.model = "~ condition".into();
        config.corr.geneset = "all".into();
        config.resources.cpu_threads = 1;
        config.resources.memory_mb = 256;
        config.resources.disk_headroom_mb = 0;
        config.resources.wait_seconds = 15;
        config.resources.pool_root = root.path().join("pool").display().to_string();
        config.save(&paths.config_path)?;
        let db = Database::create(root.path(), &config)?;
        let matrix = root.path().join("matrix.tsv");
        let sheet = root.path().join("samples.tsv");
        fs::write(&matrix, MATRIX)?;
        fs::write(&sheet, SHEET)?;
        let output = paths.corr_dir.join("adjusted_matrix.h5");
        let model_output = paths.corr_dir.join("model_design.json");
        fs::write(&output, "previous matrix")?;
        fs::write(&model_output, "previous model")?;
        let request = correlation_request(&matrix, &sheet, None, &config, None)?;
        let plan = preflight_adjustment_checked(
            &matrix,
            &sheet,
            request.correlation_design(),
            &config.metadata,
            &|| Ok(()),
        )?;
        let mut lease =
            JobLease::try_acquire(&db, rnaa_core::jobs::JobStage::Corr, None, &[])?.unwrap();
        let owned = lease.database();
        let resources = ExecutionResources::open(
            &config.resources,
            ReservationOwner {
                project_root: fs::canonicalize(root.path())?,
                attempt_id: lease.attempt_id().into(),
                stage: "corr".into(),
                run_accession: None,
            },
        )?;
        let pool = ResourcePool::open(Path::new(&config.resources.pool_root))?;
        let held_bytes = resources.limits().memory_bytes - plan.memory_bytes() + 1;
        let held = match pool.try_reserve(
            resources.limits(),
            ReservationOwner {
                project_root: root.path().into(),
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
            Admission::Wait(reason) => anyhow::bail!("unexpected blocker contention: {reason:?}"),
        };
        let worker_paths = paths.clone();
        let worker_matrix = matrix.clone();
        let worker_sheet = sheet.clone();
        if mode == "matrix-before-plan" {
            fs::write(&matrix, MATRIX.replace("5\t8", "9\t8"))?;
        }
        let worker = thread::spawn(move || {
            adjust(
                &resources,
                &worker_matrix,
                &worker_sheet,
                &request,
                &config.metadata,
                &worker_paths,
                &owned,
            )
        });
        if mode == "matrix-before-plan" {
            let start = Instant::now();
            while !worker.is_finished() {
                assert!(start.elapsed() < Duration::from_secs(10));
                rnaa_runtime::test_wait::poll();
            }
            let error = worker.join().unwrap().unwrap_err();
            assert!(
                format!("{error:#}").contains("matrix differs from its frozen analysis request")
            );
            assert_eq!(fs::read(&output)?, b"previous matrix");
            assert_eq!(fs::read(&model_output)?, b"previous model");
            assert_eq!(pool.snapshot()?.reservations.len(), 1);
            assert_eq!(pool.snapshot()?.cpu_threads, 0);
            drop(held);
            assert!(pool.snapshot()?.reservations.is_empty());
            lease.finish(JobOutcome::Failed, None)?;
            continue;
        }
        let start = Instant::now();
        loop {
            let events = db.list_events(100)?;
            let planned = events
                .iter()
                .find(|event| event.message == "adjustment resources planned");
            if let Some(event) = planned
                && pool.snapshot()?.reservations.len() == 1
            {
                assert_eq!(
                    event.context["output_bytes"].as_u64(),
                    Some(plan.output_bytes())
                );
                assert!(event.context["model_output_bytes"].as_u64().unwrap() > 0);
                assert_eq!(
                    event.context["model_output_bytes"].as_u64().unwrap()
                        + event.context["matrix_output_bytes"].as_u64().unwrap(),
                    plan.output_bytes()
                );
                break;
            }
            assert!(
                !worker.is_finished(),
                "adjustment ended before its confirmed capacity wait"
            );
            assert!(start.elapsed() < Duration::from_secs(5));
            rnaa_runtime::test_wait::poll();
        }
        assert!(!worker.is_finished());
        assert_eq!(pool.snapshot()?.cpu_threads, 0);
        assert_eq!(pool.snapshot()?.memory_bytes, held_bytes);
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
        let start = Instant::now();
        while !worker.is_finished() {
            assert!(start.elapsed() < Duration::from_secs(10));
            rnaa_runtime::test_wait::poll();
        }
        let result = worker.join().unwrap();
        if mode == "success" {
            let adjusted = result?;
            assert_eq!(adjusted.matrix_path, output);
            assert!(adjusted.genes.is_empty() && adjusted.samples.is_empty());
            assert_ne!(fs::read(&output)?, b"previous matrix");
        } else {
            assert!(result.is_err(), "{mode}");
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
    let root = tempfile::tempdir()?;
    let paths = ProjectPaths::new(root.path());
    fs::create_dir_all(&paths.corr_dir)?;
    let mut config = ProjectConfig::default();
    config.corr.adjust = "residualize".into();
    config.corr.model = "~ condition".into();
    config.resources.cpu_threads = 1;
    config.resources.memory_mb = 256;
    config.resources.disk_headroom_mb = 1_000_000_000;
    config.resources.wait_seconds = 1;
    config.resources.pool_root = root.path().join("pool").display().to_string();
    config.save(&paths.config_path)?;
    let db = Database::create(root.path(), &config)?;
    let matrix = root.path().join("matrix.tsv");
    let sheet = root.path().join("samples.tsv");
    fs::write(&matrix, MATRIX)?;
    fs::write(&sheet, SHEET)?;
    for name in ["adjusted_matrix.h5", "model_design.json"] {
        fs::write(paths.corr_dir.join(name), "previous")?;
    }
    let request = correlation_request(&matrix, &sheet, None, &config, None)?;
    let mut lease =
        JobLease::try_acquire(&db, rnaa_core::jobs::JobStage::Corr, None, &[])?.unwrap();
    let owned = lease.database();
    let resources = ExecutionResources::open(
        &config.resources,
        ReservationOwner {
            project_root: fs::canonicalize(root.path())?,
            attempt_id: lease.attempt_id().into(),
            stage: "corr".into(),
            run_accession: None,
        },
    )?;
    let error = adjust(
        &resources,
        &matrix,
        &sheet,
        &request,
        &config.metadata,
        &paths,
        &owned,
    )
    .unwrap_err();
    assert!(format!("{error:#}").contains("disk"));
    assert!(resources.pool().snapshot()?.reservations.is_empty());
    for name in ["adjusted_matrix.h5", "model_design.json"] {
        assert_eq!(fs::read(paths.corr_dir.join(name))?, b"previous");
    }
    lease.finish(JobOutcome::Failed, None)?;
    Ok(())
}
