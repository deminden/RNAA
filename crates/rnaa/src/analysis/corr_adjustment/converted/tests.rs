//! The normal correlation adjustment path, including real shared-capacity waits.
use anyhow::{Context, Result, bail};
#[path = "../../../../../rnaa-stages/tests/scientific_representation_inputs/fixture.rs"]
mod fixture;
use fixture::Fixture;
use rnaa_core::{
    ProjectConfig, ProjectPaths,
    jobs::{JobLease, JobOutcome},
    resources::{Admission, ExecutionResources, ReservationOwner, ResourceRequest},
};
use rnaa_stages::{
    analysis_request::correlation_request,
    corr::{
        adjust_matrix_with_plan_checked, preflight_adjustment_checked,
        preflight_adjustment_read_source_checked,
    },
    format_conversion::projection,
    matrix_source::MatrixSource,
};
use std::{
    fs,
    path::Path,
    thread,
    time::{Duration, Instant},
};
mod blob;

fn config(f: &Fixture) -> ProjectConfig {
    let mut config = ProjectConfig::default();
    config.corr.adjust = "none".into();
    config.corr.geneset = "all".into();
    config.resources.cpu_threads = 2;
    config.resources.memory_mb = 1024;
    config.resources.disk_headroom_mb = 0;
    config.resources.wait_seconds = 15;
    config.resources.pool_root = f.root.path().join("pool").display().to_string();
    config
}
fn output(f: &Fixture, name: &str) -> Result<ProjectPaths> {
    let mut paths = ProjectPaths::new(f.root.path().join(name));
    // Like an active generation, redirect only output directories while the
    // resource/catalog project root remains the actual owning database root.
    paths.root = f.root.path().into();
    fs::create_dir_all(&paths.corr_dir)?;
    Ok(paths)
}
fn resources(f: &Fixture, config: &ProjectConfig, attempt: &str) -> Result<ExecutionResources> {
    ExecutionResources::open(
        &config.resources,
        ReservationOwner {
            project_root: f.root.path().canonicalize()?,
            attempt_id: attempt.into(),
            stage: "corr".into(),
            run_accession: None,
        },
    )
}

#[test]
fn ordinary_adjustment_selects_local_and_shared_conversions_without_rekeying_science() -> Result<()>
{
    for shared in [false, true] {
        for residualize in [false, true] {
            let f = Fixture::new(false, shared)?;
            let mut config = config(&f);
            if residualize {
                config.corr.adjust = "residualize".into();
                config.corr.model = "~ condition".into();
            }
            let paths = output(&f, "current")?;
            let previous = output(&f, "previous")?;
            let request =
                correlation_request(Path::new(&f.original.path), &f.sheet, None, &config, None)?;
            let digest = request.request.digest()?;
            let baseline = preflight_adjustment_checked(
                &f.plain,
                &f.sheet,
                request.correlation_design(),
                &config.metadata,
                &|| Ok(()),
            )?;
            adjust_matrix_with_plan_checked(
                &baseline,
                request.correlation_design(),
                &config.metadata,
                &previous,
                &|| Ok(()),
            )?;
            let prepare = f.resources.reserve(
                "freeze-request",
                ResourceRequest {
                    cpu_threads: 1,
                    memory_bytes: 128 * 1024 * 1024,
                    disks: vec![rnaa_core::resources::DiskRequest {
                        path: f.root.path().into(),
                        bytes: 1024 * 1024,
                    }],
                },
                &|| Ok(()),
            )?;
            let frozen = request.freeze_checked(
                &f.root.path().join("request.json"),
                1024 * 1024,
                &|| Ok(()),
            )?;
            drop(prepare);
            let mut lease = JobLease::try_acquire(&f.db, "corr", None, &[])?
                .context("analysis lease missing")?;
            let resources = resources(&f, &config, lease.attempt_id())?;
            let adjusted = crate::analysis::corr_adjustment::adjust_frozen(
                &resources,
                Path::new(&f.original.path),
                &f.sheet,
                &frozen,
                &config.metadata,
                &paths,
                &lease.database(),
            )?;
            assert_eq!(
                fs::read(adjusted.matrix_path)?,
                fs::read(previous.corr_dir.join("adjusted_matrix.h5"))?
            );
            assert!(adjusted.genes.is_empty() && adjusted.samples.is_empty());
            assert_eq!(frozen.digest(), digest);
            assert!(f.original.matches_file()?);
            let events = f.db.list_events(100)?;
            let event = events
                .iter()
                .find(|event| event.message == "converted adjustment resources admitted")
                .context("normal adjustment did not consume its converted view")?;
            assert_eq!(
                event.context["conversion"]["operation_id"],
                f.choice.operation_id()
            );
            assert_eq!(f.resources.pool().snapshot()?.memory_bytes, 0);
            frozen.remove_checked(&|| Ok(()))?;
            lease.finish(JobOutcome::Succeeded, None)?;
        }
    }
    Ok(())
}

#[test]
fn converted_adjustment_capacity_wait_releases_full_claims_and_revalidates_or_cancels() -> Result<()>
{
    for mode in ["success", "cancel", "source"] {
        let f = Fixture::new(false, true)?;
        let config = config(&f);
        let paths = output(&f, "current")?;
        let destination = paths.corr_dir.join("adjusted_matrix.h5");
        fs::write(&destination, b"previous matrix")?;
        let request =
            correlation_request(Path::new(&f.original.path), &f.sheet, None, &config, None)?;
        let plan = f.with_view(projection::request(&f.choice)?, |view| {
            preflight_adjustment_read_source_checked(
                MatrixSource::Converted(view),
                &f.sheet,
                None,
                &config.metadata,
                &|| Ok(()),
            )
        })?;
        let metadata =
            f.db.representation_read_metadata_plan()?
                .context("fixture metadata missing")?;
        let complete = metadata.with_work(plan.execution_request(&paths)?)?;
        let mut lease =
            JobLease::try_acquire(&f.db, "corr", None, &[])?.context("analysis lease missing")?;
        let resources = resources(&f, &config, lease.attempt_id())?;
        let held_bytes = resources.limits().memory_bytes - complete.memory_bytes + 1;
        let owner = ReservationOwner {
            project_root: f.root.path().canonicalize()?,
            attempt_id: "converted-test-blocker".into(),
            stage: "test-blocker".into(),
            run_accession: None,
        };
        let held = match resources.pool().try_reserve(
            resources.limits(),
            owner,
            ResourceRequest {
                memory_bytes: held_bytes,
                ..Default::default()
            },
        )? {
            Admission::Granted(work) => work,
            Admission::Wait(reason) => bail!("unexpected fixture blocker contention {reason:?}"),
        };
        let db = lease.database();
        let worker_paths = paths.clone();
        let matrix = f.original.path.clone();
        let sheet = f.sheet.clone();
        let worker = thread::spawn(move || {
            crate::analysis::corr_adjustment::adjust(
                &resources,
                Path::new(&matrix),
                &sheet,
                &request,
                &config.metadata,
                &worker_paths,
                &db,
            )
        });
        let started = Instant::now();
        loop {
            let planned =
                f.db.list_events(100)?
                    .iter()
                    .any(|event| event.message == "converted adjustment resources planned");
            let snapshot = f.resources.pool().snapshot()?;
            if planned
                && snapshot.cpu_threads == 0
                && snapshot.reservations.len() == 2
                && snapshot.memory_bytes > held_bytes
                && snapshot.memory_bytes - held_bytes < 2 * 1024 * 1024
            {
                break;
            }
            assert!(
                !worker.is_finished(),
                "adjustment exited before its confirmed capacity wait"
            );
            assert!(
                started.elapsed() < Duration::from_secs(10),
                "converted adjustment did not reach its real capacity wait"
            );
            thread::sleep(Duration::from_millis(10));
        }
        assert_eq!(fs::read(&destination)?, b"previous matrix");
        // A dropped decoder must not retain shared blob exclusion during its
        // compute-capacity wait. Acquire a genuine exclusive OS lock as proof.
        let lock = fs::File::open(
            f.root
                .path()
                .join("shared/.locks")
                .join(format!("{}.lock", f.choice.physical().checksum)),
        )?;
        lock.try_lock()?;
        drop(lock);
        match mode {
            "cancel" => {
                assert!(f.db.cancel_job(lease.attempt_id())?);
            }
            "source" => {
                let data = fs::read_to_string(&f.original.path)?;
                fs::write(&f.original.path, data.replace("1e-300", "2e-300"))?;
            }
            _ => {}
        }
        drop(held);
        let started = Instant::now();
        while !worker.is_finished() {
            assert!(started.elapsed() < Duration::from_secs(10));
            thread::sleep(Duration::from_millis(10));
        }
        let result = worker.join().expect("adjustment worker panicked");
        if mode == "success" {
            result?;
            assert_ne!(fs::read(&destination)?, b"previous matrix");
        } else {
            assert!(result.is_err());
            assert_eq!(fs::read(&destination)?, b"previous matrix");
        }
        assert!(f.resources.pool().snapshot()?.reservations.is_empty());
        lease.finish(
            if mode == "success" {
                JobOutcome::Succeeded
            } else {
                JobOutcome::Failed
            },
            None,
        )?;
    }
    Ok(())
}
