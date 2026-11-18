//! Real production callers exercise both two- and three-phase input admission.
mod readmission;
use crate::analysis::representation_fixture::Fixture;
use anyhow::{Context, Result, bail};
use rnaa_core::{
    ManifestArtifact, ProjectConfig, ProjectPaths,
    jobs::{JobLease, JobOutcome},
    resources::{
        Admission, ExecutionResources, ReservationOwner, ResourceRequest, ResourceReservation,
    },
};
use rnaa_stages::analysis_request::{FrozenCorrelationRequest, correlation_request};
use std::{
    fs,
    path::Path,
    thread,
    time::{Duration, Instant},
};

fn setup(f: &Fixture, seconds: u64) -> Result<(ProjectConfig, ProjectPaths)> {
    let mut config = ProjectConfig::default();
    config.corr.adjust = "residualize".into();
    config.corr.model = "~ condition".into();
    config.corr.geneset = "all".into();
    config.resources.cpu_threads = 2;
    config.resources.memory_mb = 1024;
    config.resources.disk_headroom_mb = 0;
    config.resources.wait_seconds = seconds;
    config.resources.pool_root = f.root.path().join("pool").display().to_string();
    let paths = ProjectPaths::new(f.root.path());
    fs::create_dir_all(&paths.corr_dir)?;
    fs::create_dir_all(&paths.support_dir)?;
    config.save(&paths.config_path)?;
    f.db.set_project_config(&config)?;
    Ok((config, paths))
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
fn planned(f: &Fixture) -> Result<Vec<rnaa_core::model::EventRecord>> {
    Ok(f.db
        .list_events(1000)?
        .into_iter()
        .filter(|event| {
            event.message == "converted input resources planned"
                && event.context["phase"] == "model"
        })
        .collect())
}
fn prepare(
    ctx: crate::context::StageCtx<'_>,
    resources: &ExecutionResources,
    matrix: &Path,
    sheet: &Path,
    attempt: &str,
    destination: &Path,
) -> Result<FrozenCorrelationRequest> {
    let crate::context::StageCtx { paths, db, config } = ctx;
    crate::analysis::corr_preparation::Inputs {
        attempt,
        matrix,
        sheet,
        annotation: None,
        config,
        modules: None,
        matrix_bytes: Some(fs::metadata(matrix)?.len()),
        source_bytes: fs::metadata(sheet)?.len(),
    }
    .prepare(resources, db, paths)?
    .freeze(destination)
}

/// Measure the actual production request rather than duplicating its estimate.
fn probe(f: &Fixture, config: &ProjectConfig, paths: &ProjectPaths) -> Result<(u64, String)> {
    let mut lease = JobLease::try_acquire(&f.db, rnaa_core::jobs::JobStage::Corr, None, &[])?
        .context("probe lease missing")?;
    let resources = resources(f, config, lease.attempt_id())?;
    // Existing input-contract v1 includes the basename. Compare independent
    // original bytes at another location without silently changing that key.
    let baseline_dir = f.root.path().join("independent-baseline");
    fs::create_dir_all(&baseline_dir)?;
    let baseline = baseline_dir.join(
        Path::new(&f.original.path)
            .file_name()
            .context("original basename missing")?,
    );
    fs::write(&baseline, fs::read(&f.plain)?)?;
    let expected = correlation_request(&baseline, &f.sheet, None, config, None)?
        .request
        .digest()?;
    f.with_view(
        rnaa_stages::format_conversion::projection::request(&f.choice)?,
        |view| {
            let reader = rnaa_stages::matrix_source::ScientificMatrixReader::open(
                rnaa_stages::matrix_source::MatrixSource::Converted(view),
                &|| Ok(()),
            )?;
            assert_eq!(reader.columns(&|| Ok(()))?, ["S1", "S2", "S3", "S4"]);
            reader.finish(&|| Ok(()))
        },
    )?;
    let prepared = crate::analysis::corr_preparation::Inputs {
        attempt: lease.attempt_id(),
        matrix: Path::new(&f.original.path),
        sheet: &f.sheet,
        annotation: None,
        config,
        modules: None,
        matrix_bytes: Some(f.original.bytes),
        source_bytes: fs::metadata(&f.sheet)?.len(),
    }
    .prepare(&resources, &lease.database(), paths)?;
    assert_eq!(prepared.request.request.digest()?, expected);
    assert_eq!(
        prepared
            .request
            .inputs
            .iter()
            .find(|input| input.kind == "MATRIX")
            .context("logical matrix missing")?
            .path,
        f.original.path
    );
    let complete = planned(f)?
        .last()
        .context("model request not recorded")?
        .context["memory_bytes"]
        .as_u64()
        .context("model memory missing")?;
    let snapshot = f.resources.pool().snapshot()?;
    assert_eq!(snapshot.cpu_threads, 1);
    assert_eq!(snapshot.reservations.len(), 1);
    assert!(
        snapshot.memory_bytes > 0 && snapshot.memory_bytes < complete,
        "returned model must remain admitted after decoder/proof capacity is released"
    );
    let lock = blob(f)?;
    lock.try_lock()?;
    drop(lock);
    let frozen = prepared.freeze(&f.root.path().join("probe-request.json"))?;
    assert_eq!(frozen.digest(), expected);
    assert!(f.resources.pool().snapshot()?.reservations.is_empty());
    frozen.remove_checked(&|| Ok(()))?;
    lease.finish(JobOutcome::Succeeded, None)?;
    Ok((complete, expected))
}
fn blocker(
    f: &Fixture,
    resources: &ExecutionResources,
    complete: u64,
) -> Result<(ResourceReservation, u64)> {
    let bytes = resources
        .limits()
        .memory_bytes
        .checked_sub(complete)
        .context("probe exceeds fixture pool")?
        + 1;
    match resources.pool().try_reserve(
        resources.limits(),
        ReservationOwner {
            project_root: f.root.path().canonicalize()?,
            attempt_id: "converted-matrix-blocker".into(),
            stage: "blocker".into(),
            run_accession: None,
        },
        ResourceRequest {
            memory_bytes: bytes,
            ..Default::default()
        },
    )? {
        Admission::Granted(work) => Ok((work, bytes)),
        Admission::Wait(reason) => bail!("unexpected blocker contention {reason:?}"),
    }
}
fn blob(f: &Fixture) -> Result<fs::File> {
    Ok(fs::File::open(
        f.root
            .path()
            .join("shared/.locks")
            .join(format!("{}.lock", f.choice.physical().checksum)),
    )?)
}
fn await_capacity<T>(
    f: &Fixture,
    worker: &thread::JoinHandle<T>,
    before: usize,
    held: u64,
) -> Result<()> {
    let started = Instant::now();
    loop {
        let snapshot = f.resources.pool().snapshot()?;
        if planned(f)?.len() > before
            && snapshot.cpu_threads == 0
            && snapshot.reservations.len() == 2
            && snapshot.memory_bytes > held
            && snapshot.memory_bytes - held < 8 * 1024 * 1024
        {
            return Ok(());
        }
        assert!(
            !worker.is_finished(),
            "model exited before confirmed execution-capacity wait"
        );
        assert!(
            started.elapsed() < Duration::from_secs(10),
            "model never released full work before waiting"
        );
        rnaa_runtime::test_wait::poll();
    }
}
fn await_end<T>(worker: &thread::JoinHandle<T>, maximum: Duration) {
    let started = Instant::now();
    while !worker.is_finished() {
        assert!(
            started.elapsed() < maximum,
            "converted input worker did not finish by its deadline"
        );
        rnaa_runtime::test_wait::poll();
    }
}

#[test]
fn model_capacity_wait_releases_decoder_and_rebuilds_all_inputs_or_cancels() -> Result<()> {
    for mode in ["success", "cancel", "matrix", "metadata"] {
        let f = Fixture::new(false, true)?;
        let (config, paths) = setup(&f, 15)?;
        let (complete, expected) = probe(&f, &config, &paths)?;
        let before = planned(&f)?.len();
        let mut lease = JobLease::try_acquire(&f.db, rnaa_core::jobs::JobStage::Corr, None, &[])?
            .context("worker lease missing")?;
        let resources = resources(&f, &config, lease.attempt_id())?;
        let (held, held_bytes) = blocker(&f, &resources, complete)?;
        let destination = f.root.path().join("request.json");
        fs::write(&destination, b"previous request")?;
        let db = lease.database();
        let attempt = lease.attempt_id().to_owned();
        let matrix = f.original.path.clone();
        let sheet = f.sheet.clone();
        let output = destination.clone();
        let worker = thread::spawn(move || {
            prepare(
                crate::context::StageCtx::new(&paths, &db, &config),
                &resources,
                Path::new(&matrix),
                &sheet,
                &attempt,
                &output,
            )
        });
        await_capacity(&f, &worker, before, held_bytes)?;
        let lock = blob(&f)?;
        lock.try_lock()?;
        drop(lock);
        assert_eq!(fs::read(&destination)?, b"previous request");
        match mode {
            "cancel" => assert!(f.db.cancel_job(lease.attempt_id())?),
            "matrix" => fs::write(
                &f.original.path,
                fs::read_to_string(&f.original.path)?.replace("1e-300", "2e-300"),
            )?,
            "metadata" => fs::write(
                &f.sheet,
                fs::read_to_string(&f.sheet)?.replace("S1\tA", "S1\tB"),
            )?,
            _ => {}
        }
        drop(held);
        await_end(&worker, Duration::from_secs(10));
        let result = worker.join().expect("model worker panicked");
        if mode == "success" {
            let frozen = result?;
            assert_eq!(frozen.digest(), expected);
            assert_ne!(fs::read(&destination)?, b"previous request");
            frozen.remove_checked(&|| Ok(()))?;
        } else {
            assert!(
                result.is_err(),
                "changed/cancelled model must not publish a request"
            );
            assert_eq!(fs::read(&destination)?, b"previous request");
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

#[test]
fn selection_blob_wait_keeps_only_control_and_preserves_prior_output_on_failure() -> Result<()> {
    for mode in ["success", "cancel", "matrix", "association"] {
        let f = Fixture::new(false, true)?;
        let (config, paths) = setup(&f, 15)?;
        let mut lease = JobLease::try_acquire(&f.db, rnaa_core::jobs::JobStage::Corr, None, &[])?
            .context("selection lease missing")?;
        let resources = resources(&f, &config, lease.attempt_id())?;
        let destination = paths.corr_dir.join("selected_matrix.h5");
        fs::write(&destination, b"previous selected matrix")?;
        let inputs = vec![ManifestArtifact {
            kind: "MATRIX".into(),
            ..f.original.clone()
        }];
        let lock = blob(&f)?;
        lock.try_lock()?;
        let db = lease.database();
        let matrix = f.original.path.clone();
        let worker = thread::spawn(move || {
            crate::analysis::geneset::materialize_geneset_matrix(
                &paths,
                Path::new(&matrix),
                "topvar:2",
                &resources,
                &db,
                &inputs,
            )
        });
        let started = Instant::now();
        loop {
            let snapshot = f.resources.pool().snapshot()?;
            let blob_wait =
                f.db.list_events(1000)?
                    .iter()
                    .any(|event| event.message == "converted input blob wait");
            if blob_wait
                && snapshot.cpu_threads == 0
                && snapshot.reservations.len() == 1
                && snapshot.memory_bytes >= 1024 * 1024
                && snapshot.memory_bytes < 8 * 1024 * 1024
            {
                break;
            }
            assert!(
                !worker.is_finished(),
                "selection exited before confirmed blob wait"
            );
            assert!(started.elapsed() < Duration::from_secs(10));
            rnaa_runtime::test_wait::poll();
        }
        assert_eq!(fs::read(&destination)?, b"previous selected matrix");
        assert!(
            !f.db
                .list_events(1000)?
                .iter()
                .any(|event| event.message == "converted input resources admitted")
        );
        match mode {
            "cancel" => assert!(f.db.cancel_job(lease.attempt_id())?),
            "matrix" => fs::write(
                &f.original.path,
                fs::read_to_string(&f.original.path)?.replace("1e-300", "2e-300"),
            )?,
            "association" => {
                let mut connection = rusqlite::Connection::open(f.db.path())?;
                let transaction = connection.transaction()?;
                let operation = f.choice.operation_id();
                assert_eq!(
                    transaction.execute(
                        "DELETE FROM generation_shared_representations WHERE operation_id=?1",
                        [operation]
                    )?,
                    1
                );
                assert_eq!(
                    transaction.execute(
                        "DELETE FROM generation_representations WHERE operation_id=?1",
                        [operation]
                    )?,
                    1
                );
                transaction.commit()?;
            }
            _ => {}
        }
        drop(lock);
        await_end(&worker, Duration::from_secs(10));
        let result = worker.join().expect("selection worker panicked");
        if mode == "association" {
            let error = result
                .as_ref()
                .err()
                .context("removed conversion unexpectedly executed")?;
            assert!(
                format!("{error:#}").contains("scientific input selection changed"),
                "{error:#}"
            );
        }
        if mode == "success" {
            let (path, witness) = result?;
            assert_eq!(path, destination);
            assert!(
                witness
                    .context("selected witness missing")?
                    .matches_file()?
            );
            assert_ne!(fs::read(&destination)?, b"previous selected matrix");
        } else {
            assert!(result.is_err());
            assert_eq!(fs::read(&destination)?, b"previous selected matrix");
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

#[test]
fn capacity_then_blob_wait_uses_one_wait_budget_instead_of_restarting_it() -> Result<()> {
    let f = Fixture::new(false, true)?;
    let (config, paths) = setup(&f, 10)?;
    let (complete, _) = probe(&f, &config, &paths)?;
    let before = planned(&f)?.len();
    let mut lease = JobLease::try_acquire(&f.db, rnaa_core::jobs::JobStage::Corr, None, &[])?
        .context("deadline lease missing")?;
    let resources = resources(&f, &config, lease.attempt_id())?;
    let (held, bytes) = blocker(&f, &resources, complete)?;
    let destination = f.root.path().join("deadline-request.json");
    fs::write(&destination, b"previous request")?;
    let db = lease.database();
    let attempt = lease.attempt_id().to_owned();
    let matrix = f.original.path.clone();
    let sheet = f.sheet.clone();
    let output = destination.clone();
    let worker = thread::spawn(move || {
        prepare(
            crate::context::StageCtx::new(&paths, &db, &config),
            &resources,
            Path::new(&matrix),
            &sheet,
            &attempt,
            &output,
        )
    });
    await_capacity(&f, &worker, before, bytes)?;
    let lock = blob(&f)?;
    lock.try_lock()?;
    // Spend most of the real ten-second budget under memory contention, then
    // move to an actual exclusive blob lock. Resetting the budget would wait
    // another ten seconds and fail the six-second completion assertion below.
    rnaa_runtime::test_wait::hold(Duration::from_secs(8));
    drop(held);
    await_end(&worker, Duration::from_secs(6));
    let error = worker
        .join()
        .expect("deadline worker panicked")
        .err()
        .context("wait budget unexpectedly reset or succeeded")?;
    assert!(
        format!("{error:#}").contains("across capacity/blob waits"),
        "{error:#}"
    );
    drop(lock);
    assert_eq!(fs::read(&destination)?, b"previous request");
    assert!(f.resources.pool().snapshot()?.reservations.is_empty());
    lease.finish(JobOutcome::Failed, None)?;
    Ok(())
}
