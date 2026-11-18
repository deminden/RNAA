//! The normal selection caller retains control admission after a blob retry.
use super::*;

#[test]
fn released_blob_reenters_capacity_wait_without_losing_its_control_claim() -> Result<()> {
    let f = Fixture::new(false, true)?;
    let (config, paths) = setup(&f, 30)?;
    let mut lease = JobLease::try_acquire(&f.db, rnaa_core::jobs::JobStage::Corr, None, &[])?
        .context("lease missing")?;
    let resources = resources(&f, &config, lease.attempt_id())?;
    let limits = resources.limits();
    let destination = paths.corr_dir.join("selected_matrix.h5");
    fs::write(&destination, b"previous selected matrix")?;
    let lock = blob(&f)?;
    lock.try_lock()?;
    let db = lease.database();
    let matrix = f.original.path.clone();
    let witnesses = vec![ManifestArtifact {
        kind: "MATRIX".into(),
        ..f.original.clone()
    }];
    let worker = thread::spawn(move || {
        crate::analysis::geneset::materialize_geneset_matrix(
            &paths,
            Path::new(&matrix),
            "topvar:2",
            &resources,
            &db,
            &witnesses,
        )
    });
    let started = Instant::now();
    let waiting = loop {
        let snapshot = f.resources.pool().snapshot()?;
        if snapshot.cpu_threads == 0
            && snapshot.reservations.len() == 1
            && f.db
                .list_events(1000)?
                .iter()
                .any(|e| e.message == "converted input blob wait")
        {
            break snapshot.memory_bytes;
        }
        assert!(
            !worker.is_finished(),
            "selection exited before actual blob wait"
        );
        assert!(started.elapsed() < Duration::from_secs(10));
        rnaa_runtime::test_wait::poll();
    };
    let bytes = limits
        .memory_bytes
        .checked_sub(waiting)
        .context("frame exceeds pool")?;
    let held = match f.resources.pool().try_reserve(
        limits,
        ReservationOwner {
            project_root: f.root.path().canonicalize()?,
            attempt_id: "selection-readmission-blocker".into(),
            stage: "test".into(),
            run_accession: None,
        },
        ResourceRequest {
            memory_bytes: bytes,
            ..Default::default()
        },
    )? {
        Admission::Granted(work) => work,
        Admission::Wait(reason) => bail!("unexpected blocker contention {reason:?}"),
    };
    drop(lock);
    let started = Instant::now();
    loop {
        let snapshot = f.resources.pool().snapshot()?;
        let frame = snapshot.memory_bytes.saturating_sub(bytes);
        if snapshot.cpu_threads == 0
            && snapshot.reservations.len() == 2
            && frame > 0
            && frame < waiting - 128 * 1024
        {
            break;
        }
        assert!(
            !worker.is_finished(),
            "selection exited before retry capacity wait"
        );
        assert!(started.elapsed() < Duration::from_secs(10));
        rnaa_runtime::test_wait::poll();
    }
    blob(&f)?.try_lock()?;
    assert_eq!(fs::read(&destination)?, b"previous selected matrix");
    drop(held);
    await_end(&worker, Duration::from_secs(10));
    let (selected, witness) = worker.join().expect("selection worker panicked")?;
    assert_eq!(selected, destination);
    assert!(
        witness
            .context("selected witness missing")?
            .matches_file()?
    );
    assert_ne!(fs::read(destination)?, b"previous selected matrix");
    assert!(f.resources.pool().snapshot()?.reservations.is_empty());
    lease.finish(JobOutcome::Succeeded, None)?;
    Ok(())
}
