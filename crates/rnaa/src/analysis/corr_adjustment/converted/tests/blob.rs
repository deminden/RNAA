use super::*;

#[test]
fn converted_blob_wait_holds_only_a_small_frame_and_recovers_or_cancels() -> Result<()> {
    for mode in ["success", "cancel", "source"] {
        let f = Fixture::new(false, true)?;
        let config = config(&f);
        let paths = output(&f, "current")?;
        let destination = paths.corr_dir.join("adjusted_matrix.h5");
        fs::write(&destination, b"previous matrix")?;
        let request =
            correlation_request(Path::new(&f.original.path), &f.sheet, None, &config, None)?;
        let mut lease = JobLease::try_acquire(&f.db, rnaa_core::jobs::JobStage::Corr, None, &[])?
            .context("analysis lease missing")?;
        let resources = resources(&f, &config, lease.attempt_id())?;
        let lock = fs::File::open(
            f.root
                .path()
                .join("shared/.locks")
                .join(format!("{}.lock", f.choice.physical().checksum)),
        )?;
        lock.try_lock()?;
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
            let snapshot = f.resources.pool().snapshot()?;
            if snapshot.cpu_threads == 0
                && snapshot.reservations.len() == 1
                && snapshot.memory_bytes >= 1024 * 1024
                && snapshot.memory_bytes < 2 * 1024 * 1024
            {
                break;
            }
            assert!(
                !worker.is_finished(),
                "adjustment exited before its real blob wait"
            );
            assert!(
                started.elapsed() < Duration::from_secs(10),
                "converted adjustment did not reach blob wait"
            );
            rnaa_runtime::test_wait::poll();
        }
        assert_eq!(fs::read(&destination)?, b"previous matrix");
        assert!(
            !f.db
                .list_events(100)?
                .iter()
                .any(|event| event.message == "converted adjustment resources admitted")
        );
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
        drop(lock);
        let started = Instant::now();
        while !worker.is_finished() {
            assert!(started.elapsed() < Duration::from_secs(10));
            rnaa_runtime::test_wait::poll();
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
