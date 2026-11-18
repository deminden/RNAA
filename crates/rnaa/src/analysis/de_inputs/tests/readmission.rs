//! Blob release does not end ownership of the bounded catalog-wait frame.
use super::*;
use rnaa_core::resources::{Admission, ReservationOwner};

#[test]
fn blob_retry_keeps_its_frame_during_catalog_wait_and_releases_it_on_cancel() -> Result<()> {
    for cancel in [false, true] {
        let f = Fixture::new(true, 3)?;
        let mut lease =
            JobLease::try_acquire(&f.db, rnaa_core::jobs::JobStage::Normalize, None, &[])?
                .context("lease missing")?;
        let lock = blob(&f, &f.choices[2])?;
        lock.try_lock()?;
        let destination = f.root.path().join("readmission-result");
        fs::write(&destination, b"previous result")?;
        let output = destination.clone();
        let db = lease.database();
        let paths = ProjectPaths::new(f.root.path());
        let witnesses = f.inputs.clone();
        let worker = thread::spawn(move || {
            let db = db.with_job_check_session()?;
            let limits = rnaa_core::resources::ResourceConfig {
                pool_root: paths.root.join("pool").display().to_string(),
                cpu_threads: 2,
                memory_mb: 1024,
                disk_headroom_mb: 0,
                wait_seconds: 30,
            };
            let resources = ExecutionResources::open(
                &limits,
                ReservationOwner {
                    project_root: paths.root.canonicalize()?,
                    attempt_id: "de-readmission".into(),
                    stage: "normalize".into(),
                    run_accession: None,
                },
            )?;
            let result = Inputs {
                inputs: &witnesses,
                shape: super::super::super::de_request::Shape {
                    samples: 3,
                    pooling: 0,
                },
                contrasts: 0,
                control: 2 * 1024 * 1024,
                output: &paths.root,
                shared: None,
                stage: "normalize",
                db: &db,
                paths: &paths,
                resources: &resources,
                threads: 1,
            }
            .run(|sources, _| {
                assert_eq!(sources.views.iter().flatten().count(), 3);
                fs::write(output, b"new result")?;
                Ok(())
            })?;
            drop(result);
            Ok::<_, anyhow::Error>(())
        });
        wait_until(&worker, || {
            let snapshot = f.resources.pool().snapshot()?;
            Ok(snapshot.cpu_threads == 0
                && snapshot.reservations.len() == 1
                && f.db
                    .list_events(1000)?
                    .iter()
                    .any(|e| e.message == "abundance input blob wait"))
        })?;
        let waiting = f.resources.pool().snapshot()?.memory_bytes;
        let bytes = f
            .resources
            .limits()
            .memory_bytes
            .checked_sub(waiting)
            .context("wait frame exceeds pool")?;
        let held = match f.resources.pool().try_reserve(
            f.resources.limits(),
            ReservationOwner {
                project_root: f.root.path().canonicalize()?,
                attempt_id: "de-readmission-blocker".into(),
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
        wait_until(&worker, || {
            let snapshot = f.resources.pool().snapshot()?;
            let frame = snapshot.memory_bytes.saturating_sub(bytes);
            Ok(snapshot.cpu_threads == 0
                && snapshot.reservations.len() == 2
                && frame > 2 * 1024 * 1024
                && frame < waiting - 128 * 1024)
        })?;
        assert_eq!(fs::read(&destination)?, b"previous result");
        for choice in &f.choices {
            blob(&f, choice)?.try_lock()?;
        }
        let result = if cancel {
            assert!(f.db.cancel_job(lease.attempt_id())?);
            let result = join(worker, Duration::from_secs(5));
            assert_eq!(f.resources.pool().snapshot()?.reservations.len(), 1);
            drop(held);
            result
        } else {
            drop(held);
            join(worker, Duration::from_secs(10))
        };
        assert_eq!(result.is_ok(), !cancel, "{result:?}");
        assert_eq!(
            fs::read(destination)?,
            if cancel {
                b"previous result".as_slice()
            } else {
                b"new result".as_slice()
            }
        );
        assert!(f.resources.pool().snapshot()?.reservations.is_empty());
        lease.finish(
            if cancel {
                JobOutcome::Failed
            } else {
                JobOutcome::Succeeded
            },
            None,
        )?;
    }
    Ok(())
}
