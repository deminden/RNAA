//! Production bundle admission with genuine multi-run local/shared authority.
#[allow(dead_code)]
#[path = "../../../../rnaa-stages/tests/abundance_representation_inputs/fixture.rs"]
mod fixture;
mod readmission;
use super::*;
use fixture::Fixture;
use rnaa_core::jobs::{JobLease, JobOutcome};
use std::{fs, thread, time::Duration};

fn inputs<'a>(f: &'a Fixture, paths: &'a ProjectPaths, db: &'a Database) -> Inputs<'a> {
    Inputs {
        inputs: &f.inputs,
        shape: super::super::de_request::Shape {
            samples: 3,
            pooling: 0,
        },
        contrasts: 0,
        control: 2 * 1024 * 1024,
        output: &paths.root,
        shared: None,
        stage: "normalize",
        db,
        paths,
        resources: &f.resources,
        threads: 1,
    }
}

#[test]
fn complete_bundle_uses_local_shared_and_explicit_original_sources_without_changing_science()
-> Result<()> {
    for shared in [false, true] {
        let mut f = Fixture::new(shared, 3)?;
        let copy = f.root.path().join("unconverted.tsv");
        fs::copy(&f.inputs[0].path, &copy)?;
        f.inputs
            .push(ManifestArtifact::snapshot("ABUNDANCE:LEGACY", &copy)?);
        let paths = ProjectPaths::new(f.root.path());
        let mut lease =
            JobLease::try_acquire(&f.db, rnaa_core::jobs::JobStage::Normalize, None, &[])?
                .context("lease missing")?;
        let db = lease.database().with_job_check_session()?;
        let mut bundle = inputs(&f, &paths, &db);
        bundle.shape.samples = 4;
        let output = bundle.run(|sources, work| {
            let abundances = f
                .inputs
                .iter()
                .filter(|input| input.kind.starts_with("ABUNDANCE:"))
                .collect::<Vec<_>>();
            assert_eq!(abundances.len(), 4);
            for (i, logical) in abundances.iter().enumerate() {
                let source = sources.source(logical)?;
                assert_eq!(source.identity(), *logical);
                assert_eq!(source.representation().is_some(), i < 3);
                if let Some(plan) = source.representation() {
                    assert_eq!(plan.physical().path.ends_with(".h5"), !shared);
                }
            }
            let samples = abundances
                .iter()
                .map(|input| (input.kind.clone(), std::path::PathBuf::from(&input.path)))
                .collect::<Vec<_>>();
            let converted = rnaa_stages::tximport::import_kallisto_abundances_with_sources_checked(
                &samples,
                &f.mapping,
                "no",
                Some(&f.inputs),
                sources,
                &|| db.check_job(),
            )?;
            let original = rnaa_stages::tximport::import_kallisto_abundances_with_sources_checked(
                &samples,
                &f.mapping,
                "no",
                Some(&f.inputs),
                &rnaa_stages::abundance_source::OriginalAbundanceSources,
                &|| db.check_job(),
            )?;
            assert_eq!(converted.gene_ids, original.gene_ids);
            assert_eq!(converted.sample_ids, original.sample_ids);
            assert_eq!(converted.counts, original.counts);
            assert_eq!(work.snapshot().requested.cpu_threads, 1);
            assert!(work.snapshot().requested.memory_bytes > 128 * 1024 * 1024);
            // Imported tables are consumed under the complete fitting claim.
            Ok(())
        })?;
        assert_eq!(f.resources.pool().snapshot()?.reservations.len(), 1);
        for choice in &f.choices {
            if shared {
                blob(&f, choice)?.try_lock()?;
            }
        }
        drop(output);
        assert!(f.resources.pool().snapshot()?.reservations.is_empty());
        lease.finish(JobOutcome::Succeeded, None)?;
    }
    Ok(())
}

fn blob(f: &Fixture, plan: &RepresentationReadPlan) -> Result<fs::File> {
    Ok(fs::File::open(
        f.root
            .path()
            .join("shared/.locks")
            .join(format!("{}.lock", plan.physical().checksum)),
    )?)
}
fn wait_until<T>(
    worker: &thread::JoinHandle<T>,
    condition: impl Fn() -> Result<bool>,
) -> Result<()> {
    let start = Instant::now();
    loop {
        if condition()? {
            return Ok(());
        }
        assert!(!worker.is_finished(), "bundle exited before confirmed wait");
        assert!(
            start.elapsed() < Duration::from_secs(10),
            "bundle never entered its wait"
        );
        rnaa_runtime::test_wait::poll();
    }
}
fn join<T>(worker: thread::JoinHandle<T>, maximum: Duration) -> T {
    let started = Instant::now();
    while !worker.is_finished() {
        assert!(
            started.elapsed() < maximum,
            "bundle did not finish by its deadline"
        );
        rnaa_runtime::test_wait::poll();
    }
    worker
        .join()
        .unwrap_or_else(|_| panic!("bundle worker panicked"))
}

#[test]
fn busy_later_run_releases_earlier_views_and_full_capacity_before_retry_or_cancel() -> Result<()> {
    for mode in ["success", "cancel", "changed-original", "association"] {
        let f = Fixture::new(true, 3)?;
        let mut lease =
            JobLease::try_acquire(&f.db, rnaa_core::jobs::JobStage::Normalize, None, &[])?
                .context("lease missing")?;
        let lock = blob(&f, &f.choices[2])?;
        lock.try_lock()?;
        let output = f.root.path().join("previous-result");
        fs::write(&output, b"previous result")?;
        let db = lease.database();
        let paths = ProjectPaths::new(f.root.path());
        let original = f.inputs.clone();
        let destination = output.clone();
        let worker = thread::spawn(move || {
            let db = db.with_job_check_session()?;
            let config = rnaa_core::resources::ResourceConfig {
                pool_root: paths.root.join("pool").display().to_string(),
                cpu_threads: 2,
                memory_mb: 1024,
                disk_headroom_mb: 0,
                wait_seconds: 30,
            };
            let resources = ExecutionResources::open(
                &config,
                rnaa_core::resources::ReservationOwner {
                    project_root: paths.root.canonicalize()?,
                    attempt_id: "bundle-worker".into(),
                    stage: "normalize".into(),
                    run_accession: None,
                },
            )?;
            let value = Inputs {
                inputs: &original,
                shape: super::super::de_request::Shape {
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
                assert!(sources.views.iter().filter_map(Option::as_ref).count() == 3);
                fs::write(destination, b"new result")?;
                Ok(())
            })?;
            drop(value);
            Ok::<(), anyhow::Error>(())
        });
        wait_until(&worker, || {
            let snapshot = f.resources.pool().snapshot()?;
            let blob_wait =
                f.db.list_events(1000)?
                    .iter()
                    .any(|event| event.message == "abundance input blob wait");
            Ok(blob_wait
                && snapshot.reservations.len() == 1
                && snapshot.cpu_threads == 0
                && snapshot.memory_bytes < 4 * 1024 * 1024)
        })?;
        // The first two runs were pinned before run three was found busy.
        // Exclusive locks now succeed, proving both those pins were released.
        for choice in &f.choices[..2] {
            blob(&f, choice)?.try_lock()?;
        }
        let bytes = fs::read(&f.inputs[0].path)?;
        if mode == "cancel" {
            assert!(f.db.cancel_job(lease.attempt_id())?);
        }
        if mode == "changed-original" {
            fs::write(&f.inputs[0].path, b"changed while waiting")?;
        }
        if mode == "association" {
            let mut connection = rusqlite::Connection::open(f.db.path())?;
            let transaction = connection.transaction()?;
            let operation = f.choices[2].operation_id();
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
        if mode != "cancel" {
            drop(lock);
        } else {
            let result = join(worker, Duration::from_secs(5));
            assert!(result.is_err());
            assert_eq!(fs::read(&output)?, b"previous result");
            drop(lock);
            assert!(f.resources.pool().snapshot()?.reservations.is_empty());
            lease.finish(JobOutcome::Failed, None)?;
            continue;
        }
        let result = join(worker, Duration::from_secs(10));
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
        assert_eq!(result.is_ok(), mode == "success", "{result:?}");
        assert_eq!(
            fs::read(output)?,
            if mode == "success" {
                b"new result".as_slice()
            } else {
                b"previous result".as_slice()
            }
        );
        fs::write(&f.inputs[0].path, bytes)?;
        assert!(f.resources.pool().snapshot()?.reservations.is_empty());
        lease.finish(
            if result.is_ok() {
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
fn capacity_then_later_blob_wait_has_one_cumulative_deadline() -> Result<()> {
    use rnaa_core::resources::{Admission, ReservationOwner};
    let f = Fixture::new(true, 3)?;
    let paths = ProjectPaths::new(f.root.path());
    let mut lease = JobLease::try_acquire(&f.db, rnaa_core::jobs::JobStage::Normalize, None, &[])?
        .context("lease missing")?;
    let db = lease.database().with_job_check_session()?;
    let probe =
        inputs(&f, &paths, &db).run(|_, work| Ok(work.snapshot().requested.memory_bytes))?;
    let complete = probe.value;
    drop(probe);
    let held_bytes = f
        .resources
        .limits()
        .memory_bytes
        .checked_sub(complete)
        .context("probe too large")?
        + 1;
    let held = match f.resources.pool().try_reserve(
        f.resources.limits(),
        ReservationOwner {
            project_root: f.root.path().canonicalize()?,
            attempt_id: "bundle-blocker".into(),
            stage: "test".into(),
            run_accession: None,
        },
        ResourceRequest {
            memory_bytes: held_bytes,
            ..Default::default()
        },
    )? {
        Admission::Granted(work) => work,
        Admission::Wait(reason) => bail!("unexpected blocker contention: {reason:?}"),
    };
    let before =
        f.db.list_events(1000)?
            .iter()
            .filter(|event| event.message == "abundance input resources planned")
            .count();
    let witnesses = f.inputs.clone();
    let destination = f.root.path().join("deadline-result");
    fs::write(&destination, b"previous result")?;
    let output = destination.clone();
    let worker = thread::spawn(move || {
        let config = rnaa_core::resources::ResourceConfig {
            pool_root: paths.root.join("pool").display().to_string(),
            cpu_threads: 2,
            memory_mb: 1024,
            disk_headroom_mb: 0,
            wait_seconds: 10,
        };
        let resources = ExecutionResources::open(
            &config,
            ReservationOwner {
                project_root: paths.root.canonicalize()?,
                attempt_id: "bundle-deadline".into(),
                stage: "normalize".into(),
                run_accession: None,
            },
        )?;
        Inputs {
            inputs: &witnesses,
            shape: super::super::de_request::Shape {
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
        .run(|_, _| {
            fs::write(output, b"unexpected result")?;
            Ok(())
        })
    });
    wait_until(&worker, || {
        let planned =
            f.db.list_events(1000)?
                .iter()
                .filter(|event| event.message == "abundance input resources planned")
                .count();
        let snapshot = f.resources.pool().snapshot()?;
        Ok(planned > before
            && snapshot.reservations.len() == 2
            && snapshot.cpu_threads == 0
            && snapshot.memory_bytes > held_bytes
            && snapshot.memory_bytes - held_bytes < 4 * 1024 * 1024)
    })?;
    let lock = blob(&f, &f.choices[2])?;
    lock.try_lock()?;
    // Spend eight real seconds under capacity contention. Resetting the budget
    // on the following blob retry would exceed the completion deadline below.
    rnaa_runtime::test_wait::hold(Duration::from_secs(8));
    drop(held);
    let result = join(worker, Duration::from_secs(6));
    let error = result
        .err()
        .context("capacity/blob budget was reset or ignored")?;
    assert!(
        format!("{error:#}").contains("across capacity/blob waits"),
        "{error:#}"
    );
    drop(lock);
    assert_eq!(fs::read(destination)?, b"previous result");
    assert!(f.resources.pool().snapshot()?.reservations.is_empty());
    lease.finish(JobOutcome::Failed, None)?;
    Ok(())
}
