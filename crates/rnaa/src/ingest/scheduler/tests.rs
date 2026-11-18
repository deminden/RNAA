use super::*;
use rnaa_core::{
    jobs::JobOutcome,
    resources::{ExecutionResources, ReservationOwner, ResourceConfig, ResourceRequest},
};
use std::sync::{
    atomic::{AtomicBool, Ordering},
    mpsc,
};

#[test]
fn scheduler_shutdown_cancels_and_joins_workers_before_returning() -> Result<()> {
    for queue in ["extract", "source", "preprocess", "quant"] {
        shutdown_queue(queue)?;
    }
    Ok(())
}

fn shutdown_queue(queue: &str) -> Result<()> {
    let root = tempfile::tempdir()?;
    let paths = ProjectPaths::new(root.path());
    paths.ensure_layout()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let mut lease =
        JobLease::try_acquire(&db, rnaa_core::jobs::JobStage::Normalize, None, &[])?.unwrap();
    let attempt_id = lease.attempt_id().to_string();
    let context = ExecutionResources::open(
        &ResourceConfig {
            pool_root: root.path().join("pool").display().to_string(),
            cpu_threads: 1,
            memory_mb: 1,
            disk_headroom_mb: 0,
            wait_seconds: 1,
        },
        ReservationOwner {
            project_root: root.path().into(),
            attempt_id: attempt_id.clone(),
            stage: "test".into(),
            run_accession: None,
        },
    )?;
    let pool = context.pool().clone();
    let ended = Arc::new(AtomicBool::new(false));
    let cancelled = Arc::new(AtomicBool::new(false));
    let observed = Arc::clone(&ended);
    let observed_cancel = Arc::clone(&cancelled);
    let (tx, rx) = mpsc::channel();
    let handle = thread::spawn(move || -> Result<()> {
        let owned = lease.database();
        let _memory = context.reserve(
            "engine",
            ResourceRequest {
                cpu_threads: 1,
                memory_bytes: 256,
                disks: Vec::new(),
            },
            &|| owned.check_job(),
        )?;
        tx.send(())?;
        let started = std::time::Instant::now();
        while owned.check_job().is_ok() && started.elapsed() < Duration::from_secs(5) {
            rnaa_runtime::test_wait::poll();
        }
        observed_cancel.store(owned.check_job().is_err(), Ordering::SeqCst);
        lease.finish(JobOutcome::Interrupted, Some("scheduler shutdown"))?;
        observed.store(true, Ordering::SeqCst);
        Ok(())
    });
    let mut state = QuantSchedulerState::default();
    let tasks = match queue {
        "extract" => &mut state.extract_tasks,
        "source" => &mut state.source_tasks,
        "preprocess" => &mut state.preprocess_tasks,
        "quant" => &mut state.quant_tasks,
        _ => unreachable!(),
    };
    tasks.push(RunningTask {
        reconcile_run: None,
        handle,
        threads_used: 1,
        db: db.clone(),
        attempt_id,
    });
    rx.recv_timeout(Duration::from_secs(5))?;
    assert_eq!(pool.snapshot()?.reservations.len(), 1);
    drop(state);
    assert!(ended.load(Ordering::SeqCst));
    assert!(cancelled.load(Ordering::SeqCst));
    assert!(pool.snapshot()?.reservations.is_empty());
    assert!(db.list_job_attempts(1)?[0].state != "RUNNING");
    Ok(())
}

#[test]
fn an_observed_cancellation_survives_a_newer_source_owner_without_cancelling_it() -> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    db.upsert_run(&rnaa_core::RunRecord {
        project_id: db.project_id().into(),
        study_accession: "study".into(),
        source_study_accession: None,
        run_accession: "RUN1".into(),
        sample_accession: None,
        experiment_accession: None,
        library_layout: rnaa_core::LibraryLayout::Single,
        instrument_platform: None,
        instrument_model: None,
        remote_files: vec![],
        metadata: Default::default(),
        state: RunState::Downloaded,
        last_error: None,
        updated_at: rnaa_core::util::now_rfc3339(),
    })?;
    let mut state = QuantSchedulerState::default();
    let mut first = JobLease::try_acquire(
        &db,
        rnaa_core::jobs::JobStage::ExtractSource,
        Some("RUN1"),
        &[RunState::Downloaded],
    )?
    .unwrap();
    sources::observe(&db, &mut state)?;
    assert!(state.observed_extract["RUN1"].contains(first.attempt_id()));
    let paths = ProjectPaths::new(root.path());
    let mut config = ProjectConfig::default();
    config.quant.preprocess = false;
    // A live run owner must prevent validation from touching this unavailable
    // reference, and repeatedly deferring it must not report scheduling progress.
    let unavailable = rnaa_core::ReferenceBundle {
        id: "unavailable".into(),
        organism: "test".into(),
        ensembl_release: "test".into(),
        cdna_path: root.path().join("absent.fa"),
        gtf_path: root.path().join("absent.gtf"),
        kallisto_index_path: root.path().join("absent.idx"),
        tx2gene_path: root.path().join("absent.tsv"),
        gene_annotation_path: None,
        manifest_path: root.path().join("absent.json"),
    };
    for _ in 0..2 {
        assert!(!sources::reconcile(
            &paths,
            &db,
            &config,
            &unavailable,
            &mut state
        )?);
        assert!(state.reconcile_sources.contains("RUN1"));
    }
    assert!(db.cancel_job(first.attempt_id())?);
    first.finish(
        JobOutcome::Failed,
        Some("operator cancelled source selection"),
    )?;
    drop(first);
    let mut next = JobLease::try_acquire(
        &db,
        rnaa_core::jobs::JobStage::ExtractSource,
        Some("RUN1"),
        &[RunState::Downloaded],
    )?
    .unwrap();
    let original = state.observed_extract["RUN1"].clone();
    sources::remember(&db, &mut state, db.job_attempt(next.attempt_id())?.unwrap())?;
    assert!(original.is_subset(&state.observed_extract["RUN1"]));
    assert!(state.observed_extract["RUN1"].contains(next.attempt_id()));
    sources::observe(&db, &mut state)?;
    assert!(state.failed_sources.contains("RUN1"));
    assert!(state.attempted_source.contains("RUN1"));
    assert!(!state.observed_extract.contains_key("RUN1"));
    assert!(!state.reconcile_sources.contains("RUN1"));
    assert_eq!(db.get_run("RUN1")?.unwrap().state, RunState::Downloaded);
    let current = db.job_attempt(next.attempt_id())?.unwrap();
    assert_eq!(current.state, "RUNNING");
    assert!(!current.cancel_requested);
    next.finish(JobOutcome::Succeeded, None)?;
    drop(next);
    let mut physical = JobLease::try_acquire(
        &db,
        rnaa_core::jobs::JobStage::Extract,
        Some("RUN1"),
        &[RunState::Downloaded],
    )?
    .unwrap();
    sources::observe(&db, &mut state)?;
    assert!(!state.observed_extract.contains_key("RUN1"));
    assert!(quant_scheduler_is_idle(
        &db,
        &ProjectConfig::default(),
        &state
    )?);
    assert!(
        !db.job_attempt(physical.attempt_id())?
            .unwrap()
            .cancel_requested
    );
    physical.finish(JobOutcome::Failed, Some("test finished"))?;
    Ok(())
}
