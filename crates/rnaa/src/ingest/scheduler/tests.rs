use super::*;
use rnaa_storage::{
    jobs::JobOutcome,
    resources::{ExecutionResources, ReservationOwner, ResourceConfig, ResourceRequest},
};
use std::sync::{
    atomic::{AtomicBool, Ordering},
    mpsc,
};
use std::thread;

#[test]
fn scheduling_selects_qc_evidence_for_pending_workers_and_completed_cleanup() {
    let runs = [
        ("ready-raw", RunState::Verified),
        ("ready-counts", RunState::PreprocessDone),
        ("retry-counts", RunState::QuantFailed),
        ("repair-counts", RunState::QuantDone),
        ("completed", RunState::QuantDone),
    ]
    .map(|(accession, state)| {
        RunRecord::new(
            "project",
            "study",
            accession,
            rnaa_storage::LibraryLayout::Single,
            state,
        )
    });
    let mut scheduler = QuantSchedulerState::default();
    scheduler.record_attempt("ready-counts", JobStage::Preprocess);
    scheduler.record_attempt("completed", JobStage::Preprocess);
    scheduler.record_attempt("completed", JobStage::Quant);
    assert_eq!(
        scheduler
            .eligibility_candidates(&runs, false)
            .collect::<Vec<_>>(),
        ["ready-counts", "retry-counts", "repair-counts"]
    );
    assert_eq!(
        scheduler
            .eligibility_candidates(&runs, true)
            .collect::<Vec<_>>(),
        ["ready-counts", "retry-counts", "repair-counts", "completed"]
    );
}

#[test]
fn completed_worker_wakes_scheduler_even_after_unwinding() -> Result<()> {
    let mut workers = Workers::default();
    for panic in [false, true] {
        let (release, released) = mpsc::channel();
        let worker = workers.spawn(move || {
            released.recv()?;
            assert!(!panic, "injected worker panic");
            Ok(())
        });
        let id = worker.thread().id();
        assert!(workers.take_ready().is_empty());
        release.send(())?;
        workers.wait(Duration::from_secs(5));
        assert_eq!(workers.take_ready(), HashSet::from([id]));
        assert_eq!(worker.join().is_err(), panic);
    }
    Ok(())
}

#[test]
fn scheduler_shutdown_cancels_and_joins_workers_before_returning() -> Result<()> {
    for stage in [
        JobStage::Extract,
        JobStage::ExtractSource,
        JobStage::Preprocess,
        JobStage::Quant,
    ] {
        shutdown_worker(stage)?;
    }
    Ok(())
}

fn shutdown_worker(stage: JobStage) -> Result<()> {
    let root = tempfile::tempdir()?;
    let paths = ProjectPaths::new(root.path());
    paths.ensure_layout()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let mut lease =
        JobLease::try_acquire(&db, rnaa_storage::jobs::JobStage::Normalize, None, &[])?.unwrap();
    let attempt_id = lease.attempt_id().to_string();
    let context = ExecutionResources::open(
        &ResourceConfig {
            pool_root: root.path().join("pool").display().to_string(),
            cpu_threads: 1,
            memory_mb: 1,
            disk_headroom_mb: 0,
            wait_seconds: 1,
        },
        ReservationOwner::new(root.path(), "test", attempt_id.clone(), None),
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
            ResourceRequest::compute(1, 256),
            &rnaa_storage::Fence::from_env(&|| owned.check_job_now()),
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
    state.workers.tasks.push(RunningTask {
        stage,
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

/// A sibling test's child process can briefly inherit the project lock.
fn acquire_when_idle(db: &Database, stage: rnaa_storage::jobs::JobStage) -> Result<JobLease> {
    rnaa_runtime::test_wait::until_some(
        Duration::from_secs(5),
        || "job lease remained busy".into(),
        || JobLease::try_acquire(db, stage, Some("RUN1"), &[RunState::ExtractPending]).transpose(),
    )
}

#[test]
fn an_observed_cancellation_survives_a_newer_source_owner_without_cancelling_it() -> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    db.upsert_run(&rnaa_storage::RunRecord::new(
        db.project_id(),
        "study",
        "RUN1",
        rnaa_storage::LibraryLayout::Single,
        RunState::ExtractPending,
    ))?;
    let mut state = QuantSchedulerState::default();
    let mut first = acquire_when_idle(&db, rnaa_storage::jobs::JobStage::ExtractSource)?;
    sources::observe(&db, &mut state)?;
    assert!(state.observed_extract["RUN1"].contains(first.attempt_id()));
    let paths = ProjectPaths::new(root.path());
    let mut config = ProjectConfig::default();
    config.quant.preprocess = false;
    // A live run owner must prevent validation from touching this unavailable
    // reference, and repeatedly deferring it must not report scheduling progress.
    let unavailable = rnaa_storage::ReferenceBundle {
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
        // A sibling test's child process can briefly inherit the project lock.
        let progress = rnaa_runtime::test_wait::until_some(
            Duration::from_secs(5),
            || "source reconciliation remained busy".into(),
            || sources::reconcile(&paths, &db, &config, &unavailable, &mut state).transpose(),
        )?;
        assert!(!progress);
        assert!(state.reconcile_sources.contains("RUN1"));
    }
    assert!(db.cancel_job(first.attempt_id())?);
    first.finish(
        JobOutcome::Failed,
        Some("operator cancelled source selection"),
    )?;
    drop(first);
    let mut next = acquire_when_idle(&db, rnaa_storage::jobs::JobStage::ExtractSource)?;
    let original = state.observed_extract["RUN1"].clone();
    sources::remember(
        &db,
        &mut state,
        db.job_attempts([next.attempt_id()])?
            .remove(next.attempt_id())
            .unwrap(),
    )?;
    assert!(original.is_subset(&state.observed_extract["RUN1"]));
    assert!(state.observed_extract["RUN1"].contains(next.attempt_id()));
    sources::observe(&db, &mut state)?;
    assert!(state.failed_sources.contains("RUN1"));
    assert_eq!(state.attempts["RUN1"], BLOCKED_STAGES);
    assert!(!state.observed_extract.contains_key("RUN1"));
    assert!(!state.reconcile_sources.contains("RUN1"));
    assert_eq!(db.run_state("RUN1")?.unwrap(), RunState::ExtractPending);
    let attempts = db.job_attempts([next.attempt_id()])?;
    let current = &attempts[next.attempt_id()];
    assert_eq!(current.state, "RUNNING");
    assert!(!current.cancel_requested);
    next.finish(JobOutcome::Succeeded, None)?;
    drop(next);
    let mut physical = acquire_when_idle(&db, rnaa_storage::jobs::JobStage::Extract)?;
    sources::observe(&db, &mut state)?;
    assert!(!state.observed_extract.contains_key("RUN1"));
    assert!(quant_scheduler_is_idle(
        &db,
        &ProjectConfig::default(),
        &state
    )?);
    assert!(!db.job_attempts([physical.attempt_id()])?[physical.attempt_id()].cancel_requested);
    physical.finish(JobOutcome::Failed, Some("test finished"))?;
    Ok(())
}

/// CPUs of each extraction when `waiting` runs are ready.
fn split(mut available: usize, mut waiting: usize) -> Vec<usize> {
    let mut started = Vec::new();
    while waiting > 0 {
        let threads = share(available, 5, 3, waiting);
        if threads == 0 {
            break;
        }
        started.push(threads);
        available -= threads;
        waiting -= 1;
    }
    started
}

#[test]
fn waiting_archives_share_the_processors() {
    assert_eq!(split(8, 6), [5, 3]);
    assert_eq!(split(7, 6), [4, 3]);
    assert_eq!(split(6, 2), [3, 3]);
    assert_eq!(split(5, 2), [5]);
    assert_eq!(split(16, 6), [5, 5, 3, 3]);
    // The last archive gets what it can use of the idle ones.
    assert_eq!(split(8, 1), [5]);
    assert_eq!(split(4, 1), [4]);
    assert_eq!(split(2, 1), [0; 0]);
    // A small budget stays as it was.
    assert_eq!(share(2, 2, 2, 5), 2);
    assert_eq!(share(1, 2, 2, 5), 0);
}

#[test]
fn idle_processors_go_to_the_runs_that_can_use_them() {
    // One run alone gets the machine, and several share it.
    assert_eq!(lend(8, 2, 1, false), 8);
    assert_eq!(lend(8, 2, 3, false), 2);
    assert_eq!(lend(8, 2, 2, false), 4);
    assert_eq!(lend(64, 2, 1, false), MAX_RUN_THREADS);
    // More was asked for in the configuration.
    assert_eq!(lend(64, 24, 1, false), 24);
    // Other work is waiting.
    assert_eq!(lend(8, 2, 1, true), 2);
}
