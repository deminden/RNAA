use super::*;
use rnaa_storage::LibraryLayout;
use rnaa_storage::model::{RemoteFile, RemoteFileKind};

fn run(id: &str, state: RunState) -> RunRecord {
    RunRecord {
        updated_at: "2026-10-30T00:00:00Z".into(),
        ..RunRecord::new("project", "study", id, LibraryLayout::Single, state)
    }
}
fn event(run: Option<&str>, message: &str, seconds: usize) -> EventRecord {
    EventRecord {
        id: 0,
        project_id: "project".into(),
        run_accession: run.map(str::to_string),
        stage: "quant".into(),
        message: message.into(),
        ts: format!("2026-10-30T00:00:{seconds:02}Z"),
        context: serde_json::json!({}),
    }
}
fn stage(name: &str, state: ProjectStageState) -> ProjectStageRecord {
    ProjectStageRecord {
        project_id: "project".into(),
        stage: name.into(),
        state,
        last_error: None,
        updated_at: "2026-10-30T00:00:00Z".into(),
    }
}

#[test]
fn processing_eta_uses_current_analysis_event_labels() {
    let mut events = Vec::new();
    for (stage, labels, elapsed) in [("deseq2", DE_EVENTS, 8), ("corr", CORR_EVENTS, 3)] {
        for (label, seconds) in labels.into_iter().zip([0, elapsed]) {
            events.push(EventRecord {
                stage: stage.into(),
                ..event(None, label, seconds)
            });
        }
    }
    let snapshot = compute_progress_snapshot(
        &[run("RUN1", RunState::QuantDone)],
        &[],
        &events,
        &[],
        &ProjectConfig::default(),
    );
    assert_eq!(snapshot.processing_eta, Some(Duration::from_secs(11)));
}
#[test]
fn empty_cohorts_and_run_completion_do_not_establish_analysis_completion() {
    let config = ProjectConfig::default();
    let stages = [
        stage("deseq2", ProjectStageState::Done),
        stage("corr", ProjectStageState::Done),
    ];
    let empty = compute_progress_snapshot(&[], &[], &[], &stages, &config);
    assert!(!empty.normalize_done && !empty.corr_stage_done);
    assert_eq!(empty.active_stage, "waiting");
    let runs = [run("RUN1", RunState::QuantDone)];
    let snapshot = compute_progress_snapshot(&runs, &[], &[], &[], &config);
    assert_eq!(snapshot.quant_done, 1);
    assert!(!snapshot.normalize_done && !snapshot.corr_stage_done);
    let snapshot = compute_progress_snapshot(
        &[run("RUN1", RunState::QuantDone)],
        &[],
        &[],
        &stages,
        &config,
    );
    assert!(snapshot.normalize_done && snapshot.corr_stage_done);
}
fn artifact(run: Option<&str>, kind: ArtifactKind, bytes: u64) -> ArtifactRecord {
    ArtifactRecord {
        project_id: "project".into(),
        run_accession: run.map(str::to_string),
        kind,
        path: format!("progress-{}.fastq", bytes),
        blob_id: None,
        shared_path: None,
        checksum_type: "none".into(),
        checksum: String::new(),
        bytes,
        created_at: "2026-10-30T00:00:00Z".into(),
    }
}

#[test]
fn excluded_and_unattributed_artifacts_and_ingest_events_cannot_inflate_progress() -> Result<()> {
    let root = tempfile::tempdir()?;
    let config = ProjectConfig::default();
    let db = Database::create(root.path(), &config)?;
    let raw = ArtifactKind::FastqSingle;
    for mut file in [
        artifact(Some("ACTIVE"), raw, 10),
        artifact(Some("ACTIVE"), ArtifactKind::FastqTrimmedSingle, 2000),
        artifact(Some("EXCLUDED"), raw, 9000),
        artifact(None, raw, 5000),
    ] {
        file.project_id = db.project_id().into();
        file.path = root.path().join(&file.path).display().to_string();
        db.record_artifact(&file)?;
    }
    db.append_event(
        "quant",
        Some("EXCLUDED"),
        "quantification started",
        serde_json::json!({}),
    )?;
    db.append_event(
        "quant",
        Some("EXCLUDED"),
        "quantification completed",
        serde_json::json!({}),
    )?;
    db.append_event(
        "quant",
        None,
        "quantification completed",
        serde_json::json!({}),
    )?;
    let runs = [run("ACTIVE", RunState::Verified)];
    let snapshot = load_progress_snapshot(&db, &runs, &[], &config, 100)?;
    assert_eq!(snapshot.total_runs, 1);
    assert_eq!(snapshot.download_done, 1);
    assert_eq!(snapshot.downloaded_bytes, 10);
    assert_eq!(snapshot.quant_rate_runs_per_sec, 0.0);
    Ok(())
}
#[test]
fn mixed_quant_completion_keeps_remaining_work_in_eta() {
    let mut config = ProjectConfig::default();
    config.quant.preprocess = false;
    let runs = [
        run("RUN1", RunState::QuantDone),
        run("RUN2", RunState::QuantDone),
        run("RUN3", RunState::Verified),
        run("RUN4", RunState::Verified),
    ];
    let events = [
        event(Some("RUN1"), "quantification started", 0),
        event(Some("RUN1"), "quantification completed", 10),
        event(Some("RUN2"), "quantification started", 10),
        event(Some("RUN2"), "quantification completed", 20),
    ];
    let snapshot = compute_progress_snapshot(&runs, &[], &events, &[], &config);
    assert_eq!(snapshot.quant_done, 2);
    assert!((snapshot.quant_rate_runs_per_sec - 0.1).abs() < 1e-12);
    assert_eq!(snapshot.processing_eta, Some(Duration::from_secs(20)));
}

#[test]
fn download_rate_preserves_the_latest_attempt_and_coarse_fallback() {
    let download = |run, message, time, bytes| {
        let mut row = event(Some(run), message, time);
        row.stage = "download".into();
        row.context = serde_json::json!({"bytes": bytes});
        row
    };
    let mut events = [
        download("A", "download verified", 35, 600),
        download("A", "download started", 30, 0),
        download("A", "download verified", 20, 300),
        download("A", "download started", 0, 0),
    ];
    let active = [run("A", RunState::Verified)];
    let rate = |records: &[EventRecord]| EventHistory::observe(&active, records).download_bps;
    assert_eq!(rate(&events), 600.0 / 5.0);
    // Two runs at the same time arrive twice as fast as each of them.
    let both = [
        download("B", "download verified", 20, 100),
        download("A", "download verified", 20, 100),
        download("B", "download started", 10, 0),
        download("A", "download started", 10, 0),
    ];
    let runs = ["A", "B"].map(|name| run(name, RunState::Verified));
    assert_eq!(EventHistory::observe(&runs, &both).download_bps, 20.0);
    events[1].ts = "invalid".into();
    assert_eq!(rate(&events), 900.0 / 35.0);
}

#[test]
fn cohort_attempt_state_distinguishes_running_failed_and_waiting_analysis() {
    let runs = [run("RUN1", RunState::QuantDone)];
    let config = ProjectConfig::default();
    for (name, label) in [
        ("normalize", "normalization"),
        ("deseq2", "differential expression"),
        ("corr", "correlation"),
    ] {
        let running = compute_progress_snapshot(
            &runs,
            &[],
            &[],
            &[stage(name, ProjectStageState::Running)],
            &config,
        );
        assert_eq!(running.active_stage, label);
        assert!(running.active_detail.starts_with("running "));
        let failed = compute_progress_snapshot(
            &runs,
            &[],
            &[],
            &[stage(name, ProjectStageState::Failed)],
            &config,
        );
        assert_eq!(failed.active_stage, "waiting");
        assert!(failed.active_detail.contains("failed cohort analysis"));
    }
    let waiting = compute_progress_snapshot(&runs, &[], &[], &[], &config);
    assert_eq!(waiting.active_stage, "waiting");
    assert!(waiting.active_detail.contains("quantification complete"));
}

#[test]
fn archive_progress_excludes_decoded_bytes_and_reports_extraction_without_a_false_eta() {
    let mut sra = run("SRA1", RunState::ExtractRunning);
    sra.library_layout = LibraryLayout::Paired;
    sra.remote_files.push(RemoteFile {
        url: "https://example.invalid/archive.sra".into(),
        md5: None,
        bytes: Some(100),
        kind: RemoteFileKind::Sra,
        basename: "archive.sra".into(),
        layout_change: None,
    });
    sra.remote_files.push(RemoteFile {
        url: "https://example.invalid/reads_1.fastq.gz".into(),
        md5: None,
        bytes: Some(10),
        kind: RemoteFileKind::FastqR1,
        basename: "reads_1.fastq.gz".into(),
        layout_change: None,
    });
    let artifacts = [
        artifact(Some("SRA1"), ArtifactKind::Sra, 100),
        artifact(Some("SRA1"), ArtifactKind::FastqSingle, 9000),
        artifact(Some("LOCAL"), ArtifactKind::FastqSingle, 10),
    ];
    let runs = [sra.clone(), run("LOCAL", RunState::QuantDone)];
    let config = ProjectConfig::default();
    assert_eq!(
        estimate_total_download_bytes(&runs, config.download.prefer),
        100
    );
    let snapshot = compute_progress_snapshot(&runs, &artifacts, &[], &[], &config);
    assert_eq!(snapshot.download_done, 2);
    assert_eq!(snapshot.downloaded_bytes, 110);
    assert_eq!(snapshot.expected_total_bytes, 110);
    assert_eq!(snapshot.active_stage, "extraction");
    assert!(
        snapshot
            .active_detail
            .contains("archive extraction for 1 run")
    );
    assert!(snapshot.processing_eta.is_none() && snapshot.total_eta.is_none());
    assert_eq!(snapshot.limiting_stage, "extraction");
    for (state, message) in [
        (RunState::ExtractPending, "waiting for archive extraction"),
        (RunState::ExtractFailed, "1 failed run(s)"),
    ] {
        sra.state = state;
        let snapshot =
            compute_progress_snapshot(&[sra.clone()], &artifacts[..2], &[], &[], &config);
        assert!(snapshot.active_detail.contains(message));
        assert_eq!(snapshot.quant_done, 0);
    }
}

#[test]
fn a_log_gets_the_status_once_and_then_only_what_changed() {
    let block = |elapsed: &str, stage: &str| {
        [
            "Project\tp".into(),
            format!("Elapsed\t{elapsed}"),
            format!("Stage\t{stage}"),
            format!("ETA\t{elapsed} total"),
            "Paths\t/logs".into(),
        ]
        .to_vec()
    };
    let mut log = ProgressPrinter {
        interactive: false,
        last: Vec::new(),
    };
    let first = block("00:00", "download 0/2");
    assert_eq!(log.update(first.clone()), Some(first.join("\n")));
    assert_eq!(log.update(block("00:10", "download 0/2")), None);
    assert_eq!(
        log.update(block("00:20", "download 1/2")).as_deref(),
        Some("Elapsed\t00:20\nStage\tdownload 1/2\nETA\t00:20 total")
    );
    assert_eq!(log.update(block("00:30", "download 1/2")), None);

    let mut terminal = ProgressPrinter {
        interactive: true,
        last: Vec::new(),
    };
    terminal.update(first);
    let later = block("00:10", "download 0/2");
    assert_eq!(terminal.update(later.clone()), Some(later.join("\n")));
    assert_eq!(terminal.update(later), None);
}
