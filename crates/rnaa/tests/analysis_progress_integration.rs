//! Cohort attempts never replace per-run ingest progress or diagnostics.
use crate::support;
use crate::support::catalog::assert_no_generation;
use crate::support::catalog::project_stage;
use crate::support::catalog::published_paths;
use crate::support::catalog::{project_head, run_state};
use crate::support::commands::{
    checked_output, corr_on_matrix, corr_residualized, corr_unadjusted, fails_with_condition,
    json_output,
};
use crate::support::worker::{assert_no_reservations, assert_only_reservation};
use rnaa_runtime::test_wait::{spawn_ready, test_command};
use rnaa_storage::{
    Database, ProjectPaths, ProjectStageState, RunState,
    error::Condition,
    generations::{GenerationHead, OutputGroup},
    resources::{ResourcePool, ResourceReservation},
    util::compute_sha256,
};
use rusqlite::OptionalExtension;
use std::{fs, path::Path, process::Stdio, time::Duration};
use support::native::{command, setup, success};

fn snapshot(db: &Database) -> serde_json::Value {
    serde_json::to_value(db.list_runs().unwrap()).unwrap()
}
use crate::support::worker::{Worker, waiting_for_capacity};
fn de(root: &Path) {
    success(root, &crate::support::worker::DESEQ2_B_VS_A);
}
fn corr(root: &Path) {
    success(
        root,
        &crate::support::commands::corr_unadjusted("topvar:40", "edges:topk=5"),
    );
}

fn prepared_correlation(root: &Path) -> (ProjectPaths, Database, GenerationHead) {
    let (paths, db) = setup(root);
    de(root);
    corr(root);
    let head = project_head(&db, OutputGroup::Corr);
    (paths, db, head)
}

fn write_network_fixture(path: &Path, genes: usize) {
    let mut matrix = String::from("gene_id\tRUN1\tRUN2\tRUN3\tRUN4\tRUN5\tRUN6\tRUN7\tRUN8\n");
    for gene in 0..genes {
        matrix.push_str(&format!("G{gene}"));
        for sample in 0..8 {
            matrix.push_str(&format!(
                "\t{}",
                (gene * 13 + sample * sample + gene * sample) % 97
            ));
        }
        matrix.push('\n');
    }
    fs::write(path, matrix).unwrap();
}

fn cancel_correlation(
    db: &Database,
    attempt: &str,
    worker: &mut Worker,
    previous: &GenerationHead,
    description: &str,
) {
    assert!(db.cancel_job(attempt).unwrap());
    assert!(!worker.wait_exit(description).success());
    assert_eq!(
        project_head(db, OutputGroup::Corr).generation_id,
        previous.generation_id
    );
}

fn retry_correlation(
    db: &Database,
    previous: &GenerationHead,
    root: &Path,
    args: &[&str],
    pool: &ResourcePool,
    held: ResourceReservation,
) -> GenerationHead {
    assert_eq!(pool.snapshot().unwrap().reservations.len(), 1);
    drop(held);
    assert_no_reservations(pool);
    success(root, args);
    let fresh = project_head(db, OutputGroup::Corr);
    assert_ne!(fresh.generation_id, previous.generation_id);
    assert_no_reservations(pool);
    fresh
}

fn check_correlation_compute_wait(residualize: bool) {
    use crate::support::worker::{block, private_pool};
    use rnaa_storage::resources::ResourceRequest;

    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let (paths, db, previous) = prepared_correlation(root);
    let (config, pool) = private_pool(&paths, root, 1, 512);
    let (args, resource) = if residualize {
        (
            corr_residualized("~ condition", "all", "edges:topk=6").to_vec(),
            ResourceRequest::compute(0, 500 * 1024 * 1024),
        )
    } else {
        (
            corr_unadjusted("topvar:40", "edges:topk=6").to_vec(),
            ResourceRequest::compute(1, 0),
        )
    };
    let held = block(&pool, &config, root, resource);
    if !residualize {
        corr(root);
        assert_eq!(project_head(&db, OutputGroup::Corr), previous);
    }
    let (mut worker, attempt) = waiting_for_capacity(
        &db,
        root,
        "corr",
        "corr.compute",
        support::commands::root_command(root).args(&args),
    );
    assert_only_reservation(&pool, &held);
    cancel_correlation(
        &db,
        &attempt,
        &mut worker,
        &previous,
        "cancelled correlation did not stop",
    );
    retry_correlation(&db, &previous, root, &args, &pool, held);
}

#[test]
fn correlation_reuses_without_capacity_and_cancels_while_waiting() {
    check_correlation_compute_wait(false);
}

#[test]
fn correlation_model_inspection_waits_without_holding_cpu_and_cancels() {
    check_correlation_compute_wait(true);
}

#[test]
fn correlation_network_waits_for_memory_without_holding_cpu_and_cancels() {
    use rnaa_storage::resources::ResourceRequest;
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let (paths, db, previous) = prepared_correlation(root);
    let mut config = rnaa_storage::ProjectConfig::load(&paths.config_path).unwrap();
    let pool_root = root.join("private-pool");
    config.resources = crate::support::worker::test_resources(&pool_root, 1, 512, 20);
    config.corr.block_rows = 1024;
    config.save(&paths.config_path).unwrap();
    let matrix_path = root.join("network-memory.tsv");
    write_network_fixture(&matrix_path, 8192);
    let pool = ResourcePool::open(&pool_root).unwrap();
    let held = crate::support::worker::block_as(
        &pool,
        &config,
        root,
        "memory-blocker",
        "test.blocker",
        ResourceRequest::compute(0, 256 * 1024 * 1024),
    );
    let args = corr_on_matrix(&matrix_path, corr_unadjusted("all", "dense"));
    let (mut worker, attempt) = waiting_for_capacity(
        &db,
        root,
        "corr",
        "corr.network",
        support::commands::root_command(root).args(args),
    );
    let waiting = pool.snapshot().unwrap();
    assert_eq!(waiting.reservations.len(), 1);
    assert_eq!(waiting.cpu_threads, 0, "waiting correlation retained CPU");
    assert_eq!(waiting.memory_bytes, 256 * 1024 * 1024);
    let connection = rusqlite::Connection::open(db.path()).unwrap();
    let payload:String=connection.query_row("SELECT payload_path FROM artifact_generations WHERE attempt_id=?1 AND state='BUILDING'",[&attempt],|row|row.get(0)).unwrap();
    assert!(
        Path::new(&payload)
            .join("metadata/.rnaa_corr_request_work.json")
            .is_file(),
        "model was not evicted to owned work state before waiting"
    );

    cancel_correlation(
        &db,
        &attempt,
        &mut worker,
        &previous,
        "cancelled correlation did not stop",
    );
    let args = corr_on_matrix(&matrix_path, corr_unadjusted("topvar:40", "edges:topk=6"));
    let fresh = retry_correlation(&db, &previous, root, &args, &pool, held);
    assert!(
        !fresh
            .payload_path
            .join("metadata/.rnaa_corr_request_work.json")
            .exists(),
        "internal work leaked into a published generation"
    );
    let mut config = rnaa_storage::ProjectConfig::load(&paths.config_path).unwrap();
    config.resources.memory_mb = 1;
    config.save(&paths.config_path).unwrap();
    success(root, &args);
    crate::support::commands::fails_with_condition(
        root,
        &crate::support::commands::corr_unadjusted("topvar:40", "edges:topk=7"),
        rnaa_storage::error::Condition::ResourceRefused,
    );
    assert_eq!(
        project_head(&db, OutputGroup::Corr).generation_id,
        fresh.generation_id
    );
    assert_no_reservations(&pool);
}

#[test]
fn cancelling_running_correlation_preserves_the_published_head_and_releases_claims() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let (paths, db, previous) = prepared_correlation(root);
    let mut config = rnaa_storage::ProjectConfig::load(&paths.config_path).unwrap();
    let pool_root = root.join("private-pool");
    config.resources.pool_root = pool_root.display().to_string();
    config.resources.cpu_threads = 1;
    config.resources.memory_mb = 512;
    config.resources.disk_headroom_mb = 0;
    config.corr.threads = 1;
    config.corr.block_rows = 64;
    config.save(&paths.config_path).unwrap();
    let input = root.join("long-running.tsv");
    write_network_fixture(&input, 4000);
    let pool = rnaa_storage::resources::ResourcePool::open(&pool_root).unwrap();
    let mut worker = Worker(
        crate::support::commands::root_command(root)
            .args([
                "corr",
                "--matrix",
                input.to_str().unwrap(),
                "--adjust",
                "none",
                "--geneset",
                "all",
                "--method",
                "kendall",
                "--out",
                "edges:topk=5",
            ])
            .stdout(Stdio::null())
            .stderr(Stdio::null())
            .spawn()
            .unwrap(),
    );
    let attempt = crate::support::worker::running_attempt_when(
        &db,
        "corr",
        &mut worker,
        Duration::from_secs(30),
        |attempt| {
            let connection = rusqlite::Connection::open(db.path()).unwrap();
            let payload: Option<String> = connection.query_row(
                "SELECT payload_path FROM artifact_generations WHERE attempt_id=?1 AND state='BUILDING'",
                [attempt], |row| row.get(0),
            ).optional().unwrap();
            let active = pool.snapshot().unwrap().reservations.iter().any(|claim| {
                claim.owner.attempt_id == attempt && claim.owner.stage == "corr.network"
            });
            let writing = payload.is_some_and(|path| {
                let directory = Path::new(&path).join("corr").join(db.project_id());
                // The final name appears only after consumed-input verification.
                // A nonempty private sibling while the network claim is active
                // proves that tiles are being written before we cancel.
                fs::read_dir(directory).is_ok_and(|entries| {
                    entries.flatten().any(|entry| {
                        entry
                            .file_name()
                            .to_str()
                            .is_some_and(|name| name.starts_with(".tmp"))
                            && entry
                                .metadata()
                                .is_ok_and(|metadata| metadata.is_file() && metadata.len() > 0)
                    })
                })
            });
            active && writing
        },
        "writing a network tile",
    );
    cancel_correlation(
        &db,
        &attempt,
        &mut worker,
        &previous,
        "running correlation did not observe cancellation",
    );
    assert_no_reservations(&pool);
}

#[test]
fn successful_analysis_and_historical_reuse_preserve_complete_run_records() {
    let (root, paths, db) = crate::support::native::temporary_project();
    db.set_run_state(
        "RUN1",
        RunState::QuantDone,
        Some("retained ingest diagnostic"),
    )
    .unwrap();
    let original = snapshot(&db);
    for (group, execute) in [
        (OutputGroup::De, de as fn(&Path)),
        (OutputGroup::Corr, corr),
    ] {
        execute(root.path());
        assert_eq!(snapshot(&db), original);
        let first = project_head(&db, group);
        execute(root.path());
        assert_eq!(snapshot(&db), original);
        assert_eq!(project_head(&db, group), first);
    }
    let status = checked_output(root.path(), &["status"]);
    let text = String::from_utf8_lossy(&status.stdout);
    assert!(text.contains("run_progress_model\tingest_and_quant_only"));
    assert!(text.contains("progress_quant\t8/8"));
    assert!(text.contains("cohort_stage\tdeseq2\tDONE"));
    assert!(text.contains("cohort_stage\tcorr\tDONE"));
    let report = json_output(root.path(), &["status", "--json"]);
    assert_eq!(report["schema_version"], 1);
    assert_eq!(report["cohort"]["ready"], true);
    assert_eq!(report["progress"]["total_runs"], 8);
    assert_eq!(report["progress"]["quant_done"], 8);
    assert_eq!(report["state_counts"]["QUANT_DONE"], 8);
    assert_eq!(report["qc_failed"], 0);
    assert_eq!(report["progress"]["normalize_done"], true);
    assert_eq!(report["progress"]["correlation_done"], true);
    assert!(
        report["stages"]
            .as_array()
            .unwrap()
            .iter()
            .any(|s| s["stage"] == "corr" && s["state"] == "DONE")
    );
    assert_eq!(snapshot(&db), original);
    assert!(
        db.list_job_attempts(100)
            .unwrap()
            .iter()
            .filter(|job| matches!(job.stage.as_str(), "deseq2" | "corr"))
            .all(|job| job.run_accession.is_none() && job.request_sha256.is_some())
    );
    assert!(crate::support::catalog::published_vst(&paths, &db).is_file());
}

#[test]
fn publication_failures_preserve_runs_previous_heads_and_ingest_diagnostics() {
    let (root, paths, db) = crate::support::native::temporary_project();
    db.set_run_state("RUN1", RunState::QuantDone, Some("ingest note"))
        .unwrap();
    de(root.path());
    corr(root.path());
    let original = snapshot(&db);
    for (group, args, stage) in [
        ("de", vec!["normalize"], "normalize"),
        ("corr", vec!["corr", "--out", "dense"], "corr"),
    ] {
        let heads = db.generation_heads().unwrap();
        let published = published_paths(&paths, &db);
        let matrix = published.de_project_dir(db.project_id()).join("vst.h5");
        let hash = compute_sha256(&matrix).unwrap();
        let connection = rusqlite::Connection::open(db.path()).unwrap();
        connection.execute_batch(&format!("CREATE TRIGGER reject_analysis_head BEFORE INSERT ON generation_heads WHEN NEW.output_group='{group}' BEGIN SELECT RAISE(ABORT,'injected analysis publication failure'); END;")).unwrap();
        let result = command(root.path(), &args);
        assert!(
            !result.status.success(),
            "{args:?} succeeded while its head write was forbidden"
        );
        assert_eq!(snapshot(&db), original);
        assert_eq!(db.generation_heads().unwrap(), heads);
        assert_eq!(compute_sha256(&matrix).unwrap(), hash);
        assert_eq!(project_stage(&db, stage).state, ProjectStageState::Failed);
        assert!(
            db.list_job_attempts(100)
                .unwrap()
                .iter()
                .any(|job| job.stage.as_str() == stage && job.state == "FAILED")
        );
        connection
            .execute_batch("DROP TRIGGER reject_analysis_head")
            .unwrap();
        success(root.path(), &args);
        assert_eq!(snapshot(&db), original);
    }
}

#[test]
fn explicit_matrix_uses_quantified_members_without_fake_de_progress() {
    let (root, _paths, db) = crate::support::native::temporary_project();
    let original = snapshot(&db);
    let input = support::native::workflow_counts_path();
    success(
        root.path(),
        &corr_on_matrix(&input, corr_unadjusted("topvar:40", "edges:topk=5")),
    );
    assert_eq!(snapshot(&db), original);
    assert_no_generation(&db, OutputGroup::De, db.project_id());
    assert_eq!(project_stage(&db, "corr").state, ProjectStageState::Done);
}

#[test]
fn custom_matrix_reuse_and_invalid_replacement_preserve_the_previous_result() {
    let (root, _, db) = crate::support::native::temporary_project();
    let matrix = support::native::copy_workflow_matrix(root.path());
    let args = corr_on_matrix(&matrix, corr_unadjusted("all", "edges:topk=5"));
    success(root.path(), &args);
    let first = project_head(&db, OutputGroup::Corr);
    success(root.path(), &args);
    assert_eq!(
        project_head(&db, OutputGroup::Corr).generation_id,
        first.generation_id
    );
    let contents = fs::read_to_string(&matrix).unwrap();
    let (header, data) = contents.split_once('\n').unwrap();
    let (gene, rest) = data.split_once('\t').unwrap();
    let (_, remaining) = rest.split_once('\t').unwrap();
    fs::write(&matrix, format!("{header}\n{gene}\tinvalid\t{remaining}")).unwrap();
    for geneset in ["all", "topvar:40"] {
        let args = corr_on_matrix(&matrix, corr_unadjusted(geneset, "edges:topk=5"));
        fails_with_condition(root.path(), &args, Condition::InvalidInput);
        assert_eq!(
            project_head(&db, OutputGroup::Corr).generation_id,
            first.generation_id
        );
    }
}

#[test]
fn narrower_cohort_progress_excludes_history_and_does_not_mark_analysis_complete() {
    let (root, _paths, db) = crate::support::native::temporary_project();
    de(root.path());
    corr(root.path());
    let original = snapshot(&db);
    let runs = db.list_runs().unwrap();
    let selectors = db.selector_contract().unwrap();
    let previous = db.active_cohort().unwrap();
    db.publish_resolved_cohort(
        &runs[..6],
        &selectors,
        previous.as_ref().map(|cohort| cohort.cohort_id.as_str()),
        |_| Ok(()),
    )
    .unwrap();
    let raw = root.path().join("excluded.fastq");
    fs::write(&raw, b"excluded history").unwrap();
    crate::support::quant::record_raw(&db, "RUN8", &raw);
    let status = checked_output(root.path(), &["status"]);
    let text = String::from_utf8_lossy(&status.stdout);
    for value in [
        "runs_catalog_total\t8",
        "runs_total\t6",
        "progress_download\t6/6",
        "progress_quant\t6/6",
        "downloaded_bytes\t0",
        "progress_deseq2\t0/1",
        "progress_corr\t0/1",
    ] {
        assert!(text.contains(value), "missing {value}: {text}");
    }
    let report = json_output(root.path(), &["status", "--json"]);
    assert_eq!(report["runs_catalog_total"], 8);
    assert_eq!(report["progress"]["total_runs"], 6);
    assert_eq!(report["progress"]["quant_done"], 6);
    assert_eq!(report["progress"]["normalize_done"], false);
    assert_eq!(report["active_runs"].as_array().unwrap().len(), 6);
    assert_eq!(snapshot(&db), original);
}

#[test]
fn analysis_progress_crash_worker() {
    let Some(root) = std::env::var_os("RNAA_ANALYSIS_PROGRESS_ROOT") else {
        return;
    };
    let stage = std::env::var("RNAA_ANALYSIS_PROGRESS_STAGE").unwrap();
    let root = Path::new(&root);
    let db = Database::open(root).unwrap();
    let lease = rnaa_storage::jobs::JobLease::try_acquire(&db, stage.parse().unwrap(), None, &[])
        .unwrap()
        .unwrap();
    lease
        .database()
        .set_project_stage_state(&stage, ProjectStageState::Running, None)
        .unwrap();
    rnaa_runtime::test_wait::announce_ready(lease.attempt_id()).unwrap();
    rnaa_runtime::test_wait::park_forever()
}

#[test]
fn killed_cohort_workers_recover_without_resetting_runs_or_live_ingest() {
    let (root, _paths, db) = crate::support::native::temporary_project();
    let mut ingest = rnaa_storage::jobs::JobLease::try_acquire(
        &db,
        rnaa_storage::jobs::JobStage::Download,
        Some("RUN8"),
        &[RunState::QuantDone],
    )
    .unwrap()
    .unwrap();
    let original = snapshot(&db);
    for stage in ["normalize", "deseq2", "corr"] {
        let (mut child, attempt) = spawn_ready(
            test_command("analysis_progress_integration::analysis_progress_crash_worker")
                .unwrap()
                .env("RNAA_ANALYSIS_PROGRESS_ROOT", root.path())
                .env("RNAA_ANALYSIS_PROGRESS_STAGE", stage)
                .stderr(Stdio::null()),
            Duration::from_secs(10),
        )
        .expect("worker did not report its analysis attempt");
        assert_eq!(snapshot(&db), original);
        assert_eq!(project_stage(&db, stage).state, ProjectStageState::Running);
        child.terminate().unwrap();
        crate::support::catalog::recover_dead_attempt(&db, &attempt);
        assert_eq!(snapshot(&db), original);
        assert_eq!(project_stage(&db, stage).state, ProjectStageState::Failed);
        assert_eq!(run_state(&db, "RUN8"), RunState::Downloading);
    }
    ingest
        .finish(
            rnaa_storage::jobs::JobOutcome::Failed,
            Some("test finished"),
        )
        .unwrap();
}
