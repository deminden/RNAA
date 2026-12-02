//! Required catalog records queried by CLI integration tests.
use rnaa_storage::{
    Database, ProjectPaths, RunState,
    eligibility::StoredEligibility,
    error::Condition,
    generations::{GenerationHead, GenerationInputBinding, OutputGroup},
    jobs::JobAttempt,
};
use rusqlite::{Connection, OpenFlags, params};
use std::{
    fs,
    path::{Path, PathBuf},
};

pub fn read_catalog(db: &Database) -> Connection {
    Connection::open_with_flags(db.path(), OpenFlags::SQLITE_OPEN_READ_ONLY).unwrap()
}

pub fn generation_count(db: &Database, group: Option<OutputGroup>) -> i64 {
    read_catalog(db)
        .query_row(
            "SELECT COUNT(*) FROM artifact_generations WHERE ?1 IS NULL OR output_group=?1",
            [group.map(|group| group.as_str())],
            |row| row.get(0),
        )
        .unwrap()
}

#[track_caller]
pub fn assert_memory_planned(db: &Database, attempt: &str, message: &str, available: u64) {
    assert!(
        db.list_events(1000).unwrap().iter().any(|event| {
            event.message == message
                && event.context["attempt_id"] == attempt
                && event.context["memory_bytes"].as_u64().unwrap() > available
        }),
        "{message} did not record memory above {available} bytes for {attempt}"
    );
}

pub fn with_rejected_artifact_insert<T>(
    db: &Database,
    kind: rnaa_storage::ArtifactKind,
    operation: impl FnOnce() -> T,
) -> T {
    let connection = Connection::open(db.path()).unwrap();
    connection.execute_batch(&format!(
        "CREATE TRIGGER reject_artifact_insert BEFORE INSERT ON artifacts
         WHEN NEW.kind='{}' BEGIN SELECT RAISE(ABORT,'injected artifact registration failure'); END;",
        kind.as_str()
    )).unwrap();
    let result = operation();
    connection
        .execute_batch("DROP TRIGGER reject_artifact_insert")
        .unwrap();
    result
}

pub fn seal_path(payload: &Path) -> PathBuf {
    payload
        .parent()
        .expect("generation payload has no parent")
        .join("seal.json")
}

#[track_caller]
pub fn read_seal(head: &GenerationHead) -> Vec<u8> {
    fs::read(seal_path(&head.payload_path))
        .unwrap_or_else(|error| panic!("cannot read seal for {}: {error}", head.generation_id))
}

pub struct PreprocessQc {
    pub mode: String,
    pub total_reads_before: i64,
    pub passed_reads: i64,
    pub failed_reads: i64,
    pub gate_passed: bool,
    pub updated_at: String,
}

#[track_caller]
pub fn preprocess_qc(db: &Database, run: &str) -> PreprocessQc {
    read_catalog(db)
        .query_row(
            "SELECT mode,total_reads_before,passed_reads,failed_reads,gate_passed,updated_at
         FROM preprocess_qc WHERE project_id=?1 AND run_accession=?2",
            params![db.project_id(), run],
            |row| {
                Ok(PreprocessQc {
                    mode: row.get(0)?,
                    total_reads_before: row.get(1)?,
                    passed_reads: row.get(2)?,
                    failed_reads: row.get(3)?,
                    gate_passed: row.get(4)?,
                    updated_at: row.get(5)?,
                })
            },
        )
        .unwrap_or_else(|error| panic!("failed to read preprocessing QC for {run}: {error}"))
}

#[track_caller]
pub fn generation_head(db: &Database, group: OutputGroup, subject: &str) -> GenerationHead {
    db.generation_head(group, subject)
        .unwrap()
        .unwrap_or_else(|| panic!("missing {group:?} head for {subject}"))
}

#[track_caller]
pub fn assert_no_generation(db: &Database, group: OutputGroup, subject: &str) {
    let selected = db.generation_head(group, subject).unwrap();
    assert!(
        selected.is_none(),
        "unexpected {group} generation for {subject}: {selected:?}"
    );
}

#[track_caller]
pub fn assert_verified_generation(db: &Database, group: OutputGroup, subject: &str) {
    let head = generation_head(db, group, subject);
    assert!(
        db.verify_selected_generation_head(&head, &rnaa_storage::Fence::never())
            .unwrap(),
        "{group} generation for {subject} did not verify"
    );
}

#[track_caller]
pub fn assert_verified_heads(db: &Database, heads: &[&GenerationHead]) {
    for head in heads {
        assert!(
            db.verify_generation_head(head).unwrap(),
            "generation {} did not verify",
            head.generation_id
        );
    }
}

#[track_caller]
pub fn project_head(db: &Database, group: OutputGroup) -> GenerationHead {
    generation_head(db, group, db.project_id())
}

#[track_caller]
pub fn project_stage(db: &Database, stage: &str) -> rnaa_storage::ProjectStageRecord {
    db.list_project_stage_states()
        .unwrap()
        .into_iter()
        .find(|record| record.stage == stage)
        .unwrap_or_else(|| panic!("missing {stage} stage"))
}

#[track_caller]
pub fn committed_history(db: &Database, group: OutputGroup, subject: &str) -> Vec<GenerationHead> {
    db.committed_generation_history(group, subject).unwrap()
}

#[track_caller]
pub fn input_binding(db: &Database, group: OutputGroup, subject: &str) -> GenerationInputBinding {
    db.generation_input_binding(group, subject)
        .unwrap()
        .unwrap_or_else(|| panic!("missing {group:?} input binding for {subject}"))
}

#[track_caller]
pub fn eligibility(db: &Database, run: &str) -> StoredEligibility {
    db.eligibility(run)
        .unwrap()
        .unwrap_or_else(|| panic!("missing eligibility for {run}"))
}

#[track_caller]
pub fn generation_entry<'a>(
    report: &'a serde_json::Value,
    head: &GenerationHead,
) -> &'a serde_json::Value {
    report["entries"]
        .as_array()
        .unwrap()
        .iter()
        .find(|entry| entry["generation_id"] == head.generation_id)
        .unwrap_or_else(|| panic!("missing report entry for {}", head.generation_id))
}

pub fn running_attempt_id(db: &Database, stage: &str) -> Option<String> {
    stage_attempts(db, stage)
        .find(|job| job.state == "RUNNING")
        .map(|job| job.attempt_id)
}

pub fn attempt_count(db: &Database, stage: &str) -> usize {
    stage_attempts(db, stage).count()
}

pub fn stage_attempts<'a>(
    db: &Database,
    stage: &'a str,
) -> impl Iterator<Item = JobAttempt> + use<'a> {
    db.list_job_attempts(1000)
        .unwrap()
        .into_iter()
        .filter(move |attempt| attempt.stage.as_str() == stage)
}

pub fn event_count(db: &Database, stage: &str, message: &str) -> usize {
    db.list_events(1000)
        .unwrap()
        .iter()
        .filter(|event| event.stage == stage && event.message == message)
        .count()
}

#[track_caller]
pub fn assert_run_failure_conditions(
    db: &Database,
    after_event: i64,
    stage: &str,
    runs: &[&str],
    expected: Condition,
) {
    let events = db.list_events(100).unwrap();
    for run in runs {
        let failure = events
            .iter()
            .take_while(|event| event.id > after_event)
            .find(|event| {
                event.stage == stage
                    && event.run_accession.as_deref() == Some(*run)
                    && event.context.get("error").is_some()
            })
            .unwrap_or_else(|| panic!("missing {stage} failure event for {run}"));
        let actual: Option<Condition> =
            serde_json::from_value(failure.context["error_condition"].clone()).unwrap();
        assert_eq!(actual, Some(expected), "{run}: {}", failure.context);
    }
}

/// Resolve paths against the currently published generation heads.
#[track_caller]
pub fn published_paths(paths: &ProjectPaths, db: &Database) -> ProjectPaths {
    paths
        .with_generation_heads(db)
        .expect("published generation paths must resolve")
}

#[track_caller]
pub fn published_vst(paths: &ProjectPaths, db: &Database) -> std::path::PathBuf {
    published_paths(paths, db)
        .de_project_dir(db.project_id())
        .join("vst.h5")
}

#[track_caller]
pub fn run_state(db: &Database, accession: &str) -> RunState {
    db.run_state(accession)
        .unwrap()
        .unwrap_or_else(|| panic!("missing run {accession}"))
}

#[track_caller]
pub fn annotated_run(db: &Database, accession: &str) -> rnaa_storage::RunRecord {
    db.list_runs()
        .unwrap()
        .into_iter()
        .find(|run| run.run_accession == accession)
        .unwrap_or_else(|| panic!("missing run {accession}"))
}

pub fn shared_owner_count(store: &rnaa_storage::shared_store::SharedStore) -> u64 {
    store.status().unwrap().iter().map(|blob| blob.owners).sum()
}

#[cfg(unix)]
#[derive(Debug, PartialEq, Eq)]
pub struct CommittedScience {
    pub generations: Vec<SealedScience>,
    requests: Vec<(String, String)>,
    heads: Vec<GenerationHead>,
}

#[cfg(unix)]
#[derive(Debug, PartialEq, Eq)]
pub struct SealedScience {
    id: String,
    inventory: String,
    pub registry: String,
    seal: Vec<u8>,
}

#[cfg(unix)]
pub fn committed_science(db: &Database) -> CommittedScience {
    let catalog = read_catalog(db);
    let generations = catalog
        .prepare(
            "SELECT generation_id, inventory_json, artifacts_json, payload_path
             FROM artifact_generations WHERE state='COMMITTED' ORDER BY generation_id",
        )
        .unwrap()
        .query_map([], |row| {
            let payload = PathBuf::from(row.get::<_, String>(3)?);
            Ok(SealedScience {
                id: row.get(0)?,
                inventory: row.get(1)?,
                registry: row.get(2)?,
                seal: fs::read(seal_path(&payload)).unwrap(),
            })
        })
        .unwrap()
        .collect::<rusqlite::Result<_>>()
        .unwrap();
    let requests = catalog
        .prepare(
            "SELECT request_sha256, request_json FROM scientific_requests ORDER BY request_sha256",
        )
        .unwrap()
        .query_map([], |row| Ok((row.get(0)?, row.get(1)?)))
        .unwrap()
        .collect::<rusqlite::Result<_>>()
        .unwrap();
    let heads = db.generation_heads().unwrap();
    CommittedScience {
        generations,
        requests,
        heads,
    }
}

/// After reaping the owner, exercise both sides of its recorded lease deadline.
#[track_caller]
pub fn recover_dead_attempt(db: &Database, attempt_id: &str) {
    let attempts = db.job_attempts([attempt_id]).unwrap();
    let attempt = &attempts[attempt_id];
    assert_eq!(attempt.state, "RUNNING");
    let expires = attempt.lease_expires_ms;
    assert_eq!(db.recover_jobs_with(|| Ok(expires - 1)).unwrap(), 0);
    // A restart can briefly take the writer lock while checking the old lease.
    // Retry recovery at the same injected time until it can observe the expiry.
    rnaa_runtime::test_wait::until(
        std::time::Duration::from_secs(5),
        "reaping the expired attempt",
        || match db.recover_jobs_with(|| Ok(expires)).unwrap() {
            0 => false,
            1 => true,
            count => panic!("recovery affected {count} resources for attempt {attempt_id}"),
        },
    );
    let expected = if attempt.cancel_requested {
        "CANCELLED"
    } else {
        "INTERRUPTED"
    };
    assert_eq!(
        db.job_attempts([attempt_id]).unwrap()[attempt_id].state,
        expected
    );
}
