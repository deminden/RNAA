//! Native pipeline fixtures shared by dependency and QC recovery scenarios.
use super::commands::{root_command, success};
use super::http::{OriginListener, RequestProgress, publisher_md5, response_headers};
use super::project::{TestProject, run_record, save_config, write_reference_sources};
use super::worker::ObservedWorker;
use crate::support::catalog::{committed_history, generation_head};
use rnaa_storage::{
    Database, ProjectConfig, ProjectPaths, RemoteFile, RemoteFileKind, RunRecord, RunState,
    generations::{GenerationHead, OutputGroup},
};
use std::{
    fs,
    io::Write,
    path::Path,
    sync::{
        Arc, Condvar, Mutex,
        atomic::{AtomicBool, Ordering},
        mpsc::{self, Receiver, Sender},
    },
    time::Duration,
};
pub fn sequence() -> String {
    let mut state = 1729u64;
    super::quant::fixture_sequence(1024, &mut state)
}
pub fn reference_sources(root: &Path, config: &mut ProjectConfig) {
    write_reference_sources(
        root,
        config,
        &format!(">tx1\n{}\n", sequence()),
        "chr1\tsynthetic\ttranscript\t1\t1024\t.\t+\t.\tgene_id \"G1\"; transcript_id \"tx1\"; gene_name \"Gene1\";\n",
    );
}
pub fn reads() -> Vec<u8> {
    let seq = sequence();
    (0..32)
        .map(|i| {
            format!(
                "@read{i}\n{}\n+\n{}\n",
                &seq[50 + i * 13..150 + i * 13],
                "I".repeat(100)
            )
        })
        .collect::<String>()
        .into_bytes()
}

pub fn altered_reads() -> Vec<u8> {
    let mut body = reads();
    alter_first_base(&mut body);
    body
}

pub fn alter_first_base(body: &mut [u8]) {
    let offset = body.iter().position(|byte| *byte == b'\n').unwrap() + 1;
    body[offset] = if body[offset] == b'A' { b'C' } else { b'A' };
}

pub struct Source {
    pub url: String,
    pub failed: Arc<AtomicBool>,
    pub alternate: Arc<AtomicBool>,
    pub low_quality: Arc<AtomicBool>,
    truncate_body: Arc<AtomicBool>,
    body_ready: Receiver<()>,
    body_gate: Arc<(Mutex<bool>, Condvar)>,
    listener: OriginListener,
}
impl Source {
    pub fn new() -> Self {
        Self::with_request_progress(None)
    }

    pub fn with_request_progress(progress: Option<Sender<RequestProgress>>) -> Self {
        let failed = Arc::new(AtomicBool::new(false));
        let alternate = Arc::new(AtomicBool::new(false));
        let low_quality = Arc::new(AtomicBool::new(false));
        let truncate_body = Arc::new(AtomicBool::new(false));
        let truncate = Arc::clone(&truncate_body);
        let body_gate = Arc::new((Mutex::new(false), Condvar::new()));
        let (prefix_sent, body_ready) = mpsc::channel();
        let gate = Arc::clone(&body_gate);
        let reject = low_quality.clone();
        let changed = alternate.clone();
        let fail = failed.clone();
        let listener = OriginListener::start(progress, move |mut stream, request| {
            let is_get = request.line.starts_with("GET ");
            let alternate = changed.load(Ordering::SeqCst);
            let mut body = if alternate { altered_reads() } else { reads() };
            if reject.load(Ordering::SeqCst) {
                for byte in &mut body {
                    if *byte == b'I' {
                        *byte = b'!';
                    }
                }
            }
            if fail.load(Ordering::SeqCst) {
                body[0] = b'X';
            }
            let etag = if alternate {
                "\"fixture-v2\""
            } else {
                "\"fixture-v1\""
            };
            let response = response_headers(200, body.len(), Some(etag));
            let _ = stream.write_all(response.as_bytes());
            if is_get && truncate.swap(false, Ordering::SeqCst) {
                let _ = stream.write_all(&body[..body.len() / 2]);
                return;
            }
            let (paused, released) = &*gate;
            let delay_body = is_get && *paused.lock().unwrap();
            if delay_body {
                let split = body.len() / 2;
                if stream.write_all(&body[..split]).is_err() {
                    return;
                }
                let _ = prefix_sent.send(());
                drop(
                    released
                        .wait_while(paused.lock().unwrap(), |paused| *paused)
                        .unwrap(),
                );
                let _ = stream.write_all(&body[split..]);
            } else {
                let _ = stream.write_all(&body);
            }
        });
        Self {
            url: format!("http://{}/RUN1.fastq", listener.address),
            failed,
            alternate,
            low_quality,
            truncate_body,
            body_ready,
            body_gate,
            listener,
        }
    }
}
impl Source {
    pub fn get_count(&self) -> usize {
        self.listener.count("GET")
    }

    pub fn truncate_next_body(&self) {
        self.truncate_body.store(true, Ordering::SeqCst);
    }

    pub fn wait_for_paused_body(&self) {
        self.body_ready
            .recv_timeout(Duration::from_secs(15))
            .unwrap_or_else(|error| {
                panic!(
                    "no paused HTTP response: {error}; requests: {:?}",
                    self.listener.requests()
                )
            });
    }

    pub fn set_body_paused(&self, paused: bool) {
        let (state, released) = &*self.body_gate;
        *state.lock().unwrap() = paused;
        if !paused {
            released.notify_all();
        }
    }

    pub fn request_count(&self) -> usize {
        self.listener.requests().len()
    }

    #[track_caller]
    pub fn assert_requests(&self, expected: usize, db: &Database) {
        assert_eq!(
            self.request_count(),
            expected,
            "HTTP: {:?}; Recovery events: {:#?}; attempts: {:#?}",
            self.listener.requests(),
            db.list_events(150)
                .unwrap()
                .into_iter()
                .filter(|event| matches!(
                    event.stage.as_str(),
                    "download" | "preprocess" | "quant" | "recovery"
                ))
                .collect::<Vec<_>>(),
            db.list_job_attempts(30).unwrap()
        );
    }
}

impl Drop for Source {
    fn drop(&mut self) {
        self.set_body_paused(false);
    }
}

pub fn spawn_recovery(
    root: &Path,
    name: &str,
    args: &[&str],
    follow: Option<&str>,
) -> ObservedWorker {
    let mut command = root_command(root);
    command
        .args(args)
        .env("RUST_LOG", "info,rnaa::ingest::recovery::interrupted=debug");
    let trace = follow.map(|attempt| ["following active dependency producer", attempt]);
    let boundary = trace.as_ref().map(|parts| parts.as_slice());
    let worker = ObservedWorker::start(root, name, &mut command, boundary.as_slice());
    if boundary.is_some() {
        worker.wait(Duration::from_secs(15), "observing the dependency owner");
    }
    worker
}

pub fn compete_for_recovery(root: &Path, args: &[&str], db: &Database, source: &Source) {
    source.set_body_paused(true);
    let mut producer = spawn_recovery(root, "producer", args, None);
    source.wait_for_paused_body();
    producer.process.assert_running("recovery producer exited");
    let attempt = db.latest_run_job("RUN1").unwrap().unwrap();
    assert_eq!(attempt.stage.as_str(), "download");
    let mut follower = spawn_recovery(root, "follower", args, Some(&attempt.attempt_id));
    source.set_body_paused(false);
    for worker in [&mut producer, &mut follower] {
        worker.assert_status(Duration::from_secs(25), true);
    }
}

pub fn setup(root: &Path, source: Option<&Source>, retention: &str) -> (ProjectPaths, Database) {
    setup_configured(root, source, retention, true, |_| {})
}

pub fn local_project(retention: &str) -> (tempfile::TempDir, ProjectPaths, Database) {
    super::project::temporary_project(|root| setup(root, None, retention))
}

pub fn remote_project(retention: &str) -> (tempfile::TempDir, Source, ProjectPaths, Database) {
    remote_project_with_checksum(retention, true)
}

pub fn remote_project_with_checksum(
    retention: &str,
    publisher_checksum: bool,
) -> (tempfile::TempDir, Source, ProjectPaths, Database) {
    let source = Source::new();
    let (temp, paths, db) = super::project::temporary_project(|root| {
        setup_configured(root, Some(&source), retention, publisher_checksum, |_| {})
    });
    (temp, source, paths, db)
}

#[track_caller]
pub fn assert_blocked(db: &Database, purpose: &str) {
    let event = db
        .list_events(100)
        .unwrap()
        .into_iter()
        .find(|event| {
            event.stage == "recovery"
                && event.run_accession.as_deref() == Some("RUN1")
                && event.context["purpose"] == purpose
        })
        .expect("missing recovery plan for RUN1");
    assert_eq!(event.context["action"], "blocked", "{}", event.context);
}

pub fn setup_with_config(
    root: &Path,
    source: Option<&Source>,
    retention: &str,
    configure: impl FnOnce(&mut ProjectConfig),
) -> (ProjectPaths, Database) {
    setup_configured(root, source, retention, true, configure)
}

fn setup_configured(
    root: &Path,
    source: Option<&Source>,
    retention: &str,
    publisher_checksum: bool,
    configure: impl FnOnce(&mut ProjectConfig),
) -> (ProjectPaths, Database) {
    let (paths, db, mut config) = TestProject::new(root).parts_with_config();
    reference_sources(root, &mut config);
    config.resources.pool_root = root.join("resources").display().to_string();
    config.resources.disk_headroom_mb = 64;
    config.quant.preprocess = true;
    config.quant.preprocess_threads = 1;
    config.quant.worker_budget = 1;
    config.quant.threads = 1;
    config.download.retries = 1;
    config.download.backoff_seconds = vec![0];
    // Native pipelines run concurrently in this suite; keep scheduling delays
    // from becoming transport retries. Dedicated HTTP tests cover finite stalls.
    config.download.read_timeout_seconds = 10;
    config.download.max_transfer_seconds = 60;
    configure(&mut config);
    save_config(&paths, &db, &config);
    let reads = reads();
    let remotes = source
        .map(|source| {
            let md5 = publisher_checksum.then(|| publisher_md5(root, &reads));
            vec![
                RemoteFile {
                    url: source.url.clone(),
                    md5,
                    bytes: Some(reads.len() as u64),
                    kind: RemoteFileKind::Fastq,
                    basename: "RUN1.fastq".into(),
                    layout_change: None,
                },
                RemoteFile {
                    url: source.url.replace("RUN1.fastq", "RUN1.sra"),
                    md5: None,
                    bytes: None,
                    kind: RemoteFileKind::Sra,
                    basename: "RUN1.sra".into(),
                    layout_change: None,
                },
            ]
        })
        .unwrap_or_default();
    db.upsert_run(&RunRecord {
        sample_accession: Some("BIO1".into()),
        remote_files: remotes,
        ..run_record(
            db.project_id(),
            "synthetic",
            "RUN1",
            if source.is_some() {
                RunState::Resolved
            } else {
                RunState::Verified
            },
        )
    })
    .unwrap();
    if source.is_some() {
        success(root, &["download"]);
    } else {
        let dir = paths.raw_run_dir("RUN1");
        fs::create_dir_all(&dir).unwrap();
        let path = dir.join("RUN1.fastq");
        fs::write(&path, reads).unwrap();
        super::quant::record_raw(&db, "RUN1", &path);
    }
    success(root, &["quant", "--fastq-retention", retention]);
    (paths, db)
}

#[track_caller]
pub fn assert_history(db: &Database, expected: usize, groups: &[OutputGroup]) {
    for &group in groups {
        assert_eq!(
            committed_history(db, group, "RUN1").len(),
            expected,
            "{group}"
        );
    }
}

pub fn head(db: &Database, group: OutputGroup) -> GenerationHead {
    generation_head(db, group, "RUN1")
}

#[track_caller]
pub fn quantify(root: &Path, db: &Database, args: &[&str]) -> GenerationHead {
    success(root, args);
    head(db, OutputGroup::Quant)
}

pub const ORIGINAL_QUANT: [&str; 3] = ["quant", "--single-fragment-length", "200"];
pub const REPLACEMENT_QUANT: [&str; 3] = ["quant", "--single-fragment-length", "180"];

pub fn with_retention<'a>(
    [command, option, length]: [&'a str; 3],
    retention: &'a str,
) -> [&'a str; 5] {
    [command, option, length, "--fastq-retention", retention]
}

pub fn replace(root: &Path, retention: &str) {
    success(root, &with_retention(REPLACEMENT_QUANT, retention));
}
