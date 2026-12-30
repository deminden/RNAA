//! Deterministic native download origin and project fixtures.
use super::commands::command;
use super::http::{OriginListener, RequestProgress, publisher_md5, response_headers};
use super::project::{TestProject, run_record, save_config};
use crate::support::catalog::generation_head;
use rnaa_storage::{
    Database, ProjectPaths, RemoteFile, RemoteFileKind, RunRecord, RunState,
    generations::{GenerationHead, OutputGroup},
};
use std::{
    collections::BTreeMap,
    fs,
    io::Write,
    path::Path,
    sync::{
        Arc, Mutex,
        atomic::{AtomicBool, Ordering},
        mpsc::Sender,
    },
};
#[derive(Clone)]
struct Origin {
    body: Vec<u8>,
    etag: Option<String>,
    status: u16,
}
/// How the server sends a file.
#[derive(Clone, Copy)]
struct Pace {
    /// Bytes that arrive before the server waits, or `usize::MAX` for all.
    until: usize,
    bytes_per_second: usize,
}
type Holds = Arc<Mutex<BTreeMap<String, Pace>>>;

pub struct Server {
    pub base: String,
    origins: Arc<Mutex<BTreeMap<String, Origin>>>,
    holds: Holds,
    pub offline: Arc<AtomicBool>,
    pub head: Arc<AtomicBool>,
    listener: OriginListener,
}
pub fn body(id: &str, sequence: &str) -> Vec<u8> {
    format!("@{id}\n{sequence}\n+\nIIII\n").into_bytes()
}
impl Server {
    pub fn new() -> Self {
        Self::with_request_progress(None)
    }

    pub fn with_request_progress(progress: Option<Sender<RequestProgress>>) -> Self {
        let origins = Arc::new(Mutex::new(BTreeMap::<String, Origin>::new()));
        let offline = Arc::new(AtomicBool::new(false));
        let head = Arc::new(AtomicBool::new(true));
        let holds = Holds::default();
        let (values, failed, heads) = (origins.clone(), offline.clone(), head.clone());
        let held = holds.clone();
        let listener = OriginListener::start(progress, move |mut stream, request| {
            let mut parts = request.line.split_whitespace();
            let (Some(method), Some(path)) = (parts.next(), parts.next()) else {
                return;
            };
            let value = values.lock().unwrap().get(path).cloned().unwrap_or(Origin {
                body: vec![],
                etag: None,
                status: 404,
            });
            let status = if failed.load(Ordering::SeqCst) {
                503
            } else if method == "HEAD" && !heads.load(Ordering::SeqCst) {
                405
            } else if method == "HEAD"
                && value.status == 200
                && request
                    .if_none_match
                    .as_ref()
                    .is_some_and(|tag| value.etag.as_ref() == Some(tag))
            {
                304
            } else {
                value.status
            };
            let length = if status == 200 || status == 304 {
                value.body.len()
            } else {
                0
            };
            let response = response_headers(status, length, value.etag.as_deref());
            let _ = stream.write_all(response.as_bytes());
            if method != "HEAD" && status == 200 {
                if held.lock().unwrap().contains_key(path) {
                    let (held, path) = (held.clone(), path.to_owned());
                    std::thread::spawn(move || send_held(stream, &value.body, &held, &path));
                    return;
                }
                let _ = stream.write_all(&value.body);
            }
        });
        let result = Self {
            base: format!("http://{}", listener.address),
            origins,
            holds,
            offline,
            head,
            listener,
        };
        result.origin("/a.fastq", body("a", "ACGT"), Some("\"a1\""), 200);
        result.origin("/b.fastq", body("b", "TGCA"), Some("\"b1\""), 200);
        result
    }
    pub fn origin(&self, path: &str, body: Vec<u8>, etag: Option<&str>, status: u16) {
        self.origins.lock().unwrap().insert(
            path.into(),
            Origin {
                body,
                etag: etag.map(str::to_string),
                status,
            },
        );
    }
    /// Send only the first `bytes` of a file, until `release`.
    pub fn hold(&self, path: &str, bytes: usize) {
        self.pace(path, bytes, usize::MAX);
    }
    /// Send a file slowly.
    pub fn trickle(&self, path: &str, bytes_per_second: usize) {
        self.pace(path, usize::MAX, bytes_per_second);
    }
    fn pace(&self, path: &str, until: usize, bytes_per_second: usize) {
        let pace = Pace {
            until,
            bytes_per_second,
        };
        self.holds.lock().unwrap().insert(path.into(), pace);
    }
    pub fn release(&self, path: &str) {
        self.hold(path, usize::MAX);
    }
    pub fn body(&self, path: &str) -> Vec<u8> {
        self.origins.lock().unwrap()[path].body.clone()
    }
    pub fn count(&self, method: &str) -> usize {
        self.listener.count(method)
    }
    #[track_caller]
    pub fn assert_requests(&self, expected: &[&str]) {
        let requests = self.listener.requests();
        let calls = requests
            .iter()
            .map(|line| {
                line.split_whitespace()
                    .take(2)
                    .collect::<Vec<_>>()
                    .join(" ")
            })
            .collect::<Vec<_>>();
        assert_eq!(calls.as_slice(), expected);
    }
    pub fn remote(&self, root: &Path, path: &str, name: &str, publisher: bool) -> RemoteFile {
        let value = self.origins.lock().unwrap()[path].clone();
        RemoteFile {
            url: format!("{}{path}", self.base),
            md5: publisher.then(|| publisher_md5(root, &value.body)),
            bytes: Some(value.body.len() as u64),
            kind: RemoteFileKind::Fastq,
            basename: name.into(),
            layout_change: None,
        }
    }
}
/// A byte now and then keeps the connection from being taken for dead.
fn send_held(mut stream: std::net::TcpStream, body: &[u8], holds: &Holds, path: &str) {
    let mut sent = 0;
    while sent < body.len() {
        let pace = holds.lock().unwrap()[path];
        let allowed = (sent.saturating_add(pace.bytes_per_second / 5))
            .min(pace.until)
            .min(body.len());
        let next = allowed.max((sent + 1).min(body.len() - 1)).max(sent + 1);
        let next = if allowed == body.len() { allowed } else { next };
        if stream.write_all(&body[sent..next]).is_err() {
            return;
        }
        sent = next;
        std::thread::park_timeout(std::time::Duration::from_millis(200));
    }
}

pub fn setup(root: &Path) -> (ProjectPaths, Database) {
    let (paths, db, mut config) = TestProject::new(root).parts_with_config();
    config.resources.pool_root = root.join("resources").display().to_string();
    config.resources.disk_headroom_mb = 64;
    config.download.retries = 0;
    config.download.read_timeout_seconds = 10;
    save_config(&paths, &db, &config);
    (paths, db)
}

pub struct DownloadProject {
    pub paths: ProjectPaths,
    pub db: Database,
    pub server: Server,
    _temp: tempfile::TempDir,
}

impl DownloadProject {
    pub fn new() -> Self {
        let server = Server::new();
        let (temp, paths, db) = super::project::temporary_project(setup);
        Self {
            paths,
            db,
            server,
            _temp: temp,
        }
    }

    pub fn selected() -> Self {
        let project = Self::new();
        choose(&project.db, vec![project.source("/a.fastq", true)]);
        project
    }

    pub fn root(&self) -> &Path {
        &self.paths.root
    }

    pub fn source(&self, origin: &str, publisher: bool) -> RemoteFile {
        self.server
            .remote(self.root(), origin, "reads.fastq", publisher)
    }

    pub fn fetch(&self, source: RemoteFile) -> GenerationHead {
        choose(&self.db, vec![source]);
        download(self.root());
        head(&self.db)
    }
}

pub fn choose(db: &Database, files: Vec<RemoteFile>) {
    let runs = db.list_runs().unwrap();
    if let Some(mut run) = runs.into_iter().find(|run| run.run_accession == "RUN1") {
        run.remote_files = files;
        db.upsert_run(&run).unwrap();
    } else {
        db.upsert_run(&RunRecord {
            remote_files: files,
            ..run_record(db.project_id(), "study", "RUN1", RunState::Resolved)
        })
        .unwrap();
    }
}
pub fn head(db: &Database) -> GenerationHead {
    generation_head(db, OutputGroup::Download, "RUN1")
}
pub fn download(root: &Path) {
    let result = command(root, &["download", "--concurrency", "1"]);
    assert!(
        result.status.success(),
        "{}\n{}\n{}\n{:?}",
        String::from_utf8_lossy(&result.stdout),
        String::from_utf8_lossy(&result.stderr),
        fs::read_to_string(root.join("logs/download.log")).unwrap_or_default(),
        Database::open(root).unwrap().list_job_attempts(20).unwrap(),
    );
}
