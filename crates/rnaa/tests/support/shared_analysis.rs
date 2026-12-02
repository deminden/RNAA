//! Shared-store analysis fixtures with distinct current raw metadata.
use super::native::setup;
use super::{
    catalog::{project_head, published_paths},
    native::success,
    tables::read_json,
    worker::{assert_empty_pool, finish_workers},
};
use crate::support::worker::assert_no_reservations;
use rnaa_storage::{
    ArtifactKind, Database, ProjectConfig, ProjectPaths,
    generations::{GenerationHead, OutputGroup},
    util::{Sha256, file_checksum},
};
use serde_json::Value;
use std::{
    fs,
    path::{Path, PathBuf},
    time::Duration,
};
pub fn project(root: &Path, store: &Path, note: &str) -> (ProjectPaths, Database) {
    fs::create_dir_all(root).unwrap();
    let (paths, db) = setup(root);
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    config.storage.shared_root = store.display().to_string();
    config.resources.pool_root = store.parent().unwrap().join("pool").display().to_string();
    config.resources.cpu_threads = 1;
    config.resources.memory_mb = 512;
    config.resources.disk_headroom_mb = 0;
    if note == "consumer" {
        config.metadata.columns.insert(
            "notes".into(),
            rnaa_storage::metadata::ColumnSpec::new(rnaa_storage::metadata::ColumnType::Ignore),
        );
    }
    config.save(&paths.config_path).unwrap();
    let mut sheet = "run_accession\tcondition\tnotes\tread1_path\n".to_owned();
    for i in 0..8 {
        sheet.push_str(&format!(
            "RUN{}\t{}\t{note}\t/{note}/read{i}\n",
            i + 1,
            if i < 4 { "A" } else { "B" }
        ));
    }
    fs::write(paths.samplesheet_path(), sheet).unwrap();
    (paths, db)
}
/// Configure a temporary producer and consumer with a shared store and pool.
pub fn project_pair(
    names: [&str; 2],
) -> (tempfile::TempDir, PathBuf, [(ProjectPaths, Database); 2]) {
    let temp = tempfile::tempdir().unwrap();
    let store = temp.path().join("shared");
    let projects = [(names[0], "producer"), (names[1], "consumer")]
        .map(|(name, role)| project(&temp.path().join(name), &store, role));
    (temp, store, projects)
}

pub use crate::support::worker::Worker;

fn result_dir(paths: &ProjectPaths, db: &Database, group: OutputGroup) -> PathBuf {
    let paths = published_paths(paths, db);
    match group {
        OutputGroup::De => paths.de_project_dir(db.project_id()),
        OutputGroup::Corr => paths.corr_project_dir(db.project_id()),
        _ => panic!("expected an analysis output group"),
    }
}

pub fn manifest(paths: &ProjectPaths, db: &Database, group: OutputGroup) -> Value {
    let path = match group {
        OutputGroup::De => result_dir(paths, db, group).join("deseq2_manifest.json"),
        OutputGroup::Corr => published_paths(paths, db).manifest_path("corr", db.project_id()),
        _ => panic!("expected an analysis output group"),
    };
    read_json(path)
}

fn reused(manifest: &Value) -> bool {
    manifest["parameters"]["execution"] == "shared_result_reuse"
}

#[track_caller]
pub fn assert_reused_from(manifest: &Value, source: &GenerationHead) {
    assert!(
        reused(manifest),
        "expected shared result reuse: {}",
        manifest["parameters"]["execution"]
    );
    assert_eq!(
        manifest["parameters"]["shared_result"]["generation"]["generation_id"],
        source.generation_id
    );
}

#[track_caller]
pub fn assert_consumer_notes(path: &Path) {
    let model: Value = read_json(path);
    assert_eq!(
        model["metadata"]["schema"]["columns"]["notes"]["type"],
        "ignore"
    );
}

#[track_caller]
pub fn assert_consumer_samplesheet(path: &Path, expect_read_paths: bool) {
    let mut table = super::tables::tsv_reader().from_path(path).unwrap();
    let headers = table.headers().unwrap();
    let notes = headers.iter().position(|name| name == "notes").unwrap();
    let read = expect_read_paths.then(|| {
        headers
            .iter()
            .position(|name| name == "read1_path")
            .unwrap()
    });
    let mut count = 0;
    for record in table.records() {
        let row = record.unwrap();
        assert_eq!(&row[notes], "consumer");
        if let Some(read) = read {
            assert!(row[read].starts_with("/consumer/"));
        }
        count += 1;
    }
    assert_eq!(count, 8);
}

pub fn assert_competing_results(group: OutputGroup, args: &[&str], filename: &str) {
    let (temp, _, [(a, adb), (b, bdb)]) = project_pair(["a", "b"]);
    let root = temp.path();
    for paths in [&a, &b] {
        let mut config = ProjectConfig::load(&paths.config_path).unwrap();
        config.resources.cpu_threads = 2;
        config.resources.memory_mb = 1024;
        config.save(&paths.config_path).unwrap();
        if group == OutputGroup::Corr {
            success(&paths.root, &["normalize"]);
        }
    }
    let roots = [a.root.as_path(), b.root.as_path()];
    let mut workers =
        roots.map(|root| Worker::spawn_with_stderr(root, args, &root.join("worker.stderr")));
    finish_workers(
        &mut workers,
        roots,
        Duration::from_secs(30),
        "competing analysis workers",
    );
    let [ah, bh] = [&adb, &bdb].map(|db| project_head(db, group));
    assert_eq!(ah.request_sha256, bh.request_sha256);
    let [av, bv] = [(&a, &adb), (&b, &bdb)].map(|(paths, db)| manifest(paths, db, group));
    assert_ne!(
        reused(&av),
        reused(&bv),
        "expected exactly one computation and one reuse"
    );
    if reused(&av) {
        assert_reused_from(&av, &bh);
    } else {
        assert_reused_from(&bv, &ah);
    }
    let outputs = [(&a, &adb), (&b, &bdb)].map(|(paths, db)| {
        crate::support::catalog::assert_verified_generation(db, group, db.project_id());
        let output = result_dir(paths, db, group).join(filename);
        assert!(output.is_file(), "missing {}", output.display());
        output
    });
    if group == OutputGroup::Corr {
        assert_eq!(
            file_checksum::<Sha256>(&outputs[0]).unwrap(),
            file_checksum::<Sha256>(&outputs[1]).unwrap()
        );
    }
    assert_empty_pool(&root.join("pool"));
}

pub fn assert_publication_retry(
    group: OutputGroup,
    target: &[&str],
    previous: &[&str],
    failing: &[&str],
    rejected: ArtifactKind,
    filename: &str,
) {
    let (temp, _, [(a, adb), (b, bdb)]) = project_pair(["producer", "consumer"]);
    let root = temp.path();
    if group == OutputGroup::Corr {
        for paths in [&a, &b] {
            success(&paths.root, &["normalize"]);
        }
    }
    success(&a.root, target);
    let producer = project_head(&adb, group);
    success(&b.root, previous);
    let previous_head = project_head(&bdb, group);
    let old = result_dir(&b, &bdb, group).join(filename);
    let checksum = file_checksum::<Sha256>(&old).unwrap();
    super::catalog::with_rejected_artifact_insert(&bdb, rejected, || {
        super::commands::failure(&b.root, failing);
        assert_eq!(project_head(&bdb, group), previous_head);
        assert_eq!(file_checksum::<Sha256>(&old).unwrap(), checksum);
        assert_eq!(project_head(&adb, group), producer);
        assert_empty_pool(&root.join("pool"));
    });
    success(&b.root, target);
    assert_reused_from(&manifest(&b, &bdb, group), &producer);
    crate::support::catalog::assert_verified_generation(&bdb, group, bdb.project_id());
    assert_eq!(manifest(&a, &adb, group)["id"], adb.project_id());
    assert_empty_pool(&root.join("pool"));
}

pub fn assert_corrupt_history_fallback<T: PartialEq + std::fmt::Debug>(
    group: OutputGroup,
    args: &[&str],
    corruptible: impl Fn(&ProjectPaths, &Database) -> PathBuf,
    science: impl Fn(&ProjectPaths, &Database) -> T,
) {
    let temp = tempfile::tempdir().unwrap();
    let store = temp.path().join("shared");
    let run = |name: &str, note: &str| {
        let (paths, db) = project(&temp.path().join(name), &store, note);
        if group == OutputGroup::Corr {
            success(&paths.root, &["normalize"]);
        }
        success(&paths.root, args);
        (paths, db)
    };
    let corrupt = |paths: &ProjectPaths, db: &Database, bytes: &[u8]| {
        let path = corruptible(paths, db);
        overwrite(&path, bytes);
        path
    };

    let (a, adb) = run("a", "producer");
    let original = project_head(&adb, group);
    let expected = science(&a, &adb);
    let (b, bdb) = run("b", "consumer");
    assert_reused_from(&manifest(&b, &bdb, group), &original);
    let newer = corrupt(&b, &bdb, b"corrupt newer candidate");
    let (c, cdb) = run("c", "third");
    assert_reused_from(&manifest(&c, &cdb, group), &original);
    let older = corrupt(&a, &adb, b"corrupt older candidate");
    let newest = corrupt(&c, &cdb, b"corrupt newest candidate");

    let (d, ddb) = run("d", "fourth");
    assert!(!reused(&manifest(&d, &ddb, group)));
    assert_eq!(science(&d, &ddb), expected);
    for (path, bytes) in [
        (newer, b"corrupt newer candidate".as_slice()),
        (older, b"corrupt older candidate".as_slice()),
        (newest, b"corrupt newest candidate".as_slice()),
    ] {
        assert_eq!(fs::read(path).unwrap(), bytes);
    }
}

pub fn start_shared_request_wait(
    db: &Database,
    root: &Path,
    stage: &str,
    request: &str,
    command: &mut std::process::Command,
) -> (Worker, String) {
    let worker = super::worker::ObservedWorker::start(
        root,
        "worker",
        command,
        &[&["waiting for shared scientific result producer", request]],
    );
    worker.wait(Duration::from_secs(20), "shared producer wait");
    let job = super::catalog::stage_attempts(db, stage)
        .find(|job| job.state == "RUNNING" && job.request_sha256.as_deref() == Some(request))
        .expect("shared request wait has no matching catalog owner");
    (worker.process, job.attempt_id)
}

#[derive(Clone, Copy)]
pub enum WaitChange {
    Cancel,
    Metadata,
    Settings,
    None,
}

pub fn assert_producer_wait(
    paths: &ProjectPaths,
    db: &Database,
    store: &rnaa_storage::shared_store::SharedStore,
    key: &rnaa_storage::shared_store::SharedResultKey,
    args: &[&str],
    group: OutputGroup,
    change: WaitChange,
) {
    use rnaa_storage::{Fence, error::Condition, resources::ResourcePool};
    let root = &paths.root;
    let pool = ResourcePool::open(&root.parent().unwrap().join("pool")).unwrap();
    let previous = project_head(db, group);
    let last_event = db.list_events(1).unwrap()[0].id;
    let held = store
        .claim_result_key(group, key, db, Duration::ZERO, &Fence::never(), None)
        .unwrap();
    let attempt_files = tempfile::tempdir_in(root).unwrap();
    let metrics = attempt_files.path().join("metrics.json");
    let (mut worker, attempt) = start_shared_request_wait(
        db,
        root,
        args[0],
        key.digest(),
        super::commands::measured_command(root, &metrics).args(args),
    );
    let snapshot = pool.snapshot().unwrap();
    assert_eq!((snapshot.cpu_threads, snapshot.memory_bytes), (0, 0));
    assert!(snapshot.reservations.is_empty());
    assert_eq!(project_head(db, group), previous);
    let mut restore = None;
    let expected = match change {
        WaitChange::Cancel => {
            assert!(db.cancel_job(&attempt).unwrap());
            Some(Condition::Cancelled)
        }
        WaitChange::Metadata => {
            let sheet = paths.samplesheet_path();
            let original = fs::read_to_string(&sheet).unwrap();
            fs::write(&sheet, original.replace("consumer", "modified")).unwrap();
            restore = Some((sheet, original));
            Some(Condition::InputChanged)
        }
        WaitChange::Settings => {
            let original = fs::read_to_string(&paths.config_path).unwrap();
            let mut config = ProjectConfig::load(&paths.config_path).unwrap();
            config.metadata.minimum_replicates += 1;
            config.save(&paths.config_path).unwrap();
            restore = Some((paths.config_path.clone(), original));
            Some(Condition::InputChanged)
        }
        WaitChange::None => None,
    };
    drop(held);
    let read_stderr = || fs::read_to_string(root.join("worker.stderr")).unwrap_or_default();
    let status = worker.wait_exit_with(Duration::from_secs(15), || {
        format!("worker did not stop: {}", read_stderr())
    });
    if let Some(expected) = expected {
        super::commands::assert_failure_condition(status, &metrics, expected);
        assert_eq!(project_head(db, group), previous);
    } else {
        assert!(status.success(), "{}", read_stderr());
        assert_ne!(project_head(db, group), previous);
        assert!(reused(&manifest(paths, db, group)));
    }
    if matches!(change, WaitChange::Settings) {
        assert!(
            db.list_events(100)
                .unwrap()
                .iter()
                .all(|event| event.id <= last_event
                    || !matches!(
                        event.message.as_str(),
                        "adjustment resources admitted"
                            | "complete scientific correlation result reused across projects"
                    )),
            "stale settings reached correlation execution"
        );
    }
    if let Some((path, original)) = restore {
        fs::write(path, original).unwrap();
    }
    assert_no_reservations(&pool);
}

/// Deliberately corrupt a private immutable view without changing shared peers.
pub fn make_writable(path: &Path) {
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        let mode = fs::metadata(path).unwrap().permissions().mode() | 0o200;
        fs::set_permissions(path, fs::Permissions::from_mode(mode)).unwrap();
    }
    #[cfg(not(unix))]
    {
        let mut permissions = fs::metadata(path).unwrap().permissions();
        permissions.set_readonly(false);
        fs::set_permissions(path, permissions).unwrap();
    }
}

#[track_caller]
pub fn overwrite(path: impl AsRef<Path>, bytes: impl AsRef<[u8]>) {
    let path = path.as_ref();
    make_writable(path);
    fs::write(path, bytes)
        .unwrap_or_else(|error| panic!("cannot overwrite {}: {error}", path.display()));
}

#[track_caller]
pub fn assert_independent_read_only<const N: usize>(paths: [&Path; N]) {
    let files = paths.map(|path| fs::metadata(path).unwrap());
    assert!(
        files.iter().all(|file| file.permissions().readonly()),
        "{paths:?}"
    );
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        let identities: std::collections::BTreeSet<_> = files
            .iter()
            .map(|file| {
                assert_eq!(file.nlink(), 1);
                (file.dev(), file.ino())
            })
            .collect();
        assert_eq!(identities.len(), N, "{paths:?}");
    }
}

#[track_caller]
pub fn assert_shared_file(local: &Path, shared: &Path, checksum: &str) {
    use rnaa_storage::util::{Sha256, file_checksum};
    assert_independent_read_only([local, shared]);
    for path in [local, shared] {
        assert_eq!(
            file_checksum::<Sha256>(path).unwrap(),
            checksum,
            "{}",
            path.display()
        );
    }
}

#[cfg(unix)]
pub fn migrate_views(
    root: &Path,
    store: &Path,
    generations: &[&GenerationHead],
    apply: bool,
) -> Value {
    let mut args = vec![
        "storage",
        "--shared-root",
        store.to_str().unwrap(),
        "migrate-views",
    ];
    for head in generations {
        args.extend(["--generation", head.generation_id.as_str()]);
    }
    if apply {
        args.push("--apply");
    }
    super::commands::json_output(root, &args)
}

#[cfg(unix)]
pub fn collect_shared_blobs(
    store: &rnaa_storage::shared_store::SharedStore,
) -> rnaa_storage::shared_store::GcReport {
    store
        .gc(rnaa_storage::shared_store::GcOptions {
            apply: true,
            purge_expired: true,
            trash_days: 0,
        })
        .unwrap()
}

/// Verify the project file, immutable global content and exact durable owner.
pub fn assert_immutable_view(db: &Database, path: &Path) -> rnaa_storage::ArtifactRecord {
    let record = db
        .list_artifacts()
        .unwrap()
        .into_iter()
        .find(|r| Path::new(&r.path) == path)
        .expect("numerical view must be registered");
    let blob = record
        .shared_path
        .as_ref()
        .expect("numerical view requires global content");
    assert_eq!(
        record.blob_id.as_deref(),
        Some(format!("sha256:{}", record.checksum).as_str())
    );
    assert_shared_file(path, Path::new(blob), &record.checksum);
    let root = db.path().parent().unwrap();
    let config = ProjectConfig::load(&root.join("rnaa.toml")).unwrap();
    let shared = std::path::PathBuf::from(config.storage.shared_root);
    let shared = if shared.is_absolute() {
        shared
    } else {
        root.join(shared)
    };
    let catalog = rusqlite::Connection::open(shared.join("catalog.sqlite3")).unwrap();
    let (state, generation): (String, Option<String>) = catalog.query_row(
        "SELECT state,generation_id FROM owners WHERE sha256=?1 AND project_db=?2 AND project_id=?3 AND artifact_path=?4",
        rusqlite::params![record.checksum, fs::canonicalize(db.path()).unwrap().display().to_string(), db.project_id(), record.path], |row| Ok((row.get(0)?, row.get(1)?)),
    ).unwrap();
    let current = db
        .generation_heads()
        .unwrap()
        .into_iter()
        .find(|head| path.starts_with(&head.payload_path))
        .unwrap();
    assert_eq!(state, "COMMITTED");
    assert_eq!(generation.as_deref(), Some(current.generation_id.as_str()));
    let methods = db
        .list_events(100)
        .unwrap()
        .into_iter()
        .filter(|event| event.message == "analysis shared views prepared")
        .filter_map(|event| {
            event.context["methods"][&record.path]
                .as_str()
                .map(str::to_owned)
        })
        .collect::<Vec<_>>();
    assert!(
        methods
            .iter()
            .any(|method| matches!(method.as_str(), "reflink" | "copy")),
        "actual view method must be recorded for {}",
        record.path
    );
    record
}

pub fn assert_copied_view(
    source: (&Database, &Path),
    target: (&Database, &Path),
) -> rnaa_storage::ArtifactKind {
    let from = assert_immutable_view(source.0, source.1);
    let to = assert_immutable_view(target.0, target.1);
    assert_eq!(from.kind, to.kind);
    assert_eq!(from.checksum, to.checksum, "{}", source.1.display());
    assert_independent_read_only([source.1, target.1]);
    to.kind
}
