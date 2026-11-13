//! Shared-store analysis fixtures with distinct current raw metadata.
#![allow(dead_code)]
use super::native::setup;
use rnaa_core::{Database, ProjectConfig, ProjectPaths};
use std::{fs, path::Path};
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
            rnaa_core::metadata::ColumnSpec::new(rnaa_core::metadata::ColumnType::Ignore),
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
pub struct Worker(pub std::process::Child);
impl Drop for Worker {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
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

/// Verify the project file, immutable global content and exact durable owner.
pub fn assert_immutable_view(db: &Database, path: &Path) -> rnaa_core::ArtifactRecord {
    use rnaa_core::util::compute_sha256;
    let record = db
        .list_artifacts()
        .unwrap()
        .into_iter()
        .find(|r| Path::new(&r.path) == path)
        .expect("numerical view must be registered");
    assert!(fs::metadata(path).unwrap().permissions().readonly());
    let blob = record
        .shared_path
        .as_ref()
        .expect("numerical view requires global content");
    assert_eq!(
        record.blob_id.as_deref(),
        Some(format!("sha256:{}", record.checksum).as_str())
    );
    assert_eq!(compute_sha256(Path::new(blob)).unwrap(), record.checksum);
    assert_eq!(compute_sha256(path).unwrap(), record.checksum);
    assert!(fs::metadata(blob).unwrap().permissions().readonly());
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        let local = fs::metadata(path).unwrap();
        let global = fs::metadata(blob).unwrap();
        assert_ne!((local.dev(), local.ino()), (global.dev(), global.ino()));
        assert_eq!(local.nlink(), 1);
        assert_eq!(global.nlink(), 1);
    }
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
