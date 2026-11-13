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
