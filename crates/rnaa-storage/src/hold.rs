//! A worker of a queue asks its counting command to begin nothing new for a while. Runs in
//! work come to their end, and downloads go on.
use crate::paths::ProjectPaths;
use std::{fs, io, path::PathBuf};

fn file(paths: &ProjectPaths) -> PathBuf {
    paths.logs_dir.join("count-nothing-new")
}

/// Whether nothing new may begin now.
pub fn is_set(paths: &ProjectPaths) -> bool {
    file(paths).exists()
}

pub fn set(paths: &ProjectPaths, wanted: bool) -> io::Result<()> {
    if wanted == is_set(paths) {
        return Ok(());
    }
    if wanted {
        fs::create_dir_all(&paths.logs_dir)?;
        return fs::write(file(paths), "");
    }
    fs::remove_file(file(paths))
}
