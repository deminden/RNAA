use super::*;
use crate::filesystem::{LockMode, lock_options, try_file_lock};
use std::time::Instant;

/// A child process being started holds copies of this process's lock files until
/// it closes them, so a lock released a moment ago can still look taken.
const INHERITED_COPY_GRACE: Duration = Duration::from_millis(100);
const INHERITED_COPY_POLL: Duration = Duration::from_millis(2);

pub(super) fn resource_key(run: Option<&str>) -> String {
    run.map(|run| format!("run:{run}"))
        .unwrap_or_else(|| "analysis".into())
}

pub(super) fn writer_lock(db: &Database, resource: &str) -> Result<Option<File>> {
    let root = db
        .path()
        .parent()
        .context("database has no parent directory")?
        .join(".rnaa-locks");
    std::fs::create_dir_all(&root)?;
    let digest = hex::encode(Sha256::digest(resource.as_bytes()));
    let file = lock_options(true).open(root.join(format!("{digest}.lock")))?;
    let deadline = Instant::now() + INHERITED_COPY_GRACE;
    while !try_file_lock(&file, LockMode::Exclusive).context("failed to lock job writer")? {
        if Instant::now() >= deadline {
            return Ok(None);
        }
        thread::sleep(INHERITED_COPY_POLL);
    }
    Ok(Some(file))
}
