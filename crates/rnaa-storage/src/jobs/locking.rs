use super::*;
use crate::filesystem::{LockMode, lock_options, try_file_lock};
use std::time::Instant;

/// A child process being started holds copies of this process's lock files until
/// it closes them, so a lock released a moment ago can still look taken. That
/// takes longer on a computer with more work than processors.
const INHERITED_COPY_GRACE: Duration = Duration::from_secs(2);
const INHERITED_COPY_POLL: Duration = Duration::from_millis(5);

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
        // A recorded attempt owns the lock itself, so waiting cannot help.
        let owned = db.read_row(
            "SELECT EXISTS(SELECT 1 FROM job_attempts
             WHERE project_id = ?1 AND resource = ?2 AND state = 'RUNNING')",
            params![db.project_id(), resource],
            |row| row.get::<_, bool>(0),
        )?;
        if owned || Instant::now() >= deadline {
            return Ok(None);
        }
        thread::sleep(INHERITED_COPY_POLL);
    }
    Ok(Some(file))
}
