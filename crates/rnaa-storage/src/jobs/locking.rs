use super::*;
use crate::filesystem::{LockMode, lock_options, try_file_lock};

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
    let held = try_file_lock(&file, LockMode::Exclusive).context("failed to lock job writer")?;
    Ok(held.then_some(file))
}
