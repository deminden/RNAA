use super::OwnerFileIdentity;
use crate::error::{Condition, tag};
pub(super) use crate::filesystem::canonical_disk_ancestor as existing_path;
use crate::filesystem::{LockMode, lock_options, try_file_lock, wait_for_file_lock};
use anyhow::{Context, Result, bail};
use std::{
    fs::{self, File},
    path::Path,
    time::Duration,
};

pub(super) fn regular(path: &Path, create: bool) -> Result<File> {
    if let Ok(metadata) = path.symlink_metadata()
        && (!metadata.is_file() || metadata.file_type().is_symlink())
    {
        bail!(
            "resource coordination files must be regular files: {}",
            path.display()
        );
    }
    let mut options = lock_options(create);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        options.mode(0o600);
    }
    let file = options
        .open(path)
        .with_context(|| format!("cannot open resource coordination file {}", path.display()))?;
    let named = path.symlink_metadata()?;
    let opened = file.metadata()?;
    if !opened.is_file()
        || named.file_type().is_symlink()
        || identity(&opened)? != identity(&named)?
    {
        bail!("resource coordination file changed while opening it");
    }
    Ok(file)
}

#[cfg(unix)]
pub(super) fn identity(metadata: &fs::Metadata) -> Result<OwnerFileIdentity> {
    use std::os::unix::fs::MetadataExt;
    if !metadata.is_file() || metadata.nlink() != 1 {
        bail!("resource owner proof requires an unaliased regular file");
    }
    Ok(OwnerFileIdentity::of(metadata))
}
#[cfg(not(unix))]
pub(super) fn identity(_metadata: &fs::Metadata) -> Result<OwnerFileIdentity> {
    bail!("resource owner identity is supported on Unix hosts")
}

pub(super) fn remove_owner(path: &Path, expected: OwnerFileIdentity) -> Result<()> {
    let named = match path.symlink_metadata() {
        Ok(named) => named,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(()),
        Err(error) => return Err(error.into()),
    };
    if named.file_type().is_symlink() || named.len() != 0 || identity(&named)? != expected {
        bail!("resource owner lock file identity changed; its pathname is held");
    }
    fs::remove_file(path)?;
    Ok(())
}

pub(super) fn exclusive(path: &Path) -> Result<File> {
    wait_for_file_lock(
        regular(path, true)?,
        LockMode::Exclusive,
        (Duration::from_secs(15), Duration::from_millis(10)),
        &crate::Fence::never(),
        || Ok(()),
    )?
    .context("resource catalog is busy; retry")
}
pub(super) fn try_owner(path: &Path, expected: Option<OwnerFileIdentity>) -> Result<Option<File>> {
    let file = regular(path, false).map_err(|error| {
        if error
            .downcast_ref::<std::io::Error>()
            .is_some_and(|cause| cause.kind() == std::io::ErrorKind::NotFound)
        {
            tag(error, Condition::InputChanged)
        } else {
            error
        }
    })?;
    let metadata = file.metadata()?;
    let actual = identity(&metadata)?;
    if metadata.len() != 0 || expected.is_some_and(|expected| actual != expected) {
        return Err(Condition::InputChanged
            .with_message("resource owner lock file identity changed; its record is held"));
    }
    Ok(try_file_lock(&file, LockMode::Exclusive)?.then_some(file))
}
