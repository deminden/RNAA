use super::*;
use crate::filesystem::{
    LockMode, lock_options, rename_durable, sync_parent, try_file_lock, wait_for_file_lock,
};
use rnaa_runtime::file_identity::same_observation;
use std::fs::Metadata;

pub(crate) fn validate_hash(value: &str) -> Result<()> {
    if value.len() != 64
        || !value
            .bytes()
            .all(|byte| byte.is_ascii_digit() || (b'a'..=b'f').contains(&byte))
    {
        bail!("shared blob identity must be a lowercase SHA-256");
    }
    Ok(())
}

/// Relative names for a validated blob digest.
pub(crate) fn blob_relative(hash: &str) -> PathBuf {
    PathBuf::from(format!(
        "blobs/sha256/{}/{}/{hash}",
        &hash[..2],
        &hash[2..4]
    ))
}

pub(crate) fn trash_relative(hash: &str) -> PathBuf {
    PathBuf::from(format!("trash/{hash}.blob"))
}

pub(crate) fn copy_relative(hash: &str) -> PathBuf {
    blob_relative(hash).with_file_name(format!(".copy-{hash}"))
}

pub(crate) const COPY_PART: &str = "values.part";

#[cfg(target_os = "macos")]
pub(super) fn private_download(metadata: &Metadata) -> bool {
    use std::os::unix::fs::MetadataExt;
    metadata.is_file() && metadata.nlink() == 1 && metadata.mode() & 0o7777 == 0o400
}

impl SharedStore {
    pub(super) fn open_lock(&self, relative: &Path) -> Result<File> {
        Ok(lock_options(true).open(self.checked_path(relative, false)?)?)
    }

    /// Serialize journal-mode selection and schema initialization. SQLite's
    /// busy handler need not wait on a conflicting journal-mode change.
    pub(super) fn initialization_lock(&self) -> Result<File> {
        wait_for_file_lock(
            self.open_lock(Path::new(".locks/catalog-init.lock"))?,
            LockMode::Exclusive,
            (Duration::from_secs(15), Duration::from_millis(25)),
            &Fence::never(),
            || {
                #[cfg(test)]
                rnaa_runtime::test_wait::reached("shared catalog initialization lock");
                Ok(())
            },
        )?
        .context("shared catalog initialization is busy; retry opening the store")
    }
    pub(super) fn checked_path(&self, relative: &Path, create: bool) -> Result<PathBuf> {
        let mut path = self.root.clone();
        for component in relative.components() {
            let std::path::Component::Normal(name) = component else {
                bail!("invalid shared store relative path");
            };
            path.push(name);
            match path.symlink_metadata() {
                Ok(metadata) if metadata.file_type().is_symlink() => {
                    bail!("shared store paths must not traverse symlinks")
                }
                Ok(_) => {}
                Err(error) if error.kind() == std::io::ErrorKind::NotFound => {
                    if create {
                        match fs::create_dir(&path) {
                            Ok(()) => {}
                            Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => {}
                            Err(error) => return Err(error.into()),
                        }
                        let metadata = path.symlink_metadata()?;
                        if !metadata.is_dir() || metadata.file_type().is_symlink() {
                            bail!("shared directory was replaced while creating it");
                        }
                    }
                }
                Err(error) => return Err(error.into()),
            }
            if create {
                if !path.symlink_metadata()?.is_dir() {
                    bail!("shared directory was substituted by a file");
                }
                // Another publisher may have just created this shard. Persist
                // every managed ancestor before recording ownership of a child,
                // not only the final directory that contains the payload.
                File::open(&path)?.sync_all()?;
                sync_parent(&path)?;
            }
        }
        Ok(path)
    }
    pub(super) fn blob_path(&self, sha256: &str) -> Result<PathBuf> {
        validate_hash(sha256)?;
        self.checked_path(&blob_relative(sha256), false)
    }
    pub(super) fn trash_path(&self, sha256: &str) -> Result<PathBuf> {
        validate_hash(sha256)?;
        self.checked_path(&trash_relative(sha256), false)
    }
    pub(super) fn lock(&self, sha256: &str, shared: bool) -> Result<Option<File>> {
        validate_hash(sha256)?;
        let file = self.open_lock(Path::new(&format!(".locks/{sha256}.lock")))?;
        let mode = if shared {
            LockMode::Shared
        } else {
            LockMode::Exclusive
        };
        Ok(try_file_lock(&file, mode)?.then_some(file))
    }
    pub(super) fn move_file(&self, from: &Path, to: &Path) -> Result<()> {
        if to.exists() {
            bail!("shared move destination already exists");
        }
        self.checked_path(
            to.parent()
                .context("shared path has no parent")?
                .strip_prefix(&self.root)?,
            true,
        )?;
        rename_durable(from, to)
    }
}

impl SharedStore {
    pub(super) fn verify_file_checked(
        &self,
        path: &Path,
        sha256: &str,
        bytes: u64,
        fence: &Fence<'_>,
    ) -> Result<()> {
        self.open_verified_blob(path, sha256, bytes, fence)
            .map(drop)
    }

    pub(super) fn open_verified_blob(
        &self,
        path: &Path,
        sha256: &str,
        bytes: u64,
        fence: &Fence<'_>,
    ) -> Result<(File, Metadata)> {
        fence.poll()?;
        let observed = path.symlink_metadata()?;
        let changed = || {
            crate::error::Condition::InputChanged.with_message(format_args!(
                "shared blob changed during verification: {}",
                path.display()
            ))
        };
        if !observed.is_file() {
            return Err(changed());
        }
        let witness =
            crate::ManifestArtifact::from_sha256("SHARED_BLOB", path, sha256.into(), bytes);
        let (file, opened) = witness.open_verified_file(fence)?;
        fence.poll()?;
        if !same_observation(&observed, &opened)
            || !same_observation(&opened, &path.symlink_metadata()?)
        {
            return Err(changed());
        }
        Ok((file, opened))
    }
}

pub(super) fn protect_verified_blob(path: &Path, file: &File, verified: &Metadata) -> Result<()> {
    let current = file.metadata()?;
    let named = path.symlink_metadata()?;
    if !same_observation(verified, &current) || !same_observation(&current, &named) {
        return Err(crate::error::Condition::InputChanged
            .with_message("shared blob changed before permission hardening"));
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        if current.nlink() != 1 || named.nlink() != 1 {
            return Err(crate::error::Condition::InputChanged
                .with_message("shared blob has external hardlinks; preserve unknown views"));
        }
    }
    let permissions = current.permissions();
    if !permissions.readonly() {
        crate::filesystem::set_read_only(file, permissions)?;
    }
    file.sync_all()?;
    Ok(())
}
