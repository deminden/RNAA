use super::super::cleanup_paths::{self, DirectoryMode};
use super::*;
use crate::filesystem::sync_parent;
use crate::manifest::keep_digest;
#[cfg(unix)]
use rnaa_runtime::file_identity::same_inode;
#[cfg(unix)]
use std::os::unix::fs::{MetadataExt, OpenOptionsExt};

impl Database {
    fn trash_directory(&self, relative: &Path, create: bool) -> Result<PathBuf> {
        cleanup_paths::directory(self, relative, DirectoryMode::for_creation(create))
    }
    pub(super) fn file_receipt_path(&self, id: &str, create: bool) -> Result<PathBuf> {
        cleanup_paths::receipt_path(
            self,
            id,
            ".rnaa_support/file_trash_receipts",
            create,
            "file trash receipt",
        )
    }
    pub(super) fn file_trash_path(&self, id: &str, create: bool) -> Result<PathBuf> {
        uuid::Uuid::parse_str(id)?;
        Ok(self
            .trash_directory(Path::new(&format!("trash/files/{id}")), create)?
            .join("data"))
    }
    pub(super) fn original_file_path(&self, value: &Descriptor, create: bool) -> Result<PathBuf> {
        let root = self.canonical_project_root()?;
        let path = Path::new(&value.canonical_source);
        let parent = path.parent().context("cleanup source has no parent")?;
        self.trash_directory(parent.strip_prefix(&root)?, create)?;
        Ok(path.to_path_buf())
    }
    pub(super) fn copy_staging_path(&self, value: &Descriptor, restore: bool) -> Result<PathBuf> {
        let destination = if restore {
            self.original_file_path(value, false)?
        } else {
            self.file_trash_path(&value.trash_id, false)?
        };
        let path = destination
            .parent()
            .context("cleanup destination has no parent")?
            .join(format!(".rnaa-file-copy-{}", value.trash_id));
        // Reserved by the durable intent and checked absent before marking.
        if let Ok(metadata) = path.symlink_metadata() {
            if !metadata.is_file() {
                bail!("cleanup copy staging requires a regular file");
            }
            #[cfg(unix)]
            {
                if metadata.nlink() != 1
                    && !(metadata.nlink() == 2
                        && destination
                            .symlink_metadata()
                            .is_ok_and(|target| target.is_file() && same_inode(&target, &metadata)))
                {
                    bail!("cleanup staging has unexpected hardlink aliases");
                }
            }
        }
        Ok(path)
    }
    pub(super) fn verify_trash_file(&self, path: &Path, value: &Descriptor) -> Result<()> {
        let expected = value.source.at_path(path);
        let regular_file = match path.symlink_metadata() {
            Ok(metadata) => metadata.is_file(),
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => false,
            Err(error) => return Err(error.into()),
        };
        if !regular_file || !expected.matches_file()? {
            return Err(Condition::InputChanged.with_message(format_args!(
                "file cleanup bytes changed: {}",
                path.display()
            )));
        }
        Ok(())
    }
    /// Callers hold the cleanup pin and supply the state of the verified receipt.
    pub(super) fn verified_trash_path(
        &self,
        id: &str,
        create: bool,
        allow_staging: bool,
    ) -> Result<PathBuf> {
        let path = self.file_trash_path(id, create)?;
        if let Some(parent) = path.parent()
            && parent.exists()
        {
            let staging = format!(".rnaa-file-copy-{id}");
            for entry in fs::read_dir(parent)? {
                let entry = entry?;
                if (entry.file_name() != "data"
                    && !(allow_staging && entry.file_name() == staging.as_str()))
                    || !entry.file_type()?.is_file()
                {
                    return Err(Condition::InputChanged
                        .with_message("file trash directory contains unexpected data"));
                }
            }
        }
        Ok(path)
    }
    pub(super) fn move_cleanup_file(&self, value: &Descriptor, restore: bool) -> Result<()> {
        if let Some(producer) = &value.producer
            && self.generation_retired(producer)?
        {
            return Err(Condition::InvalidInput
                .with_message("restore the file's producer generation first"));
        }
        let original = self.original_file_path(value, restore)?;
        let trash = self.verified_trash_path(&value.trash_id, !restore, true)?;
        let (from, to) = if restore {
            (&trash, &original)
        } else {
            (&original, &trash)
        };
        let (source_exists, destination_exists) = (from.exists(), to.exists());
        if !source_exists && !destination_exists {
            return Err(Condition::InputChanged
                .with_message("cleanup input is missing from both original and trash locations"));
        }
        if source_exists {
            let linked = if destination_exists {
                #[cfg(unix)]
                let linked = same_inode(&from.symlink_metadata()?, &to.symlink_metadata()?);
                #[cfg(not(unix))]
                let linked = false;
                linked
            } else {
                let linked = self.link_cleanup_file(from, to, value)?;
                if !linked {
                    let staging = self.copy_staging_path(value, restore)?;
                    self.copy_cleanup_file(from, &staging, value)?;
                    fs::hard_link(&staging, to)?;
                    fs::remove_file(staging)?;
                }
                linked
            };
            // A replay can see the destination before its directory entry
            // was flushed. Make the name durable before removing the source.
            sync_parent(to)?;
            self.verify_moved_pair(from, to, value, linked)?;
            keep_digest(to, to, || Ok(fs::remove_file(from)?))?;
        }
        if !source_exists || !destination_exists {
            self.verify_trash_file(to, value)?;
        }
        let staging = self.copy_staging_path(value, restore)?;
        if staging.exists() {
            fs::remove_file(staging)?;
        }
        sync_parent(from)?;
        sync_parent(to)
    }

    fn link_cleanup_file(&self, from: &Path, to: &Path, value: &Descriptor) -> Result<bool> {
        #[cfg(unix)]
        {
            let source = from.symlink_metadata()?;
            let destination = to.parent().context("cleanup destination has no parent")?;
            // Across known devices the authenticated copy reads the source
            // directly. Keep the pre-link check where hard linking is possible.
            if source.is_file() && source.dev() != destination.metadata()?.dev() {
                return Ok(false);
            }
        }
        self.verify_trash_file(from, value)?;
        keep_digest(from, to, || match fs::hard_link(from, to) {
            Ok(()) => Ok(true),
            Err(error) if error.kind() == std::io::ErrorKind::CrossesDevices => Ok(false),
            Err(error) => Err(error.into()),
        })
    }

    pub(super) fn copy_cleanup_file(
        &self,
        from: &Path,
        staging: &Path,
        value: &Descriptor,
    ) -> Result<()> {
        let mut options = fs::OpenOptions::new();
        options.write(true).create(true);
        #[cfg(unix)]
        options.custom_flags(libc::O_NOFOLLOW | libc::O_NONBLOCK);
        let mut output = options.open(staging)?;
        let metadata = output.metadata()?;
        #[cfg(unix)]
        if metadata.nlink() != 1 {
            return Err(Condition::InputChanged
                .with_message("cleanup copy staging has unexpected hardlink aliases"));
        }
        if !metadata.is_file() {
            return Err(Condition::InputChanged
                .with_message("cleanup copy staging requires a regular file"));
        }
        output.set_len(0)?;
        value
            .source
            .at_path(from)
            .copy_into(&mut output, &self.ownership_fence(None))?;
        // The move verifies the synced copy at its installed name before unlinking the source.
        Ok(output.sync_all()?)
    }

    pub(super) fn verify_moved_pair(
        &self,
        from: &Path,
        to: &Path,
        value: &Descriptor,
        linked: bool,
    ) -> Result<()> {
        #[cfg(unix)]
        if linked {
            use rnaa_runtime::file_identity::same_observation;
            let witness = value.source.at_path(to);
            let (_file, observed) = witness.open_verified_file_with(
                &self.ownership_fence(None),
                crate::filesystem::open_read_only,
            )?;
            // Both names must still resolve to the authenticated file before
            // removing the original. This also rejects symlink substitutions.
            if [from, to].iter().any(|path| {
                !path
                    .symlink_metadata()
                    .is_ok_and(|named| same_observation(&observed, &named))
            }) {
                return Err(Condition::InputChanged
                    .with_message("file cleanup hardlink changed before removing its source"));
            }
            return Ok(());
        }
        #[cfg(not(unix))]
        let _ = linked;
        self.verify_trash_file(to, value)?;
        self.verify_trash_file(from, value)
    }
}
