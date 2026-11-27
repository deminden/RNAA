use super::super::cleanup_paths::{self, DirectoryMode};
use super::*;
use crate::filesystem::sync_parent;
#[cfg(unix)]
use rnaa_runtime::file_identity::same_inode;
use std::fs::File;

impl Database {
    fn trash_directory(&self, relative: &Path, create: bool) -> Result<PathBuf> {
        cleanup_paths::directory(self, relative, DirectoryMode::for_creation(create))
    }
    pub(super) fn file_receipt_path(&self, id: &str, create: bool) -> Result<PathBuf> {
        uuid::Uuid::parse_str(id)?;
        let path = self
            .trash_directory(Path::new(".rnaa_support/file_trash_receipts"), create)?
            .join(format!("{id}.json"));
        if path.symlink_metadata().is_ok_and(|meta| !meta.is_file()) {
            bail!("file trash receipt must be a regular file");
        }
        Ok(path)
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
                use std::os::unix::fs::MetadataExt;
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
    pub(super) fn verified_trash_path(&self, id: &str, create: bool) -> Result<PathBuf> {
        let path = self.file_trash_path(id, create)?;
        if let Some(parent) = path.parent()
            && parent.exists()
        {
            let pending: bool = self.read_row("SELECT EXISTS(SELECT 1 FROM file_trash WHERE trash_id=?1 AND state IN ('MOVING','RESTORING'))", [id], |row| row.get(0))?;
            for entry in fs::read_dir(parent)? {
                let entry = entry?;
                if (entry.file_name() != "data"
                    && !(pending && entry.file_name() == format!(".rnaa-file-copy-{id}").as_str()))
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
        let trash = self.verified_trash_path(&value.trash_id, !restore)?;
        let (from, to) = if restore {
            (&trash, &original)
        } else {
            (&original, &trash)
        };
        match (from.exists(), to.exists()) {
            (true, false) => {
                self.verify_trash_file(from, value)?;
                // Creating a second name refuses an existing destination, unlike
                // rename. The durable intent also recovers a crash between names.
                match fs::hard_link(from, to) {
                    Ok(()) => {}
                    Err(error) if error.kind() == std::io::ErrorKind::CrossesDevices => {
                        let staging = self.copy_staging_path(value, restore)?;
                        let mut output = fs::OpenOptions::new()
                            .write(true)
                            .create(true)
                            .truncate(true)
                            .open(&staging)?;
                        std::io::copy(&mut File::open(from)?, &mut output)?;
                        output.sync_all()?;
                        self.verify_trash_file(&staging, value)?;
                        fs::hard_link(&staging, to)?;
                        fs::remove_file(staging)?;
                    }
                    Err(error) => return Err(error.into()),
                }
                sync_parent(to)?;
                self.verify_trash_file(to, value)?;
                self.verify_trash_file(from, value)?;
                fs::remove_file(from)?;
                self.verify_trash_file(to, value)?;
            }
            (true, true) => {
                // A cross-device copy may have synced its destination before a
                // crash. Exact matching bytes and the durable move intent permit
                // finishing its source unlink without replacing either copy.
                self.verify_trash_file(from, value)?;
                self.verify_trash_file(to, value)?;
                fs::remove_file(from)?;
            }
            (false, true) => self.verify_trash_file(to, value)?,
            _ => {
                return Err(Condition::InputChanged.with_message(
                    "cleanup input is missing from both original and trash locations",
                ));
            }
        }
        let staging = self.copy_staging_path(value, restore)?;
        if staging.exists() {
            fs::remove_file(staging)?;
        }
        sync_parent(from)?;
        sync_parent(to)
    }
}
