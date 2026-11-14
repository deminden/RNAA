//! Capture destinations before capacity waits; check actual created files before
//! their first byte. Path-only promises cannot detect a replaced mount/directory.
use super::*;
use std::{
    cell::Cell,
    fs::{self, File},
    path::PathBuf,
};

#[derive(Debug, Clone, PartialEq, Eq)]
struct Directory {
    requested: PathBuf,
    canonical: PathBuf,
    device: u64,
    inode: u64,
}
fn identity(metadata: &fs::Metadata) -> Result<(u64, u64)> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        Ok((metadata.dev(), metadata.ino()))
    }
    #[cfg(not(unix))]
    {
        let _ = metadata;
        bail!("retained conversion requires a qualified Unix filesystem");
    }
}
fn require_private_permissions(metadata: &fs::Metadata) -> Result<()> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        if metadata.permissions().mode() & 0o077 != 0 {
            bail!("conversion staging permissions are not private");
        }
        Ok(())
    }
    #[cfg(not(unix))]
    {
        let _ = metadata;
        bail!("private conversion staging requires a qualified Unix filesystem")
    }
}
impl Directory {
    fn capture(path: &Path) -> Result<Self> {
        let canonical = fs::canonicalize(path)?;
        let metadata = fs::symlink_metadata(&canonical)?;
        if !metadata.is_dir() {
            bail!("conversion destination must be an existing directory");
        }
        let (device, inode) = identity(&metadata)?;
        Ok(Self {
            requested: path.into(),
            canonical,
            device,
            inode,
        })
    }
    fn validate(&self) -> Result<()> {
        if fs::canonicalize(&self.requested)? != self.canonical {
            bail!("conversion destination changed after location capture");
        }
        self.check_identity()
    }
    fn check_identity(&self) -> Result<()> {
        self.check_identity_and_permissions(false)
    }
    fn check_identity_and_permissions(&self, private: bool) -> Result<()> {
        // Full canonicalization belongs at admission/creation boundaries. IO
        // checkpoints still compare the exact device+inode of both accessed
        // names, without resolving every path component for every parsed cell.
        let canonical = fs::symlink_metadata(&self.canonical)?;
        let requested = fs::metadata(&self.requested)?;
        if !canonical.is_dir()
            || !requested.is_dir()
            || identity(&canonical)? != (self.device, self.inode)
            || identity(&requested)? != (self.device, self.inode)
        {
            bail!("conversion destination changed after location capture");
        }
        if private {
            require_private_permissions(&canonical)?;
            require_private_permissions(&requested)?;
        }
        Ok(())
    }
    fn file(&self, file: &File) -> Result<(u64, u64)> {
        self.validate()?;
        let metadata = file.metadata()?;
        let id = identity(&metadata)?;
        if !metadata.is_file() || id.0 != self.device {
            bail!("created conversion file is on an unadmitted filesystem");
        }
        Ok(id)
    }
}

/// Thin non-authorizing location witnesses. Capture before requesting resources
/// and retain across phases. They grant neither source nor publication authority.
#[derive(Debug, Clone)]
pub struct ConversionIo {
    project: Directory,
    private: Directory,
    staging: Directory,
    generation: Option<Directory>,
}
impl ConversionIo {
    pub fn capture(project: &Path, staging: &Path) -> Result<Self> {
        Ok(Self {
            project: Directory::capture(project)?,
            private: Directory::capture(&std::env::temp_dir())?,
            staging: Directory::capture(staging)?,
            generation: None,
        })
    }
    pub fn with_generation(&self, path: &Path) -> Result<Self> {
        self.validate()?;
        let mut value = self.clone();
        value.generation = Some(Directory::capture(path)?);
        Ok(value)
    }
    pub(super) fn with_staging(&self, path: &Path) -> Result<Self> {
        self.validate()?;
        let mut value = self.clone();
        value.staging = Directory::capture(path)?;
        Ok(value)
    }
    pub fn validate(&self) -> Result<()> {
        self.project.validate()?;
        self.private.validate()?;
        self.staging.validate()?;
        if let Some(generation) = &self.generation {
            generation.validate()?;
        }
        Ok(())
    }
    /// Check the exact captured filesystem objects during streaming IO. Full
    /// canonical-path checks also run before/after admission and file creation.
    pub fn check_io(&self) -> Result<()> {
        self.project.check_identity()?;
        self.private.check_identity()?;
        self.staging.check_identity()?;
        if let Some(generation) = &self.generation {
            generation.check_identity()?;
        }
        Ok(())
    }
    pub fn project(&self) -> &Path {
        &self.project.canonical
    }
    pub fn staging(&self) -> &Path {
        &self.staging.canonical
    }
    pub(super) fn private(&self) -> &Path {
        &self.private.canonical
    }
    pub(super) fn inputs_match(&self, other: &Self) -> Result<()> {
        self.validate()?;
        other.validate()?;
        let same = |a: &Directory, b: &Directory| {
            a.canonical == b.canonical && a.device == b.device && a.inode == b.inode
        };
        if !same(&self.project, &other.project) || !same(&self.private, &other.private) {
            bail!("conversion input locations differ from their inspection witnesses");
        }
        Ok(())
    }
    pub(super) fn freeze(
        &self,
        input: &ManifestArtifact,
        check: &impl Fn() -> Result<()>,
    ) -> Result<File> {
        self.validate()?;
        crate::frozen_hdf5::freeze_in(
            input,
            self.private(),
            &|file| {
                self.private.file(file)?;
                Ok(())
            },
            &|| {
                check()?;
                self.check_io()
            },
        )
    }
    pub(super) fn output(&self) -> Result<StagedIo> {
        self.validate()?;
        let mut builder = tempfile::Builder::new();
        builder.prefix("retained-format-");
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            builder.permissions(fs::Permissions::from_mode(0o700));
        }
        let temporary = builder.tempdir_in(self.staging())?;
        let capture = (|| {
            self.validate()?;
            let opened = File::open(temporary.path())?;
            let directory = Directory::capture(temporary.path())?;
            directory.check_identity_and_permissions(true)?;
            if directory.canonical.parent() != Some(self.staging())
                || directory.device != self.staging.device
                || identity(&opened.metadata()?)? != (directory.device, directory.inode)
            {
                bail!("created conversion directory differs from its admitted destination");
            }
            Ok(directory)
        })();
        match capture {
            Ok(directory) => Ok(StagedIo {
                locations: self.clone(),
                directory,
                file: Cell::new(None),
                temporary: Some(temporary),
            }),
            Err(error) => {
                let _ = temporary.keep();
                Err(error)
            }
        }
    }
}
pub(super) struct StagedIo {
    locations: ConversionIo,
    directory: Directory,
    file: Cell<Option<(u64, u64)>>,
    temporary: Option<tempfile::TempDir>,
}
impl StagedIo {
    pub fn path(&self) -> &Path {
        &self.directory.canonical
    }
    pub fn created(&self, file: &File) -> Result<()> {
        self.locations.validate()?;
        let identity = self.directory.file(file)?;
        self.directory.check_identity_and_permissions(true)?;
        // The codec invokes this after exclusive creation and before its first
        // header byte. Change the authenticated descriptor, never a named path.
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            file.set_permissions(fs::Permissions::from_mode(0o600))?;
        }
        require_private_permissions(&file.metadata()?)?;
        self.file.set(Some(identity));
        Ok(())
    }
    pub fn validate(&self, path: &Path) -> Result<()> {
        self.locations.check_io()?;
        self.directory.check_identity_and_permissions(true)?;
        if let Some(expected) = self.file.get() {
            let metadata = path.symlink_metadata()?;
            if !metadata.is_file()
                || metadata.file_type().is_symlink()
                || identity(&metadata)? != expected
            {
                bail!("conversion staging inode changed during writing");
            }
            require_private_permissions(&metadata)?;
        }
        Ok(())
    }
    pub fn finish(&self, path: &Path) -> Result<()> {
        self.locations.validate()?;
        self.directory.validate()?;
        self.validate(path)
    }
}
impl Drop for StagedIo {
    fn drop(&mut self) {
        if let Some(temporary) = self.temporary.take()
            && self.directory.validate().is_err()
        {
            // A substituted directory is not ours to recursively delete.
            let _ = temporary.keep();
        }
    }
}

#[cfg(test)]
mod tests;
