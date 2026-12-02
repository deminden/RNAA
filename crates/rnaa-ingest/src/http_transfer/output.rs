//! Durable checkpoints for direct and private transfer writers.
use anyhow::Result;
use rnaa_storage::Fence;
#[cfg(target_os = "macos")]
use rnaa_storage::manifest::HfsWriteProof;
use std::{
    fs::{File, OpenOptions},
    io::{self, Read, Write},
    path::Path,
};

pub(super) struct TransferOutput {
    pub file: File,
    #[cfg(any(target_os = "linux", target_os = "macos"))]
    private: Option<PrivateOutput>,
}

#[cfg(any(target_os = "linux", target_os = "macos"))]
enum PrivateOutput {
    #[cfg(target_os = "macos")]
    CheckpointClone(PrivateFileSlot),
    #[cfg(target_os = "macos")]
    HfsArchive(HfsWriteProof, PrivateFileSlot),
    PublicationCopy(File, PrivateFileSlot),
}

/// Completed transfer bytes and their share of the process's descriptor budget.
#[derive(Debug)]
pub(crate) struct PrivateTransferFile {
    #[cfg(any(target_os = "linux", target_os = "macos"))]
    pub(crate) file: File,
    #[cfg(any(target_os = "linux", target_os = "macos"))]
    _slot: PrivateFileSlot,
    #[cfg(any(target_os = "linux", target_os = "macos"))]
    publication_copy: bool,
    #[cfg(target_os = "macos")]
    pub(crate) hfs: Option<HfsWriteProof>,
}

impl PrivateTransferFile {
    pub fn is_publication_copy(&self) -> bool {
        #[cfg(any(target_os = "linux", target_os = "macos"))]
        return self.publication_copy;
        #[cfg(not(any(target_os = "linux", target_os = "macos")))]
        false
    }

    #[cfg(any(target_os = "linux", target_os = "macos"))]
    pub(crate) fn can_clone_or_link(&self) -> bool {
        #[cfg(target_os = "macos")]
        return self.hfs.is_none();
        #[cfg(target_os = "linux")]
        true
    }
}

impl TransferOutput {
    pub fn open(
        path: &Path,
        private_output: bool,
        mirror: Option<&Path>,
        track_hfs: bool,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        #[cfg(target_os = "macos")]
        if private_output && let Some(slot) = private_slot(path) {
            use std::os::unix::fs::MetadataExt;
            let file = tempfile::tempfile_in(parent(path))?;
            if file.metadata()?.nlink() == 0 && publish_snapshot(&file, path, fence)? {
                return Ok(Self {
                    file,
                    private: Some(PrivateOutput::CheckpointClone(slot)),
                });
            }
        }
        #[cfg(target_os = "macos")]
        if track_hfs && let Some(slot) = PrivateFileSlot::try_acquire() {
            match HfsWriteProof::create(path, 0o600) {
                Ok((file, proof)) => {
                    return Ok(Self {
                        file,
                        private: proof.map(|proof| PrivateOutput::HfsArchive(proof, slot)),
                    });
                }
                Err(error) if error.kind() == io::ErrorKind::AlreadyExists => {}
                Err(error) => return Err(error.into()),
            }
        }
        #[cfg(not(target_os = "macos"))]
        let _ = (private_output, track_hfs, fence);
        #[cfg(not(any(target_os = "linux", target_os = "macos")))]
        let _ = mirror;
        Ok(Self {
            file: OpenOptions::new()
                .create(true)
                .write(true)
                .truncate(true)
                .open(path)?,
            #[cfg(any(target_os = "linux", target_os = "macos"))]
            private: open_publication_copy(mirror),
        })
    }

    /// Clone a resumable prefix without allocating another copy of its blocks.
    /// The caller authenticates the unlinked file before appending any bytes.
    #[cfg(target_os = "macos")]
    pub fn private_prefix(path: &Path, bytes: u64) -> Result<Option<Self>> {
        use std::{
            fs,
            os::unix::fs::{MetadataExt, OpenOptionsExt},
        };

        let Some(slot) = private_slot(path) else {
            return Ok(None);
        };
        let Ok(source) = rnaa_storage::filesystem::open_read_only(path) else {
            return Ok(None);
        };
        let metadata = source.metadata()?;
        if !metadata.is_file() || metadata.len() < bytes {
            return Ok(None);
        }
        let staging = tempfile::tempdir_in(parent(path))?;
        let directory = File::open(staging.path())?;
        let name = std::ffi::OsStr::new("prefix");
        if !rnaa_storage::filesystem::try_clone_file(&source, &directory, name)? {
            return Ok(None);
        }
        let staged = staging.path().join(name);
        let file = OpenOptions::new()
            .read(true)
            .write(true)
            .custom_flags(libc::O_NOFOLLOW | libc::O_NONBLOCK)
            .open(&staged)?;
        fs::remove_file(staged)?;
        let observed = file.metadata()?;
        if !observed.is_file() || observed.nlink() != 0 || observed.len() < bytes {
            return Ok(None);
        }
        if observed.len() > bytes {
            file.set_len(bytes)?;
        }
        Ok(Some(Self {
            file,
            private: Some(PrivateOutput::CheckpointClone(slot)),
        }))
    }

    #[cfg(not(target_os = "macos"))]
    pub fn private_prefix(_path: &Path, _bytes: u64) -> Result<Option<Self>> {
        Ok(None)
    }

    /// Keep one descriptor through prefix verification, truncation and append.
    pub fn resume(path: &Path, mirror: Option<&Path>) -> Option<Self> {
        let mut options = OpenOptions::new();
        options.read(true).append(true);
        #[cfg(unix)]
        {
            use std::os::unix::fs::OpenOptionsExt;
            options.custom_flags(libc::O_NOFOLLOW | libc::O_NONBLOCK);
        }
        let file = options.open(path).ok()?;
        #[cfg(not(any(target_os = "linux", target_os = "macos")))]
        let _ = mirror;
        file.metadata().ok()?.is_file().then_some(Self {
            file,
            #[cfg(any(target_os = "linux", target_os = "macos"))]
            private: open_publication_copy(mirror),
        })
    }

    pub fn checkpoint(&mut self, path: &Path, bytes: u64, fence: &Fence<'_>) -> Result<()> {
        self.file.sync_all()?;
        #[cfg(target_os = "macos")]
        if matches!(self.private, Some(PrivateOutput::CheckpointClone(_))) {
            if bytes != 0 && !publish_snapshot(&self.file, path, fence)? {
                anyhow::bail!("APFS stopped accepting HTTP checkpoint clones");
            }
            return Ok(());
        }
        #[cfg(not(target_os = "macos"))]
        let _ = fence;
        let observed = self.file.metadata()?;
        if observed.len() != bytes
            || !rnaa_runtime::file_identity::same_observation(&observed, &path.symlink_metadata()?)
        {
            return Err(rnaa_storage::error::Condition::InputChanged
                .with_message("HTTP checkpoint changed during transfer"));
        }
        #[cfg(target_os = "macos")]
        if let Some(PrivateOutput::HfsArchive(proof, _)) = &mut self.private
            && !proof.refresh(&self.file, path, bytes)
        {
            self.private = None;
        }
        Ok(())
    }

    pub fn is_private(&self) -> bool {
        #[cfg(target_os = "macos")]
        if matches!(self.private, Some(PrivateOutput::HfsArchive(..))) {
            return false;
        }
        #[cfg(any(target_os = "linux", target_os = "macos"))]
        return self.private.is_some();
        #[cfg(not(any(target_os = "linux", target_os = "macos")))]
        false
    }

    pub fn has_publication_copy(&self) -> bool {
        #[cfg(any(target_os = "linux", target_os = "macos"))]
        return matches!(self.private, Some(PrivateOutput::PublicationCopy(..)));
        #[cfg(not(any(target_os = "linux", target_os = "macos")))]
        false
    }

    pub fn discard_publication_copy(&mut self) {
        #[cfg(any(target_os = "linux", target_os = "macos"))]
        if self.has_publication_copy() {
            self.private = None;
        }
    }

    pub fn write_all(&mut self, bytes: &[u8]) -> Result<()> {
        #[cfg(target_os = "macos")]
        if let Some(PrivateOutput::HfsArchive(proof, _)) = &mut self.private {
            return Ok(proof.write_all(&self.file, bytes)?);
        }
        self.file.write_all(bytes)?;
        self.copy_for_publication(bytes);
        Ok(())
    }

    fn copy_for_publication(&mut self, bytes: &[u8]) {
        #[cfg(any(target_os = "linux", target_os = "macos"))]
        if let Some(PrivateOutput::PublicationCopy(copy, _)) = &mut self.private
            && let Err(error) = copy.write_all(bytes)
        {
            tracing::debug!(%error, "using named checkpoint after publication copy write failed");
            self.private = None;
        }
        #[cfg(not(any(target_os = "linux", target_os = "macos")))]
        let _ = bytes;
    }

    pub fn into_private_file(self) -> Result<Option<PrivateTransferFile>> {
        #[cfg(any(target_os = "linux", target_os = "macos"))]
        if let Some(private) = self.private {
            let finish = |file: File, slot, publication_copy| -> Result<PrivateTransferFile> {
                rnaa_storage::filesystem::set_read_only(&file, file.metadata()?.permissions())?;
                #[cfg(target_os = "linux")]
                let file = {
                    use std::os::fd::AsRawFd;
                    File::open(format!("/proc/self/fd/{}", file.as_raw_fd()))?
                };
                Ok(PrivateTransferFile {
                    file,
                    _slot: slot,
                    publication_copy,
                    #[cfg(target_os = "macos")]
                    hfs: None,
                })
            };
            return match private {
                #[cfg(target_os = "macos")]
                PrivateOutput::CheckpointClone(slot) => finish(self.file, slot, false).map(Some),
                #[cfg(target_os = "macos")]
                PrivateOutput::HfsArchive(proof, slot) => Ok(Some(PrivateTransferFile {
                    file: self.file,
                    _slot: slot,
                    publication_copy: false,
                    hfs: Some(proof),
                })),
                PrivateOutput::PublicationCopy(file, slot) => {
                    let protect_copy = || {
                        file.sync_all()?;
                        finish(file, slot, true)
                    };
                    match protect_copy() {
                        Ok(copy) => Ok(Some(copy)),
                        Err(error) => {
                            tracing::debug!(%error, "using named checkpoint after publication copy could not be protected");
                            Ok(None)
                        }
                    }
                }
            };
        }
        Ok(None)
    }
}

impl Read for TransferOutput {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        let count = self.file.read(buffer)?;
        self.copy_for_publication(&buffer[..count]);
        Ok(count)
    }
}

#[cfg(any(target_os = "linux", target_os = "macos"))]
fn open_publication_copy(directory: Option<&Path>) -> Option<PrivateOutput> {
    use std::os::unix::fs::MetadataExt;

    let directory = directory?;
    let slot = PrivateFileSlot::try_acquire()?;
    #[cfg(target_os = "macos")]
    let file = tempfile::tempfile_in(directory).ok()?;
    #[cfg(target_os = "linux")]
    let file = {
        use std::os::unix::fs::OpenOptionsExt;
        OpenOptions::new()
            .read(true)
            .write(true)
            .mode(0o600)
            .custom_flags(libc::O_TMPFILE)
            .open(directory)
            .ok()?
    };
    (file.metadata().ok()?.nlink() == 0).then_some(PrivateOutput::PublicationCopy(file, slot))
}

#[cfg(any(target_os = "linux", target_os = "macos"))]
#[derive(Debug)]
struct PrivateFileSlot;

#[cfg(any(target_os = "linux", target_os = "macos"))]
static PRIVATE_FILES: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

#[cfg(target_os = "macos")]
fn private_slot(path: &Path) -> Option<PrivateFileSlot> {
    (rnaa_storage::filesystem::type_name(parent(path)).as_deref() == Some("apfs"))
        .then(PrivateFileSlot::try_acquire)
        .flatten()
}

#[cfg(any(target_os = "linux", target_os = "macos"))]
impl PrivateFileSlot {
    fn try_acquire() -> Option<Self> {
        use std::sync::atomic::Ordering::Relaxed;
        let slots = rnaa_storage::filesystem::file_descriptor_limit()? / 8;
        // Publication can hold a clone descriptor alongside each writer.
        // Leave the rest of the limit for sockets, catalogs and normal copies.
        PRIVATE_FILES
            .try_update(Relaxed, Relaxed, |used| (used < slots).then(|| used + 1))
            .ok()
            .map(|_| Self)
    }
}

#[cfg(any(target_os = "linux", target_os = "macos"))]
impl Drop for PrivateFileSlot {
    fn drop(&mut self) {
        PRIVATE_FILES.fetch_sub(1, std::sync::atomic::Ordering::Relaxed);
    }
}

#[cfg(target_os = "macos")]
fn parent(path: &Path) -> &Path {
    path.parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."))
}

#[cfg(target_os = "macos")]
fn publish_snapshot(source: &File, target: &Path, fence: &Fence<'_>) -> Result<bool> {
    use std::fs;

    let parent = parent(target);
    let staging = tempfile::tempdir_in(parent)?;
    let directory = File::open(staging.path())?;
    let name = std::ffi::OsStr::new("checkpoint");
    if !rnaa_storage::filesystem::try_clone_file(source, &directory, name)? {
        return Ok(false);
    }
    let snapshot = staging.path().join(name);
    File::open(&snapshot)?.sync_all()?;
    fence.check_now()?;
    fs::rename(snapshot, target)?;
    File::open(parent)?.sync_all()?;
    Ok(true)
}

#[cfg(all(test, any(target_os = "linux", target_os = "macos")))]
mod tests {
    use super::*;
    use std::{fs, os::unix::fs::MetadataExt};

    #[test]
    fn publication_copy_is_independent_of_the_named_checkpoint() -> Result<()> {
        let root = tempfile::tempdir()?;
        if !copy_supported(root.path()) {
            return Ok(());
        }
        let part = root.path().join("reads.sra.part");
        let fence = Fence::never();
        let mut output = TransferOutput::open(&part, false, Some(root.path()), false, &fence)?;
        output.write_all(b"original")?;
        output.checkpoint(&part, 8, &fence)?;
        fs::write(&part, b"replaced")?;
        let mut copy = output.into_private_file()?.expect("publication copy").file;
        assert!(copy.metadata()?.permissions().readonly());
        assert_eq!(copy.metadata()?.nlink(), 0);
        let mut bytes = [0; 8];
        use std::io::{Seek, SeekFrom};
        copy.seek(SeekFrom::Start(0))?;
        copy.read_exact(&mut bytes)?;
        assert_eq!(&bytes, b"original");
        Ok(())
    }

    #[test]
    fn resumed_copy_uses_only_the_read_prefix_and_new_bytes() -> Result<()> {
        let root = tempfile::tempdir()?;
        if !copy_supported(root.path()) {
            return Ok(());
        }
        let path = root.path().join("archive.part");
        fs::write(&path, b"durableuncommitted")?;
        let mut output = TransferOutput::resume(&path, Some(root.path())).expect("resumed output");
        assert!(output.has_publication_copy());
        let mut prefix = [0; 7];
        output.read_exact(&mut prefix)?;
        assert_eq!(&prefix, b"durable");
        output.file.set_len(7)?;
        fs::write(&path, b"changed")?;
        output.write_all(b" restored")?;
        output.checkpoint(&path, 16, &Fence::never())?;
        assert_eq!(fs::read(&path)?, b"changed restored");
        let mut copy = output.into_private_file()?.expect("publication copy").file;
        std::io::Seek::rewind(&mut copy)?;
        let mut bytes = Vec::new();
        copy.read_to_end(&mut bytes)?;
        assert_eq!(bytes, b"durable restored");
        Ok(())
    }

    fn copy_supported(path: &Path) -> bool {
        let filesystem = rnaa_storage::filesystem::type_name(path);
        cfg!(target_os = "macos") && filesystem.as_deref() == Some("apfs")
            || cfg!(target_os = "linux") && filesystem.as_deref() == Some("ext4")
    }

    #[cfg(target_os = "macos")]
    #[test]
    fn checkpoint_is_independent_of_the_private_writer() -> Result<()> {
        let root = tempfile::tempdir()?;
        if rnaa_storage::filesystem::type_name(root.path()).as_deref() != Some("apfs") {
            return Ok(());
        }
        let part = root.path().join("reads.fastq.part");
        let fence = Fence::never();
        let mut output = TransferOutput::open(&part, true, None, false, &fence)?;
        assert!(output.private.is_some());
        assert_eq!(output.file.metadata()?.nlink(), 0);
        output.file.write_all(b"first")?;
        output.checkpoint(&part, 5, &fence)?;
        fs::write(&part, b"other")?;
        output.file.write_all(b" second")?;
        assert_eq!(fs::read(&part)?, b"other");
        output.checkpoint(&part, 12, &fence)?;
        assert_eq!(fs::read(&part)?, b"first second");
        drop(output);

        let mut tailed = OpenOptions::new().append(true).open(&part)?;
        tailed.write_all(b" stale tail")?;
        tailed.sync_all()?;
        drop(tailed);
        let mut resumed = TransferOutput::private_prefix(&part, 12)?.unwrap();
        assert!(resumed.private.is_some());
        assert_eq!(resumed.file.metadata()?.nlink(), 0);
        fs::write(&part, b"changed on disk")?;
        let mut prefix = Vec::new();
        resumed.file.read_to_end(&mut prefix)?;
        assert_eq!(prefix, b"first second");
        resumed.file.write_all(b" third")?;
        resumed.checkpoint(&part, 18, &fence)?;
        assert_eq!(fs::read(part)?, b"first second third");
        Ok(())
    }
}
