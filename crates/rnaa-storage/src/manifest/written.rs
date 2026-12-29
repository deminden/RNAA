//! Digests of files that the caller has just written.
use super::{ManifestArtifact, digest_cache, same_observation};
use crate::{Fence, error::Condition};
use anyhow::Result;
use std::{
    fs::File,
    path::Path,
    time::{Duration, Instant},
};

/// Longest wait until a new file's timestamp is older than the clock.
const SETTLE: Duration = Duration::from_millis(100);

impl ManifestArtifact {
    /// Protect a finished file and remember the digest computed while writing
    /// it, so that publishing does not read the file again. Later readers still
    /// compare the bytes they read with this digest.
    ///
    /// `file` is the descriptor that received every byte, and this witness was
    /// made from those bytes. If the filesystem's timestamps cannot show a later
    /// change, nothing is remembered and publication reads the file.
    pub fn remember_written(&self, file: &File, fence: &Fence<'_>) -> Result<()> {
        let path = Path::new(&self.path);
        let mut permissions = file.metadata()?.permissions();
        if !permissions.readonly() {
            permissions.set_readonly(true);
            file.set_permissions(permissions)?;
        }
        let observed = file.metadata()?;
        let until = Instant::now() + SETTLE;
        let identity = loop {
            fence.poll()?;
            let started = digest_cache::DigestStart::now();
            let identity = digest_cache::reusable_identity(path, &observed, started);
            if identity.is_some() || Instant::now() >= until {
                break identity;
            }
            std::thread::sleep(Duration::from_millis(2));
        };
        if observed.len() != self.bytes
            || !same_observation(&observed, &path.symlink_metadata()?)
            || !same_observation(&observed, &file.metadata()?)
        {
            return Err(Condition::InputChanged.with_message(format_args!(
                "{} changed while it was being finished",
                path.display()
            )));
        }
        if let Some(identity) = identity {
            let algorithm = digest_cache::Algorithm::Sha256;
            digest_cache::remember(path, algorithm, identity, &self.checksum);
        }
        Ok(())
    }
}

#[cfg(all(test, unix))]
mod tests {
    use super::*;
    use std::{fs, io::Write, os::unix::fs::PermissionsExt};

    #[test]
    fn a_written_file_is_not_read_again_until_it_changes() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("reads.fastq");
        let mut writer = crate::util::HashingWriter::new(File::create(&path)?);
        writer.write_all(b"ACGT")?;
        let (file, digest) = writer.finish();
        let fence = Fence::never();
        let artifact = ManifestArtifact::from_digest("FASTQ", &path, digest);
        artifact.remember_written(&file, &fence)?;
        let remembered = |path: &Path| {
            let metadata = fs::metadata(path).unwrap();
            digest_cache::lookup(path, digest_cache::Algorithm::Sha256, &metadata)
        };
        assert!(fs::metadata(&path)?.permissions().readonly());
        assert_eq!(remembered(&path).as_deref(), Some(&*artifact.checksum));

        fs::set_permissions(&path, fs::Permissions::from_mode(0o644))?;
        fs::write(&path, b"TGCA")?;
        assert_eq!(remembered(&path), None);
        assert!(!artifact.matches_file()?);

        // Another file under the name is noticed.
        fs::remove_file(&path)?;
        fs::write(&path, b"ACGT")?;
        assert!(artifact.remember_written(&file, &fence).is_err());
        Ok(())
    }
}
