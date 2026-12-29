//! Carry written or verified bytes into an unpublished generation.
use super::{ManifestArtifact, digest_cache, same_observation};
use crate::error::{Condition, tag};
use crate::filesystem::open_read_only;
use anyhow::{Context, Result, anyhow, ensure};
use rnaa_runtime::file_identity::same_inode;
use std::{
    ffi::OsStr,
    fs::{self, File, Metadata},
    os::unix::fs::MetadataExt,
    path::Path,
};

pub struct PrivatePublication {
    artifact: ManifestArtifact,
    file: File,
    observed: Metadata,
    #[cfg(target_os = "linux")]
    qualified: Option<digest_cache::FileIdentity>,
}

#[cfg(target_os = "macos")]
use {
    crate::Fence,
    std::{io::Write, os::unix::fs::FileExt},
};

impl ManifestArtifact {
    #[cfg(target_os = "linux")]
    pub fn link_private_checked(
        &self,
        source: &File,
        directory: &File,
        staged: &Path,
    ) -> Result<Option<PrivatePublication>> {
        let before = source.metadata()?;
        self.verify_anonymous(&before)?;
        self.install_private(
            directory,
            staged,
            |name| crate::filesystem::try_link_anonymous(source, directory, name),
            |observed| {
                // Naming the anonymous inode changes its status-change time.
                Ok(same_inode(observed, &before)
                    && observed.modified()? == before.modified()?
                    && same_observation(observed, &source.metadata()?))
            },
        )
    }

    fn verify_anonymous(&self, observed: &Metadata) -> Result<()> {
        ensure!(
            self.checksum_type == "sha256"
                && observed.is_file()
                && observed.nlink() == 0
                && observed.len() == self.bytes
                && observed.permissions().readonly(),
            "private publication requires a protected anonymous source and its SHA-256"
        );
        Ok(())
    }

    /// Clone an unlinked, read-only producer file into a private directory.
    /// Across APFS volumes, first stream into an anonymous file on the target.
    /// The artifact's digest must come from the writes to the source descriptor.
    /// Its path names the clone after the caller installs the directory.
    #[cfg(target_os = "macos")]
    pub fn clone_private_checked(
        &self,
        source: &File,
        directory: &File,
        staged: &Path,
        fence: &Fence<'_>,
    ) -> Result<Option<PrivatePublication>> {
        let before = source.metadata()?;
        self.verify_anonymous(&before)?;
        let parent = staged.parent().context("private clone has no directory")?;
        if before.dev() == directory.metadata()?.dev()
            || crate::filesystem::type_name(parent).as_deref() != Some("apfs")
        {
            return self.clone_observed(source, &before, directory, staged);
        }
        let copy = copy_private(source, &before, parent, fence)?;
        self.clone_observed(&copy, &copy.metadata()?, directory, staged)
    }

    /// Clone a named source whose opened identity has a matching cached digest.
    /// The caller may clone and hash normally if no qualified observation exists.
    #[cfg(target_os = "macos")]
    pub fn clone_cached_checked(
        &self,
        source: &File,
        source_path: &Path,
        directory: &File,
        staged: &Path,
    ) -> Result<Option<PrivatePublication>> {
        let before = source.metadata()?;
        if self.checksum_type != "sha256"
            || before.len() != self.bytes
            || !before.permissions().readonly()
            || digest_cache::lookup(source_path, digest_cache::Algorithm::Sha256, &before)
                .as_deref()
                != Some(self.checksum.as_str())
        {
            return Ok(None);
        }
        self.clone_observed(source, &before, directory, staged)
    }

    #[cfg(target_os = "macos")]
    fn clone_observed(
        &self,
        source: &File,
        before: &Metadata,
        directory: &File,
        staged: &Path,
    ) -> Result<Option<PrivatePublication>> {
        self.install_private(
            directory,
            staged,
            |name| crate::filesystem::try_clone_file(source, directory, name),
            |_| Ok(same_observation(before, &source.metadata()?)),
        )
    }

    fn install_private(
        &self,
        directory: &File,
        staged: &Path,
        install: impl FnOnce(&OsStr) -> std::io::Result<bool>,
        matches_source: impl FnOnce(&Metadata) -> Result<bool>,
    ) -> Result<Option<PrivatePublication>> {
        let parent = staged.parent().context("private file has no directory")?;
        let directory_identity = directory.metadata()?;
        verify_directory(parent, &directory_identity)?;
        let name = staged.file_name().context("private file has no basename")?;
        if !install(name)? {
            return Ok(None);
        }
        let file = open_read_only(staged)?;
        let observed = file.metadata()?;
        if !observed.is_file()
            || !observed.permissions().readonly()
            || observed.nlink() != 1
            || observed.len() != self.bytes
            || !matches_source(&observed)?
        {
            return Err(changed(staged));
        }
        verify_directory(parent, &directory_identity)?;
        file.sync_all()?;
        Ok(Some(PrivatePublication {
            artifact: self.clone(),
            file,
            observed,
            #[cfg(target_os = "linux")]
            qualified: None,
        }))
    }
}

fn verify_directory(path: &Path, opened: &Metadata) -> Result<()> {
    let named = fs::symlink_metadata(path)?;
    if !named.is_dir() || !same_inode(&named, opened) {
        return Err(changed(path));
    }
    Ok(())
}

#[cfg(target_os = "macos")]
fn copy_private(
    source: &File,
    before: &Metadata,
    parent: &Path,
    fence: &Fence<'_>,
) -> Result<File> {
    let mut output = tempfile::tempfile_in(parent)?;
    ensure!(
        output.metadata()?.nlink() == 0,
        "transfer copy requires an anonymous file"
    );
    let mut buffer = [0_u8; 64 * 1024];
    let mut offset = 0;
    while offset < before.len() {
        fence.poll()?;
        let count = (before.len() - offset).min(buffer.len() as u64) as usize;
        source.read_exact_at(&mut buffer[..count], offset)?;
        output.write_all(&buffer[..count])?;
        offset += count as u64;
    }
    if !same_observation(before, &source.metadata()?) {
        return Err(changed(parent));
    }
    output.set_permissions(before.permissions())?;
    output.sync_all()?;
    Ok(output)
}

impl PrivatePublication {
    /// Keep the link in the producer's private directory until ext4's clock
    /// advances. An observation that stays ambiguous uses checksum verification.
    #[cfg(target_os = "linux")]
    pub fn qualify_private_link(
        &mut self,
        directory: &Path,
        until: std::time::Instant,
        fence: &crate::Fence<'_>,
    ) -> Result<()> {
        use std::time::{Duration, Instant};

        if self.observed.ctime_nsec() == 0 || !digest_cache::enabled() {
            return Ok(());
        }
        let name = Path::new(&self.artifact.path)
            .file_name()
            .context("private publication has no basename")?;
        let staged = directory.join(name);
        loop {
            fence.poll()?;
            if let Some(identity) = digest_cache::reusable_identity(
                &staged,
                &self.observed,
                digest_cache::DigestStart::now(),
            ) {
                self.verify_named(&staged)?;
                self.qualified = Some(identity);
                break;
            }
            if Instant::now() >= until {
                break;
            }
            std::thread::sleep(Duration::from_millis(1));
        }
        Ok(())
    }

    /// Remember the digest only while the installed name still refers to the
    /// observed file. An unqualified timestamp leaves the normal hash path.
    pub fn remember(self) -> Result<()> {
        self.remember_file().map(drop)
    }

    pub(crate) fn remember_file(self) -> Result<File> {
        let path = Path::new(&self.artifact.path);
        self.verify_named(path)?;
        #[cfg(target_os = "linux")]
        let identity = self.qualified;
        #[cfg(target_os = "macos")]
        let identity =
            digest_cache::reusable_identity(path, &self.observed, digest_cache::DigestStart::now());
        if let Some(identity) = identity {
            digest_cache::remember(
                path,
                digest_cache::Algorithm::Sha256,
                identity,
                &self.artifact.checksum,
            );
        }
        Ok(self.file)
    }

    fn verify_named(&self, path: &Path) -> Result<()> {
        let named = fs::symlink_metadata(path).map_err(|error| changed(path).context(error))?;
        if !named.is_file()
            || !named.permissions().readonly()
            || named.nlink() != 1
            || !same_observation(&self.observed, &named)
            || !same_observation(&self.observed, &self.file.metadata()?)
        {
            return Err(changed(path));
        }
        Ok(())
    }
}

fn changed(path: &Path) -> anyhow::Error {
    tag(
        anyhow!("protected publication changed: {}", path.display()),
        Condition::InputChanged,
    )
}

#[cfg(all(test, target_os = "linux"))]
#[test]
fn anonymous_publication_binds_the_current_read_only_inode() -> Result<()> {
    use rnaa_runtime::sha256::{Digest, Sha256};
    use std::{
        fs::OpenOptions,
        io::Write,
        os::unix::fs::{OpenOptionsExt, PermissionsExt},
        time::Duration,
    };

    let root = tempfile::tempdir()?;
    if crate::filesystem::type_name(root.path()).as_deref() != Some("ext4") {
        return Ok(());
    }
    let mut source = OpenOptions::new()
        .read(true)
        .write(true)
        .mode(0o600)
        .custom_flags(libc::O_TMPFILE)
        .open(root.path())?;
    source.write_all(b"original")?;
    source.set_permissions(fs::Permissions::from_mode(0o400))?;
    let staging = root.path().join("staging");
    fs::create_dir(&staging)?;
    let installed = root.path().join("installed");
    let witness = ManifestArtifact::from_sha256(
        "FASTQ_SINGLE",
        &installed.join("reads.fastq"),
        hex::encode(Sha256::digest(b"original")),
        8,
    );
    let mut proof = witness
        .link_private_checked(
            &source,
            &File::open(&staging)?,
            &staging.join("reads.fastq"),
        )?
        .context("anonymous ext4 file was not installed")?;
    proof.qualify_private_link(
        &staging,
        std::time::Instant::now() + Duration::from_millis(15),
        &crate::Fence::never(),
    )?;
    fs::rename(staging, installed)?;
    assert!(witness.matches_file()?);
    let current = source.metadata()?.modified()?;
    source.set_modified(current + Duration::from_secs(1))?;
    assert!(proof.remember().is_err());
    Ok(())
}

#[cfg(all(test, target_os = "macos"))]
mod tests {
    use super::*;
    use rnaa_runtime::sha256::{Digest, Sha256};
    use std::{os::unix::fs::PermissionsExt, time::Duration};

    #[test]
    fn named_clone_requires_the_current_verified_read_only_source() -> Result<()> {
        let root = tempfile::tempdir()?;
        if crate::filesystem::type_name(root.path()).as_deref() != Some("apfs") {
            return Ok(());
        }
        let source_path = root.path().join("source");
        fs::write(&source_path, b"verified")?;
        fs::set_permissions(&source_path, fs::Permissions::from_mode(0o400))?;
        let mut witness = ManifestArtifact::snapshot("FASTQ_SINGLE", &source_path)?;
        let target = root.path().join("target");
        witness.path = target.display().to_string();
        let source = File::open(&source_path)?;
        let directory = File::open(root.path())?;
        witness
            .clone_cached_checked(&source, &source_path, &directory, &target)?
            .context("the stable verified source did not yield a clone proof")?
            .remember()?;
        assert_eq!(fs::read(&target)?, b"verified");
        assert_eq!(
            digest_cache::lookup(
                &target,
                digest_cache::Algorithm::Sha256,
                &target.symlink_metadata()?,
            )
            .as_deref(),
            Some(witness.checksum.as_str())
        );

        fs::set_permissions(&source_path, fs::Permissions::from_mode(0o600))?;
        fs::write(&source_path, b"modified")?;
        fs::set_permissions(&source_path, fs::Permissions::from_mode(0o400))?;
        let rejected = root.path().join("rejected");
        assert!(
            witness
                .clone_cached_checked(&source, &source_path, &directory, &rejected)?
                .is_none()
        );
        assert!(!rejected.exists());
        Ok(())
    }

    #[test]
    fn only_the_installed_unchanged_clone_inherits_the_digest() -> Result<()> {
        let root = tempfile::tempdir()?;
        if crate::filesystem::type_name(root.path()).as_deref() != Some("apfs") {
            return Ok(());
        }
        let mut source = tempfile::tempfile_in(root.path())?;
        let bytes = b"original";
        source.write_all(bytes)?;
        source.set_permissions(fs::Permissions::from_mode(0o400))?;
        source.sync_all()?;

        for changed in [false, true] {
            let staging = tempfile::tempdir_in(root.path())?;
            let staged = staging.path().join("fastq");
            let final_dir = root.path().join(format!("installed-{changed}"));
            let target = final_dir.join("fastq");
            let artifact = ManifestArtifact::from_sha256(
                "FASTQ_SINGLE",
                &target,
                hex::encode(Sha256::digest(bytes)),
                bytes.len() as u64,
            );
            let directory = File::open(staging.path())?;
            let copied = copy_private(
                &source,
                &source.metadata()?,
                staging.path(),
                &Fence::never(),
            )?;
            let proof = artifact
                .clone_private_checked(&copied, &directory, &staged, &Fence::never())?
                .context("APFS clone unavailable")?;
            fs::rename(staging.path(), &final_dir)?;
            if changed {
                fs::set_permissions(&target, fs::Permissions::from_mode(0o600))?;
                fs::write(&target, b"modified")?;
                File::open(&target)?
                    .set_modified(std::time::SystemTime::now() + Duration::from_secs(3))?;
                let error = proof.remember().unwrap_err();
                assert_eq!(
                    crate::error::condition(&error),
                    Some(Condition::InputChanged)
                );
                assert!(!artifact.matches_file()?);
            } else {
                proof.remember()?;
                assert_eq!(fs::read(&target)?, bytes);
                assert_eq!(
                    digest_cache::lookup(
                        &target,
                        digest_cache::Algorithm::Sha256,
                        &fs::symlink_metadata(&target)?,
                    )
                    .as_deref(),
                    Some(artifact.checksum.as_str())
                );
            }
        }
        Ok(())
    }
}
