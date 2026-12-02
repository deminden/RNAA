//! Install protected files before validating the unpublished download group.
use super::*;
use rnaa_storage::manifest::PrivatePublication;
use std::os::unix::fs::{MetadataExt, OpenOptionsExt};
#[cfg(target_os = "macos")]
use {
    anyhow::anyhow,
    rnaa_storage::filesystem::{open_read_only, set_read_only},
    rnaa_storage::manifest::HfsWriteProof,
    std::fs::File,
    std::os::unix::fs::FileExt,
};

impl Group<'_> {
    pub(super) fn install_private_and_verify(
        &self,
        files: &[ManifestArtifact],
        private: &BTreeMap<PathBuf, PrivateTransferFile>,
        required_private: &BTreeSet<PathBuf>,
        verify: impl FnOnce(&[ManifestArtifact]) -> Result<()>,
    ) -> Result<Option<Vec<ManifestArtifact>>> {
        let directory = OpenOptions::new()
            .read(true)
            .custom_flags(libc::O_DIRECTORY | libc::O_NOFOLLOW)
            .open(&self.staged)?;
        self.verify_directory(&self.staged)?;
        let device = directory.metadata()?.dev();
        let mut proofs = Vec::new();
        let staged =
            self.stage_files(files, required_private, |source, staged_path, witness| {
                let proof = if let Some(input) = private
                    .get(source.path())
                    .filter(|input| input.can_clone_or_link())
                {
                    if input.file.metadata()?.dev() != device
                        && required_private.contains(source.path())
                    {
                        return Ok(false);
                    }
                    #[cfg(target_os = "macos")]
                    let proof = witness.clone_private_checked(
                        &input.file,
                        &directory,
                        staged_path,
                        self.fence,
                    )?;
                    #[cfg(target_os = "linux")]
                    let proof =
                        witness.link_private_checked(&input.file, &directory, staged_path)?;
                    proof
                } else if required_private.contains(source.path()) {
                    return Ok(false);
                } else {
                    #[cfg(target_os = "linux")]
                    return Ok(false);
                    #[cfg(target_os = "macos")]
                    let input = open_read_only(source.path())?;
                    #[cfg(target_os = "macos")]
                    match witness.clone_cached_checked(
                        &input,
                        source.path(),
                        &directory,
                        staged_path,
                    )? {
                        Some(proof) => Some(proof),
                        None => return clone_file(source, &input, &directory, staged_path),
                    }
                };
                if let Some(proof) = proof {
                    proofs.push(proof);
                    Ok(true)
                } else {
                    Ok(false)
                }
            })?;
        let Some(witnesses) = staged else {
            return Ok(None);
        };
        #[cfg(target_os = "linux")]
        {
            use std::time::{Duration, Instant};
            let until = Instant::now() + Duration::from_millis(15);
            for proof in &mut proofs {
                proof.qualify_private_link(&self.staged, until, self.fence)?;
            }
        }
        self.install_and_verify(
            &witnesses,
            || {
                proofs
                    .into_iter()
                    .try_for_each(PrivatePublication::remember)
            },
            verify,
        )?;
        Ok(Some(witnesses))
    }

    #[cfg(target_os = "macos")]
    pub(super) fn install_hfs_archives(
        &self,
        files: &[ManifestArtifact],
        private: &mut BTreeMap<PathBuf, PrivateTransferFile>,
    ) -> Result<Vec<ManifestArtifact>> {
        let required = BTreeSet::new();
        let witnesses = self
            .stage_files(files, &required, |source, staged, _| {
                let path = source.path();
                if private.get(path).is_none_or(|input| input.hfs.is_none()) {
                    return Ok(false);
                }
                let mut input = private
                    .remove(path)
                    .context("tracked archive disappeared")?;
                let mut proof = input.hfs.take().context("missing archive write proof")?;
                if !proof.refresh(&input.file, path, source.bytes) {
                    return Ok(false);
                }
                let (file, installed) =
                    copy_hfs_archive(source, staged, &input.file, proof, self.fence)?;
                if let Some(proof) = installed {
                    input.file = file;
                    input.hfs = Some(proof);
                    private.insert(path.to_path_buf(), input);
                }
                Ok(true)
            })?
            .context("archive staging unexpectedly needed a clone")?;
        self.install_and_verify(&witnesses, || Ok(()), |_| Ok(()))?;
        Ok(witnesses)
    }
}

#[cfg(target_os = "macos")]
fn copy_hfs_archive(
    source: &ManifestArtifact,
    staged: &Path,
    input: &File,
    mut transferred: HfsWriteProof,
    fence: &Fence<'_>,
) -> Result<(File, Option<HfsWriteProof>)> {
    use std::{
        io::Write,
        time::{Duration, Instant},
    };

    let (mut output, mut installed) = HfsWriteProof::create(staged, 0o400)?;
    let changed = || {
        Condition::InputChanged.with_message(format_args!(
            "download source changed while staging: {}",
            source.path,
        ))
    };
    let mut buffer = [0; 64 * 1024];
    let mut offset = 0;
    let mut checked = Instant::now();
    while offset < source.bytes {
        fence.poll()?;
        let count = (source.bytes - offset).min(buffer.len() as u64) as usize;
        let bytes = &mut buffer[..count];
        input.read_exact_at(bytes, offset).map_err(|error| {
            if error.kind() == ErrorKind::UnexpectedEof {
                changed().context(error)
            } else {
                error.into()
            }
        })?;
        if let Some(proof) = &mut installed {
            proof.write_all(&output, bytes)?;
        } else {
            output.write_all(bytes)?;
        }
        offset += count as u64;
        if let Some(proof) = &mut installed
            && checked.elapsed() >= Duration::from_secs(1)
        {
            if !transferred.refresh(input, source.path(), source.bytes)
                || !proof.refresh(&output, staged, offset)
            {
                installed = None;
            }
            checked = Instant::now();
        }
    }
    if input.read_at(&mut [0], offset)? != 0 {
        return Err(changed());
    }
    output.sync_all()?;
    let installed = installed.filter(|proof| {
        transferred.matches(input, source.path(), source.bytes)
            && proof.matches(&output, staged, source.bytes)
    });
    Ok((output, installed))
}

#[cfg(target_os = "macos")]
fn clone_file(
    source: &ManifestArtifact,
    input: &File,
    directory: &File,
    target: &Path,
) -> Result<bool> {
    let observed = input.metadata()?;
    if !observed.is_file() || observed.len() != source.bytes {
        return Err(tag(
            anyhow!("download source changed before cloning: {}", source.path),
            Condition::InputChanged,
        ));
    }
    let name = target
        .file_name()
        .context("download clone has no basename")?;
    if !rnaa_storage::filesystem::try_clone_file(input, directory, name)
        .with_context(|| format!("cannot clone download file {}", source.path))?
    {
        return Ok(false);
    }
    let output = open_read_only(target)?;
    let metadata = output.metadata()?;
    if !metadata.is_file() || metadata.len() != source.bytes || metadata.nlink() != 1 {
        return Err(tag(
            anyhow!(
                "download clone changed before it could be protected: {}",
                target.display()
            ),
            Condition::InputChanged,
        ));
    }
    set_read_only(&output, metadata.permissions())?;
    output.sync_all()?;
    Ok(true)
}
