//! Install protected files before validating the unpublished download group.
use super::*;
use rnaa_storage::manifest::PrivatePublication;
use std::os::unix::fs::{MetadataExt, OpenOptionsExt};
#[cfg(target_os = "macos")]
use {
    anyhow::anyhow,
    rnaa_storage::filesystem::{open_read_only, set_read_only},
    std::fs::File,
};

impl Group<'_> {
    pub(super) fn install_private_and_verify(
        &self,
        files: &[VerifiedFile],
        private: &BTreeMap<PathBuf, PrivateTransferFile>,
        required_private: &BTreeSet<PathBuf>,
        verify: impl FnOnce(&Witnesses<'_>) -> Result<()>,
    ) -> Result<bool> {
        let directory = OpenOptions::new()
            .read(true)
            .custom_flags(libc::O_DIRECTORY | libc::O_NOFOLLOW)
            .open(&self.staged)?;
        self.verify_directory(&self.staged)?;
        let device = directory.metadata()?.dev();
        let mut proofs = Vec::new();
        let staged =
            self.stage_files(files, required_private, |source, staged_path, witness| {
                let proof = if let Some(input) = private.get(&source.path) {
                    if input.file.metadata()?.dev() != device
                        && required_private.contains(&source.path)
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
                } else if required_private.contains(&source.path) {
                    return Ok(false);
                } else {
                    #[cfg(target_os = "linux")]
                    return Ok(false);
                    #[cfg(target_os = "macos")]
                    let input = open_read_only(&source.path)?;
                    #[cfg(target_os = "macos")]
                    match witness.clone_cached_checked(
                        &input,
                        &source.path,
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
            return Ok(false);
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
        Ok(true)
    }
}

#[cfg(target_os = "macos")]
fn clone_file(
    source: &VerifiedFile,
    input: &File,
    directory: &File,
    target: &Path,
) -> Result<bool> {
    let observed = input.metadata()?;
    if !observed.is_file() || observed.len() != source.bytes {
        return Err(tag(
            anyhow!(
                "download source changed before cloning: {}",
                source.path.display()
            ),
            Condition::InputChanged,
        ));
    }
    let name = target
        .file_name()
        .context("download clone has no basename")?;
    if !rnaa_storage::filesystem::try_clone_file(input, directory, name)
        .with_context(|| format!("cannot clone download file {}", source.path.display()))?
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
