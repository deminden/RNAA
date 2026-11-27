//! Atomic, independently writable-inode views; never use hardlinks.
use super::*;
use crate::filesystem::{copy_prefix, open_read_only, set_read_only, sync_parent};
#[cfg(target_os = "macos")]
use crate::shared_store::files::private_download;
#[cfg(target_os = "macos")]
use rnaa_runtime::file_identity::same_inode;
use rnaa_runtime::file_identity::same_observation;
use std::{fs::OpenOptions, path::Path};

/// Keep an already independent protected download when a view would copy bytes.
#[cfg(target_os = "macos")]
pub(super) fn retain_download_copy(
    source: &ManifestArtifact,
    target: &ManifestArtifact,
    fence: &Fence<'_>,
) -> Result<Option<std::fs::Metadata>> {
    use std::os::unix::fs::MetadataExt;
    let path = Path::new(&target.path);
    let local = path.symlink_metadata()?;
    let shared = Path::new(&source.path).symlink_metadata()?;
    if !private_download(&local)
        || same_inode(&local, &shared)
        || shared.mode() & 0o400 == 0
        || (local.dev() == shared.dev()
            && crate::filesystem::type_name(path).as_deref() != Some("hfs"))
    {
        return Ok(None);
    }
    let (_, verified) = target.open_verified_file_with(fence, open_read_only)?;
    if !same_observation(&local, &verified) {
        return Err(Condition::InputChanged.with_message("download changed before verification"));
    }
    verify_retained_download(path, &verified)?;
    Ok(Some(verified))
}

#[cfg(not(target_os = "macos"))]
pub(super) fn retain_download_copy(
    _: &ManifestArtifact,
    _: &ManifestArtifact,
    _: &Fence<'_>,
) -> Result<Option<std::fs::Metadata>> {
    Ok(None)
}

pub(super) fn verify_retained_download(_path: &Path, _verified: &std::fs::Metadata) -> Result<()> {
    #[cfg(target_os = "macos")]
    {
        let named = _path.symlink_metadata()?;
        if !private_download(&named) || !same_observation(_verified, &named) {
            return Err(
                Condition::InputChanged.with_message("download changed during view publication")
            );
        }
    }
    Ok(())
}

fn verify(file: &crate::ManifestArtifact, fence: &Fence<'_>) -> Result<()> {
    file.require_current(
        fence,
        format_args!("shared view bytes changed: {}", file.path),
    )
}

pub(super) fn materialize(
    source: &crate::ManifestArtifact,
    target: &crate::ManifestArtifact,
    staging_parent: &Path,
    policy: ViewPolicy,
    fence: &Fence<'_>,
) -> Result<ViewMethod> {
    fence.poll()?;
    let original_target = std::fs::symlink_metadata(&target.path)?;
    if !original_target.is_file() || original_target.len() != target.bytes {
        return Err(Condition::InputChanged
            .with_message("shared view target type or size changed before materialization"));
    }
    let directory = tempfile::Builder::new()
        .prefix(".rnaa-view-")
        .tempdir_in(staging_parent)?;
    let staged = directory.path().join("payload");
    let mut input = open_read_only(Path::new(&source.path))?;
    let observed = input.metadata()?;
    let source_current = || -> Result<bool> {
        Ok(same_observation(
            &observed,
            &std::fs::symlink_metadata(&source.path)?,
        ))
    };
    if !observed.is_file() || observed.len() != source.bytes || !source_current()? {
        return Err(Condition::InputChanged
            .with_message("shared view source changed before materialization"));
    }
    let candidate = source.at_path(&staged);
    let method = if policy == ViewPolicy::PreferClone
        && clone_file(&input, Path::new(&source.path), &staged, &candidate)?
    {
        ViewMethod::Reflink
    } else {
        fence.poll()?;
        let mut output = OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&staged)?;
        // The digest of the installed candidate authenticates the bytes
        // copied from this descriptor. Bound the copy by the witness.
        if !copy_prefix(&mut input, &mut output, source.bytes, fence)? {
            return Err(Condition::InputChanged
                .with_message("shared view source ended during materialization"));
        }
        output.sync_all()?;
        ViewMethod::Copy
    };
    let (file, authenticated) = candidate.open_verified_file_with(fence, open_read_only)?;
    if !same_observation(&observed, &input.metadata()?) || !source_current()? {
        return Err(Condition::InputChanged
            .with_message("shared view source changed during materialization"));
    }
    // Neither a public blob nor a public destination may broaden its private
    // peer. Retained project files can have a stricter policy than an old blob.
    let mut permissions = observed.permissions();
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        let current_target = std::fs::symlink_metadata(&target.path)?;
        let mode = permissions.mode()
            & original_target.permissions().mode()
            & current_target.permissions().mode()
            & 0o777;
        permissions = std::fs::Permissions::from_mode(mode);
    }
    if !same_observation(&authenticated, &file.metadata()?) {
        return Err(Condition::InputChanged
            .with_message("shared view candidate changed before it could be protected"));
    }
    set_read_only(&file, permissions)?;
    file.sync_all()?;
    let staged_identity = FileIdentity::of(&file.metadata()?);
    // Do not restore a changed producer output from a cached blob. Its current
    // bytes must still match the output that authorized this publication.
    verify(target, fence)?;
    fence.check_now()?;
    let current_target = std::fs::symlink_metadata(&target.path)?;
    let current_staged = staged.symlink_metadata()?;
    if !current_target.is_file()
        || !current_staged.is_file()
        || FileIdentity::of(&original_target) != FileIdentity::of(&current_target)
        || staged_identity != FileIdentity::of(&current_staged)
    {
        bail!("shared view files changed before installation");
    }
    std::fs::rename(&staged, &target.path)?;
    sync_parent(Path::new(&target.path))?;
    Ok(method)
}

#[cfg(target_os = "macos")]
fn clone_file(
    input: &File,
    source: &Path,
    target: &Path,
    candidate: &ManifestArtifact,
) -> Result<bool> {
    let parent = File::open(target.parent().context("view candidate has no directory")?)?;
    if let Some(proof) = candidate.clone_cached_checked(input, source, &parent, target)? {
        proof.remember()?;
        return Ok(true);
    }
    let name = target
        .file_name()
        .context("view candidate has no basename")?;
    Ok(crate::filesystem::try_clone_file(input, &parent, name)?)
}

#[cfg(target_os = "linux")]
fn clone_file(input: &File, _source: &Path, target: &Path, _: &ManifestArtifact) -> Result<bool> {
    let output = OpenOptions::new()
        .read(true)
        .write(true)
        .create_new(true)
        .open(target)?;
    if crate::filesystem::try_reflink(input, &output)? {
        output.sync_all()?;
        return Ok(true);
    }
    drop(output);
    std::fs::remove_file(target)?;
    Ok(false)
}

#[cfg(not(any(target_os = "macos", target_os = "linux")))]
fn clone_file(_: &File, _: &Path, _: &Path, _: &ManifestArtifact) -> Result<bool> {
    Ok(false)
}
