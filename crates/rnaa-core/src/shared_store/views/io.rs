//! Atomic, independently writable-inode views; never use hardlinks.
use super::*;
use std::{fs::OpenOptions, io, path::Path};

fn verify(
    file: &crate::ManifestArtifact,
    check: &(impl Fn() -> Result<()> + ?Sized),
) -> Result<()> {
    let mut calls = 0u64;
    let mut input = file.reader_checked(|| {
        calls += 1;
        if calls.is_multiple_of(128) {
            check()?;
        }
        Ok(())
    })?;
    io::copy(&mut input, &mut io::sink())?;
    input.finish()?;
    check()
}

pub(super) fn materialize(
    source: &crate::ManifestArtifact,
    target: &crate::ManifestArtifact,
    staging_parent: &Path,
    policy: ViewPolicy,
    check: &(impl Fn() -> Result<()> + ?Sized),
) -> Result<ViewMethod> {
    check()?;
    let original_target = std::fs::symlink_metadata(&target.path)?;
    if !original_target.is_file() {
        bail!("shared view target must be an existing regular output");
    }
    verify(target, check)?;
    let directory = tempfile::Builder::new()
        .prefix(".rnaa-view-")
        .tempdir_in(staging_parent)?;
    let staged = directory.path().join("payload");
    let mut options = OpenOptions::new();
    options.read(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        options.custom_flags(libc::O_NOFOLLOW);
    }
    let input = options.open(&source.path)?;
    if !input.metadata()?.is_file() || input.metadata()?.len() != source.bytes {
        bail!("shared view source changed before materialization");
    }
    let method =
        if policy == ViewPolicy::PreferClone && clone_file(&input, directory.path(), &staged)? {
            ViewMethod::Reflink
        } else {
            let mut reader = source.reader_checked(check)?;
            let mut output = OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(&staged)?;
            io::copy(&mut reader, &mut output)?;
            reader.finish()?;
            output.sync_all()?;
            ViewMethod::Copy
        };
    let actual = crate::ManifestArtifact {
        path: staged.display().to_string(),
        ..source.clone()
    };
    verify(&actual, check)?;
    // Neither a public blob nor a public destination may broaden its private
    // peer. Retained project files can have a stricter policy than an old blob.
    let mut permissions = input.metadata()?.permissions();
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
    permissions.set_readonly(true);
    std::fs::set_permissions(&staged, permissions)?;
    std::fs::File::open(&staged)?.sync_all()?;
    // Do not restore a changed producer output from a cached blob. Its current
    // bytes must still match the output that authorized this publication.
    verify(target, check)?;
    check()?;
    std::fs::rename(&staged, &target.path)?;
    std::fs::File::open(
        Path::new(&target.path)
            .parent()
            .context("view has no parent")?,
    )?
    .sync_all()?;
    Ok(method)
}

#[cfg(any(target_os = "macos", target_os = "linux"))]
fn unavailable(error: &io::Error) -> bool {
    error.raw_os_error().is_some_and(|code| {
        [
            libc::EOPNOTSUPP,
            libc::ENOTTY,
            libc::EXDEV,
            libc::ENOSYS,
            libc::EINVAL,
        ]
        .contains(&code)
    })
}

#[cfg(target_os = "macos")]
fn clone_file(input: &std::fs::File, directory: &Path, _target: &Path) -> Result<bool> {
    use std::os::fd::AsRawFd;
    let parent = std::fs::File::open(directory)?;
    // A private newly created directory owns the missing destination name. Both
    // descriptors remain live throughout this call and no source path is followed.
    let result = unsafe {
        libc::fclonefileat(
            input.as_raw_fd(),
            parent.as_raw_fd(),
            c"payload".as_ptr(),
            0,
        )
    };
    if result == 0 {
        return Ok(true);
    }
    let error = io::Error::last_os_error();
    if unavailable(&error) {
        Ok(false)
    } else {
        Err(error.into())
    }
}

#[cfg(target_os = "linux")]
fn clone_file(input: &std::fs::File, _directory: &Path, target: &Path) -> Result<bool> {
    use std::os::fd::AsRawFd;
    let output = OpenOptions::new()
        .read(true)
        .write(true)
        .create_new(true)
        .open(target)?;
    // Both descriptors identify regular files we own; ioctl does not retain them.
    let result = unsafe {
        libc::ioctl(
            output.as_raw_fd(),
            libc::FICLONE,
            input.as_raw_fd() as libc::c_ulong,
        )
    };
    if result == 0 {
        output.sync_all()?;
        return Ok(true);
    }
    let error = io::Error::last_os_error();
    drop(output);
    if unavailable(&error) {
        std::fs::remove_file(target)?;
        Ok(false)
    } else {
        Err(error.into())
    }
}

#[cfg(not(any(target_os = "macos", target_os = "linux")))]
fn clone_file(_input: &std::fs::File, _directory: &Path, _target: &Path) -> Result<bool> {
    Ok(false)
}
