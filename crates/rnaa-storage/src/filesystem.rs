//! Identify filesystems on which RNAA's catalog locking is unreliable.
//!
//! The project catalog and the resource pool are SQLite databases in WAL mode
//! guarded by advisory file locks. WAL needs shared memory between processes
//! and `flock` must be honoured across clients; on NFS, SMB and most cluster
//! filesystems one or both are missing or unreliable. RNAA warns rather than
//! refuses (owner decision 7); see docs/operations.md for a safe layout.
use anyhow::{Context, Result, bail};
use std::{
    ffi::OsString,
    fs::{self, File, OpenOptions, Permissions, TryLockError},
    io::{self, Read},
    path::{Path, PathBuf},
    time::{Duration, Instant},
};

#[derive(Clone, Copy)]
pub(crate) enum LockMode {
    Shared,
    Exclusive,
}

pub(crate) fn lock_options(create: bool) -> OpenOptions {
    let mut options = OpenOptions::new();
    options
        .read(true)
        .write(true)
        .create(create)
        .truncate(false);
    options
}

pub(crate) fn try_file_lock(file: &File, mode: LockMode) -> io::Result<bool> {
    match match mode {
        LockMode::Shared => file.try_lock_shared(),
        LockMode::Exclusive => file.try_lock(),
    } {
        Ok(()) => Ok(true),
        Err(TryLockError::WouldBlock) => Ok(false),
        Err(TryLockError::Error(error)) => Err(error),
    }
}

/// Poll a kernel lock without retaining any catalog transaction while waiting.
pub(crate) fn wait_for_file_lock(
    file: File,
    mode: LockMode,
    wait: (Duration, Duration),
    fence: &crate::Fence<'_>,
    on_wait: impl FnMut() -> Result<()>,
) -> Result<Option<File>> {
    let held = wait_for_lock(
        || Ok(try_file_lock(&file, mode)?.then_some(())),
        wait,
        fence,
        on_wait,
    )?;
    Ok(held.map(|()| file))
}

/// Time until the next look at a condition that cannot wake its waiters. Short
/// waits end promptly, and long ones settle at `longest`.
pub fn poll_delay(started: Instant, longest: Duration) -> Duration {
    (started.elapsed() / 4).clamp(Duration::from_millis(1).min(longest), longest)
}

pub(crate) fn wait_for_lock<T>(
    mut attempt: impl FnMut() -> Result<Option<T>>,
    (timeout, interval): (Duration, Duration),
    fence: &crate::Fence<'_>,
    mut on_wait: impl FnMut() -> Result<()>,
) -> Result<Option<T>> {
    let started = Instant::now();
    loop {
        fence.poll()?;
        if let Some(held) = attempt()? {
            return Ok(Some(held));
        }
        if started.elapsed() >= timeout {
            return Ok(None);
        }
        on_wait()?;
        std::thread::sleep(
            poll_delay(started, interval).min(timeout.saturating_sub(started.elapsed())),
        );
    }
}

/// Write a file or directory out before anything written after it, without
/// waiting for the drive to empty its cache. After a power loss, later writes
/// to the same volume can only exist together with this one. Use a full sync
/// before deleting another copy or recording the file on another volume.
pub fn sync_ordered(file: &File) -> io::Result<()> {
    #[cfg(target_os = "macos")]
    {
        use std::os::fd::AsRawFd;
        // SAFETY: the descriptor is open, and this command takes no argument.
        if unsafe { libc::fcntl(file.as_raw_fd(), libc::F_BARRIERFSYNC) } != -1 {
            return Ok(());
        }
    }
    // Elsewhere there is no cheaper ordered sync, and some filesystems lack it.
    file.sync_all()
}

pub(crate) fn sync_parent(path: &Path) -> Result<()> {
    File::open(path.parent().context("managed path has no parent")?)?.sync_all()?;
    Ok(())
}

/// Atomically move a name without replacing an existing destination.
#[cfg(any(target_os = "macos", target_os = "linux"))]
pub fn rename_no_replace(source: &Path, target: &Path) -> io::Result<()> {
    use std::{ffi::CString, os::unix::ffi::OsStrExt};
    let source = CString::new(source.as_os_str().as_bytes())?;
    let target = CString::new(target.as_os_str().as_bytes())?;
    // SAFETY: both paths are valid NUL-terminated strings.
    #[cfg(target_os = "macos")]
    let result = unsafe { libc::renamex_np(source.as_ptr(), target.as_ptr(), libc::RENAME_EXCL) };
    // SAFETY: same path contract as above; AT_FDCWD resolves relative paths.
    #[cfg(target_os = "linux")]
    let result = unsafe {
        libc::renameat2(
            libc::AT_FDCWD,
            source.as_ptr(),
            libc::AT_FDCWD,
            target.as_ptr(),
            libc::RENAME_NOREPLACE,
        )
    };
    if result == 0 {
        Ok(())
    } else {
        Err(io::Error::last_os_error())
    }
}

pub(crate) fn rename_durable(source: &Path, target: &Path) -> Result<()> {
    #[cfg(any(target_os = "macos", target_os = "linux"))]
    rename_no_replace(source, target)?;
    #[cfg(not(any(target_os = "macos", target_os = "linux")))]
    fs::rename(source, target)?;
    sync_parent(source)?;
    sync_parent(target)
}

/// Put a complete file in the place of another one. BeeGFS refuses that with `EBUSY`
/// while somebody, on any computer, has one of them open, such as to copy it.
pub(crate) fn rename_replacing(source: &Path, target: &Path) -> Result<()> {
    retry_while_busy(|| fs::rename(source, target))
        .with_context(|| format!("cannot replace {}", target.display()))
}

fn retry_while_busy(mut rename: impl FnMut() -> io::Result<()>) -> io::Result<()> {
    let started = Instant::now();
    loop {
        match rename() {
            Err(error)
                if error.kind() == io::ErrorKind::ResourceBusy
                    && started.elapsed() < Duration::from_secs(30) =>
            {
                std::thread::sleep(Duration::from_millis(100));
            }
            result => return result,
        }
    }
}

/// Complete a journalled move after checking the surviving copy.
pub(crate) fn recover_move(
    source: &Path,
    target: &Path,
    verify: impl FnOnce(&Path) -> Result<()>,
    move_to: impl FnOnce(&Path, &Path) -> Result<()>,
    ambiguity: &str,
) -> Result<()> {
    match (source.try_exists()?, target.try_exists()?) {
        (true, false) => {
            verify(source)?;
            move_to(source, target)
        }
        (false, true) => verify(target),
        _ => bail!("{ambiguity}"),
    }
}

pub(crate) fn recover_remove(
    path: &Path,
    verify: impl FnOnce(&Path) -> Result<()>,
    remove: impl FnOnce(&Path) -> io::Result<()>,
) -> Result<()> {
    if path.try_exists()? {
        verify(path)?;
        remove(path)?;
        sync_parent(path)?;
    }
    Ok(())
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Resolution {
    Destination,
    DiskAncestor,
    Lineage,
}

/// Return the destination and its existing canonical prefix without following
/// aliases whose targets are still absent.
pub fn canonical_destination(path: &Path) -> Result<(PathBuf, PathBuf)> {
    let (anchor, tail) = canonical_prefix(path, Resolution::Destination)?;
    let mut destination = anchor.clone();
    destination.extend(tail.into_iter().rev());
    Ok((destination, anchor))
}

/// A disk promise belongs to the filesystem of the nearest existing prefix.
pub(crate) fn canonical_disk_ancestor(path: &Path) -> Result<PathBuf> {
    let absolute;
    let path = if path.is_absolute() {
        path
    } else {
        absolute = std::env::current_dir()?.join(path);
        &absolute
    };
    Ok(canonical_prefix(path, Resolution::DiskAncestor)?.0)
}

/// Resolve aliases even after their final file or target has been pruned.
pub(crate) fn canonical_missing_path(path: &Path) -> Result<PathBuf> {
    let (mut prefix, tail) = canonical_prefix(path, Resolution::Lineage)?;
    prefix.extend(tail.into_iter().rev());
    Ok(prefix)
}

fn canonical_prefix(path: &Path, resolution: Resolution) -> Result<(PathBuf, Vec<OsString>)> {
    let lineage = resolution == Resolution::Lineage;
    let absent = |error: &io::Error| match error.kind() {
        io::ErrorKind::NotFound => true,
        io::ErrorKind::NotADirectory => lineage,
        _ => false,
    };
    let mut path = std::borrow::Cow::Borrowed(path);
    'aliases: for _ in 0..=40 {
        let mut tail = Vec::new();
        for ancestor in path.ancestors() {
            let ancestor = if lineage && ancestor.as_os_str().is_empty() {
                Path::new(".")
            } else {
                ancestor
            };
            match ancestor.canonicalize() {
                Ok(prefix) => return Ok((prefix, tail)),
                Err(error) if absent(&error) => {}
                Err(error) => return Err(error.into()),
            }
            if lineage {
                match ancestor.symlink_metadata() {
                    Ok(metadata) if metadata.is_symlink() => {
                        let link = fs::read_link(ancestor)?;
                        let mut target = ancestor
                            .parent()
                            .context("source alias has no parent")?
                            .join(link);
                        target.extend(tail.iter().rev());
                        path = std::borrow::Cow::Owned(target);
                        continue 'aliases;
                    }
                    Ok(_) => {}
                    Err(error) if absent(&error) => {}
                    Err(error) => return Err(error.into()),
                }
            }
            if resolution != Resolution::DiskAncestor {
                tail.push(
                    ancestor
                        .file_name()
                        .context("cannot resolve path prefix")?
                        .to_owned(),
                );
            }
        }
        bail!("path has no existing prefix");
    }
    bail!("too many source path aliases")
}

/// Open a descriptor without following a final symlink or blocking on a FIFO on Unix.
pub fn open_read_only(path: &Path) -> io::Result<File> {
    let mut options = OpenOptions::new();
    options.read(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        options.custom_flags(libc::O_NOFOLLOW | libc::O_NONBLOCK);
    }
    options.open(path)
}

/// Apply read-only permissions to the opened file.
pub fn set_read_only(file: &File, mut permissions: Permissions) -> io::Result<()> {
    permissions.set_readonly(true);
    file.set_permissions(permissions)
}

/// Copy the admitted prefix between open files. A short input returns false.
pub fn copy_prefix(
    input: &mut File,
    output: &mut File,
    mut remaining: u64,
    fence: &crate::Fence<'_>,
) -> anyhow::Result<bool> {
    #[cfg(not(target_os = "linux"))]
    let mut buffer = [0; 64 * 1024];
    while remaining > 0 {
        fence.poll()?;
        // Bound kernel copies between ownership checks as well.
        #[cfg(target_os = "linux")]
        let count = io::copy(&mut (&mut *input).take(remaining.min(1024 * 1024)), output)?;
        #[cfg(not(target_os = "linux"))]
        let count = {
            use std::io::Write;
            let count = remaining.min(buffer.len() as u64) as usize;
            match input.read_exact(&mut buffer[..count]) {
                Ok(()) => output.write_all(&buffer[..count])?,
                Err(error) if error.kind() == io::ErrorKind::UnexpectedEof => return Ok(false),
                Err(error) => return Err(error.into()),
            }
            count as u64
        };
        if count == 0 {
            return Ok(false);
        }
        remaining -= count;
    }
    fence.poll()?;
    Ok(true)
}

/// Return the process's current soft limit on open file descriptors.
#[cfg(any(target_os = "linux", target_os = "macos"))]
pub fn file_descriptor_limit() -> Option<usize> {
    let mut limit = std::mem::MaybeUninit::<libc::rlimit>::uninit();
    // SAFETY: getrlimit initializes the supplied structure on success.
    if unsafe { libc::getrlimit(libc::RLIMIT_NOFILE, limit.as_mut_ptr()) } != 0 {
        return None;
    }
    Some(usize::try_from(unsafe { limit.assume_init() }.rlim_cur).unwrap_or(usize::MAX))
}

/// Clone a regular file into an opened directory on macOS. Unavailable cloning
/// support and different volumes leave the caller free to stream the copy.
#[cfg(target_os = "macos")]
pub fn try_clone_file(
    source: &std::fs::File,
    directory: &std::fs::File,
    name: &std::ffi::OsStr,
) -> std::io::Result<bool> {
    use std::{
        ffi::CString,
        io,
        os::{fd::AsRawFd, unix::ffi::OsStrExt},
    };
    if Path::new(name).file_name() != Some(name)
        || !source.metadata()?.is_file()
        || !directory.metadata()?.is_dir()
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "cloning requires a regular file and one destination name",
        ));
    }
    let name = CString::new(name.as_bytes())?;
    // SAFETY: The descriptors remain open for the call. The destination is a
    // NUL-terminated single component rooted in the supplied directory.
    let result =
        unsafe { libc::fclonefileat(source.as_raw_fd(), directory.as_raw_fd(), name.as_ptr(), 0) };
    publication_syscall(result, &[libc::EXDEV, libc::ENOTSUP, libc::EOPNOTSUPP])
}

/// Name an anonymous Linux file in an opened directory without replacing an entry.
#[cfg(target_os = "linux")]
pub(crate) fn try_link_anonymous(
    source: &std::fs::File,
    directory: &std::fs::File,
    name: &std::ffi::OsStr,
) -> std::io::Result<bool> {
    use std::{
        ffi::CString,
        io,
        os::{fd::AsRawFd, unix::ffi::OsStrExt},
    };
    if Path::new(name).file_name() != Some(name) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "expected one filename",
        ));
    }
    let name = CString::new(name.as_bytes())?;
    let descriptor = CString::new(format!("/proc/self/fd/{}", source.as_raw_fd()))?;
    // SAFETY: Both descriptors remain open. The source resolves to that open
    // descriptor and the destination is a single component in the directory.
    let result = unsafe {
        libc::linkat(
            libc::AT_FDCWD,
            descriptor.as_ptr(),
            directory.as_raw_fd(),
            name.as_ptr(),
            libc::AT_SYMLINK_FOLLOW,
        )
    };
    publication_syscall(
        result,
        &[libc::ENOENT, libc::EXDEV, libc::EOPNOTSUPP, libc::EPERM],
    )
}

/// Share the source's extents with an empty, freshly created regular file.
/// The caller can copy into the same destination when reflinks are unavailable.
#[cfg(target_os = "linux")]
pub fn try_reflink(source: &std::fs::File, output: &std::fs::File) -> std::io::Result<bool> {
    use std::os::fd::AsRawFd;

    // SAFETY: Both descriptors remain open for the call and ioctl uses the
    // source descriptor as an integer argument.
    let result = unsafe {
        libc::ioctl(
            output.as_raw_fd(),
            libc::FICLONE,
            source.as_raw_fd() as libc::c_ulong,
        )
    };
    publication_syscall(
        result,
        &[
            libc::EOPNOTSUPP,
            libc::ENOTTY,
            libc::EXDEV,
            libc::ENOSYS,
            libc::EINVAL,
        ],
    )
}

#[cfg(any(target_os = "macos", target_os = "linux"))]
fn publication_syscall(result: libc::c_int, fallback: &[libc::c_int]) -> io::Result<bool> {
    if result == 0 {
        return Ok(true);
    }
    let error = io::Error::last_os_error();
    if error
        .raw_os_error()
        .is_some_and(|code| fallback.contains(&code))
    {
        Ok(false)
    } else {
        Err(error)
    }
}

#[cfg(any(target_os = "macos", target_os = "linux"))]
fn statfs(path: &Path) -> Option<libc::statfs> {
    use std::ffi::CString;
    use std::os::unix::ffi::OsStrExt;
    let path = CString::new(path.as_os_str().as_bytes()).ok()?;
    let mut stat = std::mem::MaybeUninit::<libc::statfs>::uninit();
    // SAFETY: `path` is a valid C string and `stat` points to writable memory
    // of the right type; statfs initialises it on success.
    if unsafe { libc::statfs(path.as_ptr(), stat.as_mut_ptr()) } != 0 {
        return None;
    }
    // SAFETY: statfs returned 0, so the structure is initialised.
    Some(unsafe { stat.assume_init() })
}

/// The filesystem type name of `path`, for example `apfs` or `nfs`.
#[cfg(target_os = "macos")]
pub fn type_name(path: &Path) -> Option<String> {
    let stat = statfs(path)?;
    Some(
        stat.f_fstypename
            .iter()
            .take_while(|byte| **byte != 0)
            .map(|byte| *byte as u8 as char)
            .collect(),
    )
}

/// The filesystem type name of `path`, for example `ext4` or `nfs`.
#[cfg(target_os = "linux")]
pub fn type_name(path: &Path) -> Option<String> {
    let magic = statfs(path)?.f_type as u64;
    Some(
        match magic {
            0x6969 => "nfs",
            0x517B => "smb",
            0xFF53_4D42 => "cifs",
            0xFE53_4D42 => "smb2",
            0x0BD0_0BD0 => "lustre",
            0x4750_4653 => "gpfs",
            0x6573_5546 => "fuse",
            0x00C3_6400 => "ceph",
            0x1983_0326 => "beegfs",
            0x5346_414F => "afs",
            0xEF53 => "ext4",
            0x5846_5342 => "xfs",
            0x9123_683E => "btrfs",
            0x0102_1994 => "tmpfs",
            0x2FC1_2FC1 => "zfs",
            _ => return Some(format!("0x{magic:x}")),
        }
        .to_owned(),
    )
}

#[cfg(not(any(target_os = "macos", target_os = "linux")))]
pub fn type_name(_path: &Path) -> Option<String> {
    None
}

/// Whether a filesystem type name denotes a network or cluster filesystem.
pub fn is_network(type_name: &str) -> bool {
    let name = type_name.to_ascii_lowercase();
    [
        "nfs", "smb", "cifs", "smb2", "smbfs", "afpfs", "webdav", "lustre", "gpfs", "fuse",
        "osxfuse", "macfuse", "ceph", "beegfs", "afs", "9p",
    ]
    .iter()
    .any(|network| name == *network || name.starts_with(&format!("{network}.")))
}

/// Whether several computers may share the files at `path`.
pub(crate) fn on_network(path: &Path) -> bool {
    path.ancestors()
        .find(|path| path.exists())
        .and_then(type_name)
        .is_some_and(|name| is_network(&name))
}

/// A warning for `path`, when it is on a network or cluster filesystem.
pub fn network_warning(path: &Path) -> Option<String> {
    let name = type_name(path)?;
    is_network(&name).then(|| {
        format!(
            "{} is on a {name} filesystem, where the file locks and shared memory of a catalog are unreliable; long commands have damaged it on such a filesystem (see docs/operations.md)",
            path.display()
        )
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_file_that_is_busy_for_a_moment_is_replaced() {
        let mut left = 3;
        let mut rename = || {
            left -= 1;
            match left {
                0 => Ok(()),
                _ => Err(io::ErrorKind::ResourceBusy.into()),
            }
        };
        retry_while_busy(&mut rename).unwrap();
        let denied = || Err(io::ErrorKind::PermissionDenied.into());
        assert!(retry_while_busy(denied).is_err());
    }

    #[test]
    fn local_temporary_directories_are_not_network_filesystems() {
        let root = tempfile::tempdir().unwrap();
        if let Some(name) = type_name(root.path()) {
            assert!(!is_network(&name), "{name}");
        }
        assert!(network_warning(root.path()).is_none());
        assert!(is_network("nfs") && is_network("fuse.sshfs") && !is_network("apfs"));
    }
}
