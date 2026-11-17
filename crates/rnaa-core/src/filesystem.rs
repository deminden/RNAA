//! Identify filesystems on which RNAA's catalog locking is unreliable.
//!
//! The project catalog and the resource pool are SQLite databases in WAL mode
//! guarded by advisory file locks. WAL needs shared memory between processes
//! and `flock` must be honoured across clients; on NFS, SMB and most cluster
//! filesystems one or both are missing or unreliable. RNAA warns rather than
//! refuses (owner decision 7); see docs/operations.md for a safe layout.
use std::path::Path;

/// The filesystem type name of `path`, for example `apfs`, `ext4` or `nfs`.
#[cfg(target_os = "macos")]
pub fn type_name(path: &Path) -> Option<String> {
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
    let stat = unsafe { stat.assume_init() };
    let name = stat
        .f_fstypename
        .iter()
        .take_while(|byte| **byte != 0)
        .map(|byte| *byte as u8 as char)
        .collect::<String>();
    Some(name)
}

/// The filesystem type name of `path`, for example `ext4` or `nfs`.
#[cfg(target_os = "linux")]
pub fn type_name(path: &Path) -> Option<String> {
    use std::ffi::CString;
    use std::os::unix::ffi::OsStrExt;
    let path = CString::new(path.as_os_str().as_bytes()).ok()?;
    let mut stat = std::mem::MaybeUninit::<libc::statfs>::uninit();
    // SAFETY: as above.
    if unsafe { libc::statfs(path.as_ptr(), stat.as_mut_ptr()) } != 0 {
        return None;
    }
    // SAFETY: statfs returned 0, so the structure is initialised.
    let magic = unsafe { stat.assume_init() }.f_type as u64;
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

/// A warning for `path`, when it is on a network or cluster filesystem.
pub fn network_warning(path: &Path) -> Option<String> {
    let name = type_name(path)?;
    is_network(&name).then(|| {
        format!(
            "{} is on a {name} filesystem; SQLite WAL and file locks used by the project catalog and resource pool are unreliable there. Keep the project and resources.pool_root on local disk (see docs/operations.md)",
            path.display()
        )
    })
}

#[cfg(test)]
mod tests {
    use super::*;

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
