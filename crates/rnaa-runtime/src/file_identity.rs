//! Filesystem observations shared by artifact verification and native readers.
use std::{fs::Metadata, time::Duration};

/// Name-independent identity for an inode. Callers check type and permissions.
#[derive(
    Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, serde::Serialize, serde::Deserialize,
)]
#[serde(deny_unknown_fields)]
pub struct InodeIdentity {
    pub device: u64,
    pub inode: u64,
}

impl InodeIdentity {
    #[cfg(unix)]
    pub fn of(metadata: &Metadata) -> Self {
        use std::os::unix::fs::MetadataExt;
        Self {
            device: metadata.dev(),
            inode: metadata.ino(),
        }
    }
}

#[cfg(unix)]
pub fn same_inode(left: &Metadata, right: &Metadata) -> bool {
    InodeIdentity::of(left) == InodeIdentity::of(right)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct FileIdentity {
    dev: u64,
    ino: u64,
    len: u64,
    mtime: (i64, i64),
    ctime: (i64, i64),
}

impl FileIdentity {
    #[cfg(unix)]
    pub fn of(metadata: &Metadata) -> Option<Self> {
        use std::os::unix::fs::MetadataExt;
        metadata.is_file().then(|| Self {
            dev: metadata.dev(),
            ino: metadata.ino(),
            len: metadata.len(),
            mtime: (metadata.mtime(), metadata.mtime_nsec()),
            ctime: (metadata.ctime(), metadata.ctime_nsec()),
        })
    }

    #[cfg(not(unix))]
    pub fn of(_metadata: &Metadata) -> Option<Self> {
        None
    }

    /// The later of the modification and status-change times since the epoch.
    pub fn last_change(&self) -> Duration {
        let (seconds, nanos) = self.mtime.max(self.ctime);
        Duration::new(seconds.max(0) as u64, nanos.clamp(0, 999_999_999) as u32)
    }

    pub fn len(&self) -> u64 {
        self.len
    }

    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    pub fn has_subsecond_times(&self) -> bool {
        self.mtime.1 != 0 || self.ctime.1 != 0
    }
}

#[cfg(unix)]
pub fn same_observation(left: &Metadata, right: &Metadata) -> bool {
    FileIdentity::of(left).is_some_and(|left| FileIdentity::of(right) == Some(left))
}

#[cfg(not(unix))]
pub fn same_observation(left: &Metadata, right: &Metadata) -> bool {
    left.is_file()
        && right.is_file()
        && left.len() == right.len()
        && left.modified().ok() == right.modified().ok()
        && left.created().ok() == right.created().ok()
}
