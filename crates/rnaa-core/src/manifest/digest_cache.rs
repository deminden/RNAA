//! Process-wide cache of file digests keyed by path and validated by file identity.
//!
//! A file is hashed once; later questions about the same unchanged file are
//! answered from its identity (device, inode, length, and modification and
//! status-change times). Any write, truncation, rename over the path or
//! permission change alters the inode or the change time, so the entry no
//! longer matches and the file is hashed again.
//!
//! Filesystem timestamps are coarser than they look (Linux stamps files from
//! a clock that advances once per scheduler tick; some filesystems store whole
//! seconds), so a same-size rewrite soon after a write can keep the identity.
//! As in git's "racy" rule, a digest is remembered only if the file had not
//! been modified for a safety margin before reading began: any later write
//! then necessarily carries a later timestamp. Platforms without inode
//! identity never use the cache.
use std::collections::HashMap;
use std::fs::Metadata;
use std::path::{Path, PathBuf};
use std::sync::{LazyLock, Mutex};
use std::time::{Duration, SystemTime, UNIX_EPOCH};

/// Margin for filesystems that report sub-second timestamps.
const FINE_MARGIN: Duration = Duration::from_millis(50);
/// Margin for filesystems that report whole seconds.
const COARSE_MARGIN: Duration = Duration::from_secs(2);

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(crate) enum Algorithm {
    Sha256,
    Md5,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct FileIdentity {
    dev: u64,
    ino: u64,
    len: u64,
    mtime: (i64, i64),
    ctime: (i64, i64),
}

impl FileIdentity {
    #[cfg(unix)]
    pub(crate) fn of(metadata: &Metadata) -> Option<Self> {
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
    pub(crate) fn of(_metadata: &Metadata) -> Option<Self> {
        None
    }

    /// The later of the modification and status-change times.
    fn last_change(&self) -> Duration {
        let (seconds, nanos) = self.mtime.max(self.ctime);
        Duration::new(seconds.max(0) as u64, nanos.clamp(0, 999_999_999) as u32)
    }

    /// Whether a digest read starting at `read_started` cannot be confused
    /// with a later same-size rewrite that keeps this identity.
    fn settled_before(&self, read_started: SystemTime) -> bool {
        let margin = if self.mtime.1 != 0 || self.ctime.1 != 0 {
            FINE_MARGIN
        } else {
            COARSE_MARGIN
        };
        read_started
            .duration_since(UNIX_EPOCH)
            .is_ok_and(|started| started > self.last_change() + margin)
    }
}

/// Whether a read starting at `read_started` is protected from same-tick
/// rewrites by the file's timestamps alone.
pub(crate) fn settled(metadata: &Metadata, read_started: SystemTime) -> bool {
    FileIdentity::of(metadata).is_some_and(|identity| identity.settled_before(read_started))
}

type Entries = HashMap<(PathBuf, Algorithm), (FileIdentity, String)>;
static ENTRIES: LazyLock<Mutex<Entries>> = LazyLock::new(|| Mutex::new(HashMap::new()));

/// The remembered digest of `path`, if its current identity still matches.
pub(crate) fn lookup(path: &Path, algorithm: Algorithm, metadata: &Metadata) -> Option<String> {
    let identity = FileIdentity::of(metadata)?;
    let entries = ENTRIES.lock().ok()?;
    let (stored, digest) = entries.get(&(path.to_path_buf(), algorithm))?;
    (*stored == identity).then(|| digest.clone())
}

/// Remember a digest computed from a read that started at `read_started`
/// while the file kept the identity in `metadata` throughout.
pub(crate) fn remember(
    path: &Path,
    algorithm: Algorithm,
    metadata: &Metadata,
    read_started: SystemTime,
    digest: &str,
) {
    let Some(identity) = FileIdentity::of(metadata) else {
        return;
    };
    if !identity.settled_before(read_started) {
        return;
    }
    if let Ok(mut entries) = ENTRIES.lock() {
        entries.insert(
            (path.to_path_buf(), algorithm),
            (identity, digest.to_owned()),
        );
    }
}

/// Forget every remembered digest, so the next question re-reads the files.
/// Used by explicit verification commands and by tests of the reading path.
pub fn forget_all() {
    if let Ok(mut entries) = ENTRIES.lock() {
        entries.clear();
    }
}

#[cfg(all(test, unix))]
mod tests {
    use super::*;
    use std::fs;

    #[test]
    fn entries_follow_the_file_identity_and_the_racy_rule() -> anyhow::Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("file");
        fs::write(&path, b"original")?;
        let metadata = fs::metadata(&path)?;
        // A read that starts right after the write could be confused with a
        // rewrite in the same timestamp tick, so it is not remembered.
        remember(
            &path,
            Algorithm::Sha256,
            &metadata,
            SystemTime::now(),
            "early",
        );
        assert!(lookup(&path, Algorithm::Sha256, &metadata).is_none());
        let later = SystemTime::now() + Duration::from_secs(3);
        remember(&path, Algorithm::Sha256, &metadata, later, "digest");
        assert_eq!(
            lookup(&path, Algorithm::Sha256, &fs::metadata(&path)?).as_deref(),
            Some("digest")
        );
        assert!(lookup(&path, Algorithm::Md5, &metadata).is_none());
        // Same size, different content: once the clock has moved past the
        // margin (as the real read time guarantees), the change time differs.
        std::thread::sleep(FINE_MARGIN + Duration::from_millis(20));
        fs::write(&path, b"modified")?;
        let fine = FileIdentity::of(&metadata).is_some_and(|id| id.mtime.1 != 0);
        if fine {
            assert!(lookup(&path, Algorithm::Sha256, &fs::metadata(&path)?).is_none());
        }
        // Replacement by rename changes the inode.
        let other = root.path().join("other");
        fs::write(&other, b"original")?;
        remember(
            &path,
            Algorithm::Sha256,
            &fs::metadata(&path)?,
            later,
            "digest",
        );
        fs::rename(&other, &path)?;
        assert!(lookup(&path, Algorithm::Sha256, &fs::metadata(&path)?).is_none());
        Ok(())
    }
}
