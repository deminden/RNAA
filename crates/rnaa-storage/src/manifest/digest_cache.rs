//! Process-wide cache keyed by canonical path and validated by file identity.
//!
//! A file is hashed once; later questions about the same unchanged file are
//! answered from its identity (device, inode, length, and modification and
//! status-change times). Any write, truncation, rename over the path or
//! permission change alters the inode or the change time, so the entry no
//! longer matches and the file is hashed again.
//!
//! APFS reports nanosecond changes. Other filesystems may use a coarse clock
//! even when their timestamp fields have nanosecond precision. A recent digest
//! is remembered only when the filesystem and observation qualify, or after
//! the timestamp has settled. Platforms without inode identity skip caching.
//!
//! Digests of large files also go to the project's digest store when a command
//! has attached one, under the same identity check.
use super::digest_store;
pub(crate) use rnaa_runtime::file_identity::FileIdentity;
use std::fs::Metadata;
use std::path::{Path, PathBuf};
use std::sync::{LazyLock, Mutex};
use std::time::{Duration, SystemTime, UNIX_EPOCH};
use std::{cell::Cell, collections::HashMap};

/// Margin for filesystems that report sub-second timestamps.
const FINE_MARGIN: Duration = Duration::from_millis(50);
/// Margin for filesystems that report whole seconds.
const COARSE_MARGIN: Duration = Duration::from_secs(2);

#[derive(Clone, Copy)]
pub(crate) struct DigestStart {
    wall: SystemTime,
    #[cfg(target_os = "linux")]
    coarse: Option<Duration>,
}

impl DigestStart {
    pub(crate) fn now() -> Self {
        Self {
            #[cfg(target_os = "linux")]
            coarse: linux_coarse_time(),
            wall: SystemTime::now(),
        }
    }

    #[cfg(test)]
    pub(crate) fn at(wall: SystemTime) -> Self {
        Self {
            wall,
            #[cfg(target_os = "linux")]
            coarse: None,
        }
    }
}

#[cfg(target_os = "linux")]
fn linux_coarse_time() -> Option<Duration> {
    let mut time = std::mem::MaybeUninit::uninit();
    // SAFETY: clock_gettime initializes time on success.
    if unsafe { libc::clock_gettime(libc::CLOCK_REALTIME_COARSE, time.as_mut_ptr()) } != 0 {
        return None;
    }
    let time = unsafe { time.assume_init() };
    Some(Duration::new(
        time.tv_sec.try_into().ok()?,
        time.tv_nsec.try_into().ok()?,
    ))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Algorithm {
    Sha256,
    Md5,
}

/// Whether a digest read starting at `read_started` cannot be confused
/// with a later same-size rewrite that keeps this identity.
fn reusable_before(
    last_change: Duration,
    has_subsecond_times: bool,
    read_started: SystemTime,
    recent_safe: impl FnOnce() -> bool,
) -> bool {
    let Ok(started) = read_started.duration_since(UNIX_EPOCH) else {
        return false;
    };
    let Some(age) = started.checked_sub(last_change) else {
        return false;
    };
    if !has_subsecond_times {
        return age > COARSE_MARGIN;
    }
    age > FINE_MARGIN || (!age.is_zero() && recent_safe())
}

/// Determine whether a read started after the file's last observable change.
/// Query the filesystem only for recent subsecond observations.
pub(crate) fn reusable_identity(
    path: &Path,
    metadata: &Metadata,
    read_started: DigestStart,
) -> Option<FileIdentity> {
    FileIdentity::of(metadata).filter(|identity| {
        let last_change = identity.last_change();
        reusable_before(
            last_change,
            identity.has_subsecond_times(),
            read_started.wall,
            || {
                #[cfg(target_os = "linux")]
                {
                    use std::os::unix::fs::MetadataExt;
                    // ext4 stores subsecond ctime when the inode supports it.
                    // The kernel's coarse clock must have advanced already
                    // when the read started. A rewrite in that tick cannot
                    // keep the old ctime, even on a pre-multigrain kernel.
                    metadata.ctime_nsec() != 0
                        && read_started
                            .coarse
                            .is_some_and(|coarse| coarse > last_change)
                        && crate::filesystem::type_name(path).as_deref() == Some("ext4")
                }
                #[cfg(not(target_os = "linux"))]
                {
                    cfg!(target_os = "macos")
                        && crate::filesystem::type_name(path).as_deref() == Some("apfs")
                }
            },
        )
    })
}

/// Reading files of this size takes longer than the wait for their timestamp to settle.
const WORTH_WAITING: u64 = 64 * 1024 * 1024;

/// Start to read a file for its digest. The digest of a large file that was changed just
/// now, such as a finished download, is worth a short wait: without it the digest could
/// not be remembered, and the next step would read the whole file again.
pub(crate) fn settled(metadata: &Metadata) -> DigestStart {
    let start = DigestStart::now();
    let recent = FileIdentity::of(metadata)
        .filter(|identity| enabled() && identity.has_subsecond_times())
        .and_then(|identity| {
            let now = start.wall.duration_since(UNIX_EPOCH).ok()?;
            FINE_MARGIN.checked_sub(now.checked_sub(identity.last_change())?)
        });
    match recent {
        Some(left) if metadata.len() >= WORTH_WAITING => {
            std::thread::park_timeout(left + Duration::from_millis(5));
            DigestStart::now()
        }
        _ => start,
    }
}

type Entries = HashMap<(PathBuf, Algorithm), (FileIdentity, String)>;
static ENTRIES: LazyLock<Mutex<Entries>> = LazyLock::new(|| Mutex::new(HashMap::new()));
thread_local! {
    static UNCACHED: Cell<bool> = const { Cell::new(false) };
}

/// Bypass the process cache for an explicit verification on this thread.
pub fn with_uncached_digests<T>(verify: impl FnOnce() -> T) -> T {
    struct Restore(bool);
    impl Drop for Restore {
        fn drop(&mut self) {
            UNCACHED.set(self.0);
        }
    }
    let _restore = Restore(UNCACHED.replace(true));
    verify()
}

pub(crate) fn enabled() -> bool {
    !UNCACHED.get()
}

/// The remembered digest of `path`, if its current identity still matches.
pub(crate) fn lookup(path: &Path, algorithm: Algorithm, metadata: &Metadata) -> Option<String> {
    if UNCACHED.get() {
        return None;
    }
    let identity = FileIdentity::of(metadata)?;
    let key = (path.canonicalize().ok()?, algorithm);
    if let Some((stored, digest)) = ENTRIES.lock().ok()?.get(&key)
        && *stored == identity
    {
        return Some(digest.clone());
    }
    let digest = digest_store::lookup(&key.0, algorithm, identity)?;
    ENTRIES.lock().ok()?.insert(key, (identity, digest.clone()));
    Some(digest)
}

/// Remember a digest after the caller verified a reusable identity remained stable.
pub(crate) fn remember(path: &Path, algorithm: Algorithm, identity: FileIdentity, digest: &str) {
    if UNCACHED.get() {
        return;
    }
    let Ok(path) = path.canonicalize() else {
        return;
    };
    let entry = (identity, digest.to_owned());
    let known = ENTRIES
        .lock()
        .is_ok_and(|entries| entries.get(&(path.clone(), algorithm)) == Some(&entry));
    if known {
        return;
    }
    digest_store::remember(&path, algorithm, identity, digest);
    if let Ok(mut entries) = ENTRIES.lock() {
        entries.insert((path, algorithm), entry);
    }
}

#[cfg(all(test, unix))]
mod tests {
    use super::*;
    use std::fs;

    #[test]
    fn a_large_file_is_read_once_even_right_after_a_change() {
        let directory = tempfile::tempdir().unwrap();
        let path = directory.path().join("reads.sra");
        let file = fs::File::create(&path).unwrap();
        file.set_len(WORTH_WAITING).unwrap();
        crate::ManifestArtifact::snapshot("SRA", &path).unwrap();
        let metadata = fs::metadata(&path).unwrap();
        assert!(lookup(&path, Algorithm::Sha256, &metadata).is_some());
    }

    #[test]
    fn only_qualified_subsecond_timestamps_can_be_reused_immediately() {
        let fine = Duration::new(10, 2);
        let coarse = Duration::from_secs(10);
        let changed = UNIX_EPOCH + fine;
        let later = changed + Duration::from_nanos(1);
        assert!(!reusable_before(fine, true, changed, || true));
        assert!(reusable_before(fine, true, later, || true));
        assert!(!reusable_before(fine, true, later, || false));
        assert!(!reusable_before(coarse, false, later, || panic!(
            "coarse observation consulted filesystem"
        )));
        assert!(reusable_before(
            coarse,
            false,
            later + COARSE_MARGIN,
            || false
        ));
    }

    #[cfg(target_os = "linux")]
    #[test]
    fn ext4_digest_reuse_requires_a_later_coarse_tick() -> anyhow::Result<()> {
        let root = tempfile::tempdir()?;
        if crate::filesystem::type_name(root.path()).as_deref() != Some("ext4") {
            return Ok(());
        }
        let path = root.path().join("file");
        fs::write(&path, b"original")?;
        let metadata = fs::metadata(&path)?;
        let last_change = FileIdentity::of(&metadata).unwrap().last_change();
        let next = last_change + Duration::from_nanos(1);
        let start = DigestStart {
            wall: UNIX_EPOCH + next,
            coarse: Some(last_change),
        };
        assert!(reusable_identity(&path, &metadata, start).is_none());
        if last_change.subsec_nanos() != 0 {
            let start = DigestStart {
                coarse: Some(next),
                ..start
            };
            assert!(reusable_identity(&path, &metadata, start).is_some());
        }
        Ok(())
    }

    #[test]
    fn entries_follow_the_file_identity_and_the_racy_rule() -> anyhow::Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("file");
        fs::write(&path, b"original")?;
        let metadata = fs::metadata(&path)?;
        let changed = UNIX_EPOCH + FileIdentity::of(&metadata).unwrap().last_change();
        // A read that starts right after the write could be confused with a
        // rewrite in the same timestamp tick, so it is not remembered.
        assert!(reusable_identity(&path, &metadata, DigestStart::at(changed)).is_none());
        assert!(lookup(&path, Algorithm::Sha256, &metadata).is_none());
        let artifact = super::super::ManifestArtifact::snapshot("TEST", &path)?;
        let later = changed + COARSE_MARGIN + Duration::from_secs(1);
        remember(
            &path,
            Algorithm::Sha256,
            reusable_identity(&path, &metadata, DigestStart::at(later)).unwrap(),
            &artifact.checksum,
        );
        assert_eq!(
            lookup(&path, Algorithm::Sha256, &fs::metadata(&path)?).as_deref(),
            Some(artifact.checksum.as_str())
        );
        fs::create_dir(root.path().join("subdir"))?;
        let alias = root.path().join("subdir/../file");
        assert_eq!(
            lookup(&alias, Algorithm::Sha256, &fs::metadata(&alias)?).as_deref(),
            Some(artifact.checksum.as_str())
        );
        assert!(lookup(&path, Algorithm::Md5, &metadata).is_none());
        with_uncached_digests(|| {
            assert!(lookup(&path, Algorithm::Sha256, &metadata).is_none());
            with_uncached_digests(|| {
                assert!(lookup(&path, Algorithm::Sha256, &metadata).is_none())
            });
            assert!(lookup(&path, Algorithm::Sha256, &metadata).is_none());
        });
        assert!(lookup(&path, Algorithm::Sha256, &metadata).is_some());
        // Advance mtime explicitly so the replacement is visible even to a
        // filesystem with coarse timestamps.
        fs::write(&path, b"modified")?;
        fs::File::open(&path)?.set_modified(later)?;
        assert!(lookup(&path, Algorithm::Sha256, &fs::metadata(&path)?).is_none());
        assert!(!artifact.matches_file()?);
        // Replacement by rename changes the inode.
        let other = root.path().join("other");
        fs::write(&other, b"original")?;
        let modified = fs::metadata(&path)?;
        let modified_at = UNIX_EPOCH + FileIdentity::of(&modified).unwrap().last_change();
        remember(
            &path,
            Algorithm::Sha256,
            reusable_identity(
                &path,
                &modified,
                DigestStart::at(modified_at + COARSE_MARGIN + Duration::from_secs(1)),
            )
            .unwrap(),
            "digest",
        );
        assert!(lookup(&path, Algorithm::Sha256, &modified).is_some());
        fs::rename(&other, &path)?;
        assert!(lookup(&path, Algorithm::Sha256, &fs::metadata(&path)?).is_none());
        Ok(())
    }
}
