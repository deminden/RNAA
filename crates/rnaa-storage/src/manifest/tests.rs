use super::*;
use crate::error::{Condition, condition};
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

#[test]
fn reference_prefix_capture_uses_the_digest_of_the_entire_file() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("input");
    let data = (0..180_000).map(|i| (i % 251) as u8).collect::<Vec<_>>();
    fs::write(&path, &data)?;
    let expected = ManifestArtifact::snapshot("TEST", &path)?;
    let prefix = || ManifestArtifact::snapshot_prefix_checked::<3>("TEST", &path, &Fence::never());
    assert_eq!(
        with_uncached_digests(prefix)?,
        (expected.clone(), [0, 1, 2])
    );
    if let Some(identity) = digest_cache::FileIdentity::of(&fs::metadata(&path)?) {
        digest_cache::remember(
            &path,
            digest_cache::Algorithm::Sha256,
            identity,
            &expected.checksum,
        );
    }
    assert_eq!(prefix()?, (expected, [0, 1, 2]));
    fs::write(&path, b"x")?;
    assert_eq!(prefix()?.1, [b'x', 0, 0]);
    Ok(())
}

#[test]
fn checked_file_verification_propagates_cancellation_during_hashing() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("input");
    fs::write(&path, vec![b'x'; 2 * 1024 * 1024])?;
    let source = ManifestArtifact::snapshot("TEST", &path)?;
    let checks = AtomicUsize::new(0);
    let probe = || {
        if checks.fetch_add(1, Relaxed) >= 2 {
            return Err(Condition::Cancelled.into());
        }
        Ok(())
    };
    let fence = Fence::unthrottled(&probe);
    let error = with_uncached_digests(|| source.matches_file_checked(&fence)).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    assert!(source.matches_file()?);
    Ok(())
}

#[test]
#[cfg(unix)]
fn snapshots_reject_growth_truncation_and_path_replacement_during_reads() -> Result<()> {
    let temp = tempfile::tempdir()?;
    let path = temp.path().join("input");
    let original = vec![b'a'; 128 * 1024];
    for change in ["grow", "truncate", "replace", "rewrite"] {
        fs::write(&path, &original)?;
        let checks = AtomicUsize::new(0);
        let probe = || {
            // The second poll occurs after the first chunk was read.
            if checks.fetch_add(1, Relaxed) != 1 {
                return Ok(());
            }
            match change {
                "grow" => {
                    use std::io::Write;
                    fs::OpenOptions::new()
                        .append(true)
                        .open(&path)?
                        .write_all(b"extra")?;
                }
                "truncate" => fs::write(&path, b"short")?,
                "replace" => {
                    let replacement = temp.path().join("replacement");
                    fs::write(&replacement, &original)?;
                    fs::rename(replacement, &path)?;
                }
                "rewrite" => fs::write(&path, vec![b'b'; original.len()])?,
                _ => unreachable!(),
            }
            Ok(())
        };
        let fence = Fence::unthrottled(&probe);
        let result = with_uncached_digests(|| stable_digest::<Sha256>(&path, None, None, &fence))?;
        assert!(checks.load(Relaxed) >= 2, "{change} was not exercised");
        assert!(result.is_none(), "{change} was not detected");
    }
    fs::write(&path, &original)?;
    let witness = ManifestArtifact::snapshot("TEST", &path)?;
    assert_eq!(witness.bytes, original.len() as u64);
    assert_eq!(
        witness.checksum,
        crate::util::file_checksum::<crate::util::Sha256>(&path)?
    );
    assert_eq!(
        ManifestArtifact::snapshot_exact_checked("TEST", &path, witness.bytes, &Fence::never())?,
        witness
    );
    assert!(
        ManifestArtifact::snapshot_exact_checked("TEST", &path, witness.bytes - 1, &Fence::never())
            .is_err()
    );
    assert!(witness.matches_file()?);
    fs::remove_file(&path)?;
    assert!(!witness.matches_file()?);
    assert!(ManifestArtifact::snapshot("TEST", &path).is_err());
    Ok(())
}

#[test]
fn witness_detects_same_size_corruption() -> anyhow::Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("artifact");
    fs::write(&path, b"source")?;
    let witness = ManifestArtifact::snapshot("TEST", &path)?;
    assert!(witness.matches_file()?);
    fs::write(&path, b"broken")?;
    assert!(!witness.matches_file()?);
    Ok(())
}

#[cfg(unix)]
#[test]
fn a_file_that_is_linked_elsewhere_meanwhile_is_still_the_same_file() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("index");
    fs::write(&path, vec![7; 200_000])?;
    let expected = ManifestArtifact::snapshot("INDEX", &path)?;
    // Another inode, so that nothing is known about it.
    fs::copy(&path, root.path().join("copy"))?;
    fs::rename(root.path().join("copy"), &path)?;
    std::thread::sleep(std::time::Duration::from_millis(20));
    let polls = AtomicUsize::new(0);
    let link = root.path().join("link");
    let probe = || {
        // While its bytes are read.
        if polls.fetch_add(1, Relaxed) == 2 {
            fs::hard_link(&path, &link)?;
        }
        Ok(())
    };
    assert!(expected.matches_file_checked(&Fence::unthrottled(&probe))?);
    assert!(link.exists());
    Ok(())
}
