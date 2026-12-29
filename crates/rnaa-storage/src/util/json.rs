//! Stream JSON with cooperative cancellation and optional encoded-byte limits.
use super::{ByteDigest, HashingWriter, publish_file};
use crate::Fence;
use anyhow::Result;
use rnaa_runtime::json::{Layout, encode_checked};
use serde::Serialize;
use std::{
    io::{self, BufWriter, Write},
    path::Path,
};

const CHECK_BYTES: usize = 64 * 1024;

/// Count and fingerprint the exact pretty encoding with fixed working buffers.
pub fn json_pretty_encoding_checked<T: Serialize + ?Sized>(
    value: &T,
    fence: &Fence<'_>,
) -> Result<ByteDigest> {
    encode_with_digest(io::sink(), value, None, Layout::Pretty, fence)
}

/// Count and fingerprint compact JSON with an optional encoded-byte limit.
pub fn json_compact_encoding_checked<T: Serialize + ?Sized>(
    value: &T,
    maximum: Option<u64>,
    fence: &Fence<'_>,
) -> Result<ByteDigest> {
    encode_with_digest(io::sink(), value, maximum, Layout::Compact, fence)
}

fn encode_with_digest<T: Serialize + ?Sized>(
    inner: impl Write,
    value: &T,
    maximum: Option<u64>,
    layout: Layout,
    fence: &Fence<'_>,
) -> Result<ByteDigest> {
    let (writer, _) = encode_checked(
        BufWriter::with_capacity(CHECK_BYTES, HashingWriter::new(inner)),
        value,
        maximum,
        layout,
        fence,
    )?;
    let (output, _) = writer.into_parts();
    Ok(output.finish().1)
}

/// Poll while encoding and force an ownership check before replacing the file.
pub fn write_json_pretty_fenced<T: Serialize + ?Sized>(
    path: &Path,
    value: &T,
    maximum: Option<u64>,
    fence: &Fence<'_>,
) -> Result<()> {
    publish_file(
        path,
        |staged| {
            encode_checked(
                BufWriter::with_capacity(CHECK_BYTES, staged.as_file_mut()),
                value,
                maximum,
                Layout::Pretty,
                fence,
            )?;
            Ok(())
        },
        fence,
    )
}

/// Hash the written bytes in the same pass as bounded, atomic JSON publication.
pub fn write_json_encoding_fenced<T: Serialize + ?Sized>(
    path: &Path,
    value: &T,
    maximum: u64,
    layout: Layout,
    fence: &Fence<'_>,
) -> Result<ByteDigest> {
    publish_file(
        path,
        |staged| encode_with_digest(staged.as_file_mut(), value, Some(maximum), layout, fence),
        fence,
    )
}

/// Catalog JSON still needs a contiguous string for SQLite. Limit and check its
/// encoding incrementally rather than constructing an unchecked temporary value.
pub fn serialize_json_checked<T: Serialize + ?Sized>(
    value: &T,
    maximum: Option<u64>,
    fence: &Fence<'_>,
) -> Result<String> {
    fence.poll()?;
    let (bytes, _) = encode_checked(Vec::new(), value, maximum, Layout::Compact, fence)?;
    Ok(String::from_utf8(bytes)?)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::error::{Condition, condition};
    use crate::util::json_size_checked;
    use rnaa_runtime::sha256::{Digest, Sha256};
    use std::{
        cell::Cell,
        sync::atomic::{AtomicBool, AtomicUsize, Ordering},
        time::Duration,
    };

    #[test]
    fn streamed_compact_digest_matches_the_previous_encoding() -> Result<()> {
        let value = serde_json::json!(["escaped\n\"value", "\\".repeat(64 * 1024), {"rows":12}]);
        let expected = hex::encode(Sha256::digest(serde_json::to_vec(&value)?));
        assert_eq!(
            json_compact_encoding_checked(&value, None, &Fence::never())?.sha256,
            expected
        );
        Ok(())
    }

    #[test]
    fn byte_limit_preserves_the_old_file_and_accepts_exact_encoding_size() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("manifest.json");
        let value = serde_json::json!({"escaped":"\t\n\"\\α","array":[1,2,3]});
        let expected = serde_json::to_vec_pretty(&value)?;
        let encoding = json_pretty_encoding_checked(&value, &Fence::never())?;
        assert_eq!(encoding.bytes, expected.len() as u64);
        use rnaa_runtime::sha256::{Digest, Sha256};
        assert_eq!(encoding.sha256, hex::encode(Sha256::digest(&expected)));
        std::fs::write(&path, "old")?;
        let error = write_json_pretty_fenced(
            &path,
            &value,
            Some(expected.len() as u64 - 1),
            &Fence::never(),
        )
        .unwrap_err();
        assert_eq!(condition(&error), Some(Condition::ResourceRefused));
        assert_eq!(std::fs::read(&path)?, b"old");
        assert_eq!(std::fs::read_dir(root.path())?.count(), 1);
        write_json_pretty_fenced(&path, &value, Some(expected.len() as u64), &Fence::never())?;
        assert_eq!(std::fs::read(&path)?, expected);
        let compact = serde_json::to_string(&value)?;
        assert_eq!(
            json_size_checked(&value, &Fence::never())?,
            compact.len() as u64
        );
        let (_, encoded) = encode_checked(
            io::sink(),
            &value,
            Some(compact.len() as u64),
            Layout::Compact,
            &Fence::never(),
        )?;
        assert_eq!(encoded, compact.len() as u64);
        assert_eq!(
            serialize_json_checked(&value, Some(compact.len() as u64), &Fence::never())?,
            compact
        );
        let error = serialize_json_checked(&value, Some(compact.len() as u64 - 1), &Fence::never())
            .unwrap_err();
        assert_eq!(condition(&error), Some(Condition::ResourceRefused));
        Ok(())
    }

    #[test]
    fn a_single_large_string_can_be_cancelled_mid_encoding() -> Result<()> {
        struct ObservedWrite<'a>(&'a AtomicUsize);
        impl Write for ObservedWrite<'_> {
            fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
                self.0.fetch_add(bytes.len(), Ordering::Relaxed);
                Ok(bytes.len())
            }
            fn flush(&mut self) -> io::Result<()> {
                Ok(())
            }
        }
        let bytes = AtomicUsize::new(0);
        let failed = AtomicBool::new(false);
        let value = "x".repeat(2 * 1024 * 1024);
        let probe = || {
            if bytes.load(Ordering::Relaxed) != 0 && !failed.swap(true, Ordering::Relaxed) {
                return Err(Condition::Cancelled.into());
            }
            Ok(())
        };
        let fence = Fence::unthrottled(&probe);
        let error = encode_with_digest(ObservedWrite(&bytes), &value, None, Layout::Pretty, &fence)
            .unwrap_err();
        assert_eq!(condition(&error), Some(Condition::Cancelled));
        // The original one-shot failure must survive serde's I/O error wrapper.
        fence.poll()?;
        // At most one buffer accepts bytes after the first write is observable.
        assert!((1..=2 * CHECK_BYTES).contains(&bytes.load(Ordering::Relaxed)));
        Ok(())
    }

    #[test]
    fn cancelled_json_encoding_drops_staging_and_preserves_destination() -> Result<()> {
        use serde::ser::SerializeSeq;

        struct Interrupted<'a> {
            chunk: &'a str,
            cancelled: &'a AtomicBool,
        }
        impl Serialize for Interrupted<'_> {
            fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
                let mut sequence = serializer.serialize_seq(Some(2))?;
                sequence.serialize_element(self.chunk)?;
                self.cancelled.store(true, Ordering::Relaxed);
                sequence.serialize_element(self.chunk)?;
                sequence.end()
            }
        }

        let root = tempfile::tempdir()?;
        let path = root.path().join("manifest.json");
        std::fs::write(&path, "old")?;
        let cancelled = AtomicBool::new(false);
        let value = Interrupted {
            chunk: &"x".repeat(2 * CHECK_BYTES),
            cancelled: &cancelled,
        };
        let probe = || {
            if cancelled.load(Ordering::Relaxed) {
                return Err(Condition::Cancelled.into());
            }
            Ok(())
        };
        let error =
            write_json_pretty_fenced(&path, &value, None, &Fence::unthrottled(&probe)).unwrap_err();
        assert_eq!(condition(&error), Some(Condition::Cancelled));
        assert_eq!(std::fs::read(&path)?, b"old");
        assert_eq!(std::fs::read_dir(root.path())?.count(), 1);
        Ok(())
    }

    #[test]
    fn witnessed_publication_serializes_once_and_hashes_the_exact_file() -> Result<()> {
        struct Counted<'a>(&'a Cell<usize>, &'a str);
        impl Serialize for Counted<'_> {
            fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
                self.0.set(self.0.get() + 1);
                serializer.serialize_str(self.1)
            }
        }
        let root = tempfile::tempdir()?;
        let path = root.path().join("witnessed.json");
        let raw = "quoted\tα\n".repeat(CHECK_BYTES);
        let expected = serde_json::to_vec_pretty(&raw)?;
        let calls = Cell::new(0);
        let encoding = write_json_encoding_fenced(
            &path,
            &Counted(&calls, &raw),
            expected.len() as u64,
            Layout::Pretty,
            &crate::Fence::never(),
        )?;
        assert_eq!(calls.get(), 1);
        assert_eq!(std::fs::read(path)?, expected);
        assert_eq!(encoding.bytes, expected.len() as u64);
        assert_eq!(encoding.sha256, hex::encode(Sha256::digest(expected)));
        Ok(())
    }

    #[test]
    fn cancellation_after_sync_preserves_existing_hardlinks() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("manifest.json");
        let shared = root.path().join("shared.json");
        std::fs::write(&path, "old")?;
        std::fs::hard_link(&path, &shared)?;
        let written = AtomicBool::new(false);
        let probe = || {
            if written.load(Ordering::Relaxed) {
                return Err(Condition::Cancelled.into());
            }
            Ok(())
        };
        let result = publish_file(
            &path,
            |staged| {
                staged.write_all(b"new")?;
                written.store(true, Ordering::Relaxed);
                Ok(())
            },
            &Fence::with_interval(&probe, Duration::from_secs(3600)),
        );
        assert_eq!(condition(&result.unwrap_err()), Some(Condition::Cancelled));
        assert_eq!(std::fs::read(&path)?, b"old");
        assert_eq!(std::fs::read(&shared)?, b"old");
        assert_eq!(std::fs::read_dir(root.path())?.count(), 2);
        Ok(())
    }
}
