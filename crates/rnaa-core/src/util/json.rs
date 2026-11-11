//! Stream JSON with cooperative cancellation and optional encoded-byte limits.
use super::publish_file_checked;
use anyhow::{Context, Result};
use serde::Serialize;
use std::{
    fs::File,
    io::{self, BufWriter, Write},
    path::Path,
};

const CHECK_BYTES: usize = 64 * 1024;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct JsonEncoding {
    pub bytes: u64,
    pub sha256: String,
}

/// Count and fingerprint the exact pretty encoding with fixed working buffers.
pub fn json_pretty_encoding_checked<T: Serialize + ?Sized>(
    value: &T,
    check: &impl Fn() -> Result<()>,
) -> Result<JsonEncoding> {
    use sha2::{Digest, Sha256};
    struct Output {
        bytes: u64,
        hash: Sha256,
    }
    impl Write for Output {
        fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
            self.bytes = self
                .bytes
                .checked_add(bytes.len() as u64)
                .ok_or_else(|| io::Error::other("JSON size overflow"))?;
            self.hash.update(bytes);
            Ok(bytes.len())
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }
    let mut writer = CheckedWriter::new(
        Output {
            bytes: 0,
            hash: Sha256::new(),
        },
        None,
        check,
    );
    serde_json::to_writer_pretty(&mut writer, value)?;
    writer.flush()?;
    Ok(JsonEncoding {
        bytes: writer.inner.bytes,
        sha256: hex::encode(writer.inner.hash.finalize()),
    })
}

struct CheckedWriter<'a, W, F> {
    inner: W,
    check: &'a F,
    remaining: Option<u64>,
    unchecked: usize,
}
impl<'a, W, F: Fn() -> Result<()>> CheckedWriter<'a, W, F> {
    fn new(inner: W, maximum: Option<u64>, check: &'a F) -> Self {
        Self {
            inner,
            check,
            remaining: maximum,
            unchecked: CHECK_BYTES,
        }
    }
    fn checkpoint(&self) -> io::Result<()> {
        (self.check)().map_err(|error| io::Error::other(format!("{error:#}")))
    }
}
impl<W: Write, F: Fn() -> Result<()>> Write for CheckedWriter<'_, W, F> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        if bytes.is_empty() {
            return Ok(0);
        }
        if self.unchecked == CHECK_BYTES {
            self.checkpoint()?;
            self.unchecked = 0;
        }
        let mut count = bytes.len().min(CHECK_BYTES - self.unchecked);
        if let Some(remaining) = self.remaining {
            count = count.min(remaining.min(usize::MAX as u64) as usize);
            if count == 0 {
                return Err(io::Error::other(
                    "JSON exceeds its admitted encoded-byte limit",
                ));
            }
        }
        let written = self.inner.write(&bytes[..count])?;
        self.unchecked += written;
        if let Some(remaining) = &mut self.remaining {
            *remaining -= written as u64;
        }
        Ok(written)
    }
    fn flush(&mut self) -> io::Result<()> {
        self.checkpoint()?;
        self.inner.flush()
    }
}

/// Preserve the previous file (and remove staging) on cancellation, serialization
/// failure or a byte-limit error before the atomic replacement.
pub fn write_json_pretty_checked<T: Serialize + ?Sized>(
    path: &Path,
    value: &T,
    maximum: Option<u64>,
    check: &impl Fn() -> Result<()>,
) -> Result<()> {
    publish_file_checked(
        path,
        |staged| {
            let mut writer = CheckedWriter::new(
                BufWriter::with_capacity(CHECK_BYTES, File::create(staged)?),
                maximum,
                check,
            );
            serde_json::to_writer_pretty(&mut writer, value).context("failed to serialize JSON")?;
            writer.flush()?;
            Ok(())
        },
        check,
    )
}

/// Catalog JSON still needs a contiguous string for SQLite. Limit and check its
/// encoding incrementally rather than constructing an unchecked temporary value.
pub fn serialize_json_checked<T: Serialize + ?Sized>(
    value: &T,
    maximum: Option<u64>,
    check: &impl Fn() -> Result<()>,
) -> Result<String> {
    check()?;
    let mut writer = CheckedWriter::new(Vec::new(), maximum, check);
    serde_json::to_writer(&mut writer, value).context("failed to serialize catalog JSON")?;
    writer.flush()?;
    Ok(String::from_utf8(writer.inner)?)
}

/// Measure metadata without allocating its encoded representation.
pub fn json_size_checked<T: Serialize + ?Sized>(
    value: &T,
    check: &impl Fn() -> Result<()>,
) -> Result<u64> {
    struct Counter(u64);
    impl Write for Counter {
        fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
            self.0 = self
                .0
                .checked_add(bytes.len() as u64)
                .ok_or_else(|| io::Error::other("JSON size overflow"))?;
            Ok(bytes.len())
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }
    let mut writer = CheckedWriter::new(Counter(0), None, check);
    serde_json::to_writer(&mut writer, value)?;
    writer.flush()?;
    Ok(writer.inner.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::cell::Cell;

    #[test]
    fn byte_limit_preserves_the_old_file_and_accepts_exact_encoding_size() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("manifest.json");
        let value = serde_json::json!({"escaped":"\t\n\"\\α","array":[1,2,3]});
        let expected = serde_json::to_vec_pretty(&value)?;
        let encoding = json_pretty_encoding_checked(&value, &|| Ok(()))?;
        assert_eq!(encoding.bytes, expected.len() as u64);
        use sha2::{Digest, Sha256};
        assert_eq!(encoding.sha256, hex::encode(Sha256::digest(&expected)));
        std::fs::write(&path, "old")?;
        let error =
            write_json_pretty_checked(&path, &value, Some(expected.len() as u64 - 1), &|| Ok(()))
                .unwrap_err();
        assert!(format!("{error:#}").contains("encoded-byte limit"));
        assert_eq!(std::fs::read(&path)?, b"old");
        assert_eq!(std::fs::read_dir(root.path())?.count(), 1);
        write_json_pretty_checked(&path, &value, Some(expected.len() as u64), &|| Ok(()))?;
        assert_eq!(std::fs::read(&path)?, expected);
        let compact = serde_json::to_string(&value)?;
        assert_eq!(json_size_checked(&value, &|| Ok(()))?, compact.len() as u64);
        assert_eq!(
            serialize_json_checked(&value, Some(compact.len() as u64), &|| Ok(()))?,
            compact
        );
        assert!(
            serialize_json_checked(&value, Some(compact.len() as u64 - 1), &|| Ok(())).is_err()
        );
        Ok(())
    }

    #[test]
    fn a_single_large_string_can_be_cancelled_mid_encoding() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("manifest.json");
        std::fs::write(&path, "old")?;
        let value = "x".repeat(2 * 1024 * 1024);
        for operation in ["file", "catalog", "fingerprint"] {
            let calls = Cell::new(0);
            let check = || {
                calls.set(calls.get() + 1);
                if calls.get() == 4 {
                    anyhow::bail!("cancelled during JSON encoding");
                }
                Ok(())
            };
            let result = match operation {
                "file" => write_json_pretty_checked(&path, &value, None, &check),
                "catalog" => serialize_json_checked(&value, None, &check).map(|_| ()),
                _ => json_pretty_encoding_checked(&value, &check).map(|_| ()),
            };
            assert!(
                format!("{:#}", result.unwrap_err()).contains("cancelled during JSON encoding")
            );
            assert_eq!(calls.get(), 4);
            assert_eq!(std::fs::read(&path)?, b"old");
            assert_eq!(std::fs::read_dir(root.path())?.count(), 1);
        }
        Ok(())
    }

    #[test]
    fn cancellation_after_sync_preserves_existing_hardlinks() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("manifest.json");
        let shared = root.path().join("shared.json");
        std::fs::write(&path, "old")?;
        std::fs::hard_link(&path, &shared)?;
        let written = Cell::new(false);
        let result = publish_file_checked(
            &path,
            |staged| {
                std::fs::write(staged, "new")?;
                written.set(true);
                Ok(())
            },
            &|| {
                if written.get() {
                    anyhow::bail!("cancelled before replacement");
                }
                Ok(())
            },
        );
        assert!(format!("{:#}", result.unwrap_err()).contains("cancelled before replacement"));
        assert_eq!(std::fs::read(&path)?, b"old");
        assert_eq!(std::fs::read(&shared)?, b"old");
        assert_eq!(std::fs::read_dir(root.path())?.count(), 2);
        Ok(())
    }
}
