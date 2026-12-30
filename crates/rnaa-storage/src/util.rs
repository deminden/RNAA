use std::fs::File;
use std::io::{self, Write};
use std::path::Path;
use std::time::{SystemTime, UNIX_EPOCH};

pub use crate::manifest::{Md5, Sha256, file_checksum};
use anyhow::{Context, Result};
use chrono::Utc;
pub use rnaa_analysis::selection::normalize_feature_id;
use rnaa_runtime::Fence;
pub use rnaa_runtime::json::json_size_checked;
pub use rnaa_runtime::sanitize_basename;
use rnaa_runtime::sha256::Digest;
use serde::Serialize;
use walkdir::WalkDir;
mod json;
pub use json::{
    json_compact_encoding_checked, json_pretty_encoding_checked, serialize_json_checked,
    write_json_encoding_fenced, write_json_pretty_fenced,
};
pub use rnaa_runtime::encoding::{BudgetedOutput, OutputBudget};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ByteDigest {
    pub bytes: u64,
    pub sha256: String,
}

/// Hash and count the bytes accepted by the underlying writer.
pub struct HashingWriter<W> {
    inner: W,
    bytes: u64,
    hash: Sha256,
}

impl<W: Write> HashingWriter<W> {
    pub fn new(inner: W) -> Self {
        Self {
            inner,
            bytes: 0,
            hash: Sha256::new(),
        }
    }

    pub fn finish(self) -> (W, ByteDigest) {
        (
            self.inner,
            ByteDigest {
                bytes: self.bytes,
                sha256: hex::encode(self.hash.finalize()),
            },
        )
    }
}

impl<W: Write> Write for HashingWriter<W> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        let written = self.inner.write(bytes)?;
        self.bytes = self
            .bytes
            .checked_add(written as u64)
            .ok_or_else(|| io::Error::other("encoded size overflow"))?;
        self.hash.update(&bytes[..written]);
        Ok(written)
    }

    fn flush(&mut self) -> io::Result<()> {
        self.inner.flush()
    }
}

/// The name of this computer.
pub(crate) fn host_name() -> String {
    let mut name = [0_u8; 256];
    #[cfg(unix)]
    // SAFETY: the buffer is writable for the length given, and stays terminated.
    unsafe {
        libc::gethostname(name.as_mut_ptr().cast(), name.len() - 1);
    }
    let length = name.iter().position(|byte| *byte == 0).unwrap_or(0);
    String::from_utf8_lossy(&name[..length]).into_owned()
}

/// The names for a message: all of them, or the first and how many more there are.
pub fn some_of(names: &[&str]) -> String {
    const SHOWN: usize = 10;
    let shown = names[..names.len().min(SHOWN)].join(", ");
    match names.len().saturating_sub(SHOWN) {
        0 => shown,
        more => format!("{shown} and {more} more"),
    }
}

pub fn now_rfc3339() -> String {
    Utc::now().to_rfc3339()
}

pub(crate) fn now_ms() -> Result<i64> {
    Ok(SystemTime::now()
        .duration_since(UNIX_EPOCH)?
        .as_millis()
        .try_into()?)
}

pub(crate) fn trash_deadline_ms(now: i64, days: u64) -> Result<i64> {
    i64::try_from(i128::from(now) + i128::from(days) * 86_400_000)
        .context("trash retention does not fit a purge deadline")
}

pub fn sha256_hex(bytes: impl AsRef<[u8]>) -> String {
    hex::encode(Sha256::digest(bytes))
}

pub fn write_json_pretty<T: Serialize>(path: &Path, value: &T) -> Result<()> {
    write_json_pretty_fenced(path, value, None, &Fence::never())
}

pub fn file_size(path: &Path) -> Result<u64> {
    Ok(std::fs::metadata(path)
        .with_context(|| format!("failed to stat {}", path.display()))?
        .len())
}

pub fn dir_size(path: &Path) -> u64 {
    WalkDir::new(path)
        .into_iter()
        .filter_map(Result::ok)
        .filter_map(|entry| entry.metadata().ok())
        .filter(|meta| meta.is_file())
        .map(|meta| meta.len())
        .sum()
}

pub fn parse_size_bytes(raw: &str) -> Result<u64> {
    let value = raw.trim();
    if value.is_empty() {
        anyhow::bail!("size string is empty");
    }

    let split_idx = value
        .find(|ch: char| !ch.is_ascii_digit() && ch != '.')
        .unwrap_or(value.len());
    let number = value[..split_idx].trim();
    let suffix = value[split_idx..].trim().to_ascii_lowercase();
    let scalar = number
        .parse::<f64>()
        .with_context(|| format!("invalid size value '{}'", value))?;
    if !scalar.is_finite() || scalar < 0.0 {
        anyhow::bail!("invalid size value '{}'", value);
    }

    let multiplier = match suffix.as_str() {
        "" | "b" => 1_f64,
        "k" | "kb" => 1_000_f64,
        "m" | "mb" => 1_000_000_f64,
        "g" | "gb" => 1_000_000_000_f64,
        "t" | "tb" => 1_000_000_000_000_f64,
        "kib" => 1024_f64,
        "mib" => 1024_f64 * 1024_f64,
        "gib" => 1024_f64 * 1024_f64 * 1024_f64,
        "tib" => 1024_f64 * 1024_f64 * 1024_f64 * 1024_f64,
        _ => anyhow::bail!("unsupported size suffix '{}'", suffix),
    };
    let bytes = scalar * multiplier;
    if bytes > u64::MAX as f64 {
        anyhow::bail!("size '{}' exceeds supported range", value);
    }
    Ok(bytes.round() as u64)
}

pub fn normalize_url(url: &str) -> String {
    if url.starts_with("http://") || url.starts_with("https://") {
        url.to_string()
    } else if url.starts_with("ftp://") {
        url.replacen("ftp://", "https://", 1)
    } else {
        format!("https://{}", url.trim_start_matches('/'))
    }
}

/// Write a replacement on a fresh inode and publish it only after success.
/// Existing hardlinks continue to reference the previous immutable contents.
/// Check cancellation before staging and immediately before atomic replacement.
/// A power loss leaves the old or the new contents. Sealing a generation makes
/// its files durable, so publishing each of them only orders its writes.
pub fn publish_file<T>(
    path: &Path,
    writer: impl FnOnce(&mut tempfile::NamedTempFile) -> Result<T>,
    fence: &Fence<'_>,
) -> Result<T> {
    fence.check_now()?;
    let parent = path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let mut staged = tempfile::NamedTempFile::new_in(parent)
        .with_context(|| format!("failed to stage {}", path.display()))?;
    let output = writer(&mut staged)?;
    crate::filesystem::sync_ordered(staged.as_file())?;
    fence.check_now()?;
    staged
        .persist(path)
        .with_context(|| format!("failed to publish {}", path.display()))?;
    #[cfg(unix)]
    crate::filesystem::sync_ordered(&File::open(parent)?)?;
    Ok(output)
}

#[cfg(test)]
mod publication_tests {
    use super::*;

    #[test]
    fn replacement_preserves_preexisting_shared_hardlinks() -> Result<()> {
        let temp = tempfile::TempDir::new()?;
        let output = temp.path().join("output");
        let shared = temp.path().join("shared");
        std::fs::write(&output, b"original")?;
        std::fs::hard_link(&output, &shared)?;
        publish_file(
            &output,
            |staged| Ok(staged.write_all(b"replacement")?),
            &Fence::never(),
        )?;
        assert_eq!(std::fs::read(shared)?, b"original");
        assert_eq!(std::fs::read(output)?, b"replacement");
        Ok(())
    }

    #[test]
    fn unsuccessful_writer_keeps_previous_generation() -> Result<()> {
        let temp = tempfile::TempDir::new()?;
        let output = temp.path().join("output");
        std::fs::write(&output, b"original")?;
        assert!(
            publish_file::<()>(
                &output,
                |staged| {
                    staged.write_all(b"partial")?;
                    anyhow::bail!("interrupted")
                },
                &Fence::never(),
            )
            .is_err()
        );
        assert_eq!(std::fs::read(output)?, b"original");
        assert_eq!(std::fs::read_dir(temp.path())?.count(), 1);
        Ok(())
    }

    #[test]
    fn identifiers_preserve_nonversion_suffixes() {
        assert_eq!(normalize_feature_id("ENST1.2|GENE|label|"), "ENST1");
        assert_eq!(normalize_feature_id("ENST1.2_PAR_Y"), "ENST1_PAR_Y");
        assert_eq!(normalize_feature_id("custom.isoform"), "custom.isoform");
    }
}
