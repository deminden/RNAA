//! Stream bounded JSON through cooperative cancellation checkpoints.
use crate::{
    Fence,
    encoding::{WritePolicy, encode_fenced},
};
use anyhow::{Context, Result};
use serde::{Serialize, de::DeserializeOwned};
use std::io::{self, BufReader, Read, Write};

pub enum Layout {
    Compact,
    Pretty,
}

/// Buffer stream reads and preserve typed I/O errors from the source reader.
pub fn decode<T: DeserializeOwned>(input: impl Read) -> Result<T> {
    serde_json::from_reader(BufReader::with_capacity(64 * 1024, input)).map_err(|error| {
        if error.is_io() {
            io::Error::from(error).into()
        } else {
            error.into()
        }
    })
}

/// Serialize under a byte cap and return the original probe error if encoding stops.
pub fn encode_checked<T: Serialize + ?Sized, W: Write>(
    inner: W,
    value: &T,
    maximum: Option<u64>,
    layout: Layout,
    fence: &Fence<'_>,
) -> Result<W> {
    encode_fenced(
        inner,
        (
            maximum.unwrap_or(u64::MAX),
            "JSON exceeds its admitted encoded-byte limit",
        ),
        WritePolicy::Streaming,
        fence,
        |writer| {
            match layout {
                Layout::Compact => serde_json::to_writer(&mut *writer, value),
                Layout::Pretty => serde_json::to_writer_pretty(&mut *writer, value),
            }
            .context("failed to serialize JSON")?;
            Ok(writer.flush()?)
        },
    )
}

/// Measure metadata without allocating its encoded representation.
pub fn json_size_checked<T: Serialize + ?Sized>(value: &T, fence: &Fence<'_>) -> Result<u64> {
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
    Ok(encode_checked(Counter(0), value, None, Layout::Compact, fence)?.0)
}
