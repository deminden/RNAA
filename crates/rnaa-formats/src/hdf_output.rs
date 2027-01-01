use anyhow::{Context, Result};
use hdf5_pure::{DeflateLevel, FileBuilder};
use rnaa_runtime::{
    Fence,
    encoding::{WritePolicy, encode_fenced},
};
use std::io::Write;

pub(crate) const BYTE_WINDOW: usize = 64 * 1024;
/// Text that is decompressed at a time.
pub(crate) const STRING_CHUNK: u64 = 256 * 1024;

/// How the text of a string array is stored.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Packing {
    /// For arrays of which single strings are read.
    None,
    /// For arrays that are read from the beginning to the end.
    Deflate,
}

pub(crate) fn encode_strings<'a>(
    strings: impl Iterator<Item = Result<&'a str>>,
    fence: &Fence<'_>,
) -> Result<(Vec<u64>, Vec<u8>)> {
    let mut offsets = Vec::with_capacity(
        strings
            .size_hint()
            .0
            .checked_add(1)
            .context("HDF5 string count overflow")?,
    );
    let mut bytes = Vec::new();
    offsets.push(0);
    for string in strings {
        fence.check()?;
        let string = string?;
        for part in string.as_bytes().chunks(BYTE_WINDOW) {
            if string.len() >= BYTE_WINDOW {
                fence.poll()?;
            }
            bytes.extend_from_slice(part);
        }
        offsets.push(bytes.len().try_into()?);
    }
    Ok((offsets, bytes))
}

pub(crate) fn add_strings<'a>(
    file: &mut FileBuilder,
    name: &str,
    packing: Packing,
    strings: impl Iterator<Item = Result<&'a str>>,
    fence: &Fence<'_>,
) -> Result<u64> {
    let (offsets, bytes) = encode_strings(strings, fence)?;
    let size = (offsets.len() as u64)
        .checked_mul(8)
        .and_then(|n| n.checked_add(bytes.len() as u64))
        .context("HDF5 string size overflow")?;
    file.create_dataset(&format!("{name}_offsets"))
        .with_data::<u64>(&offsets);
    let data = file.create_dataset(&format!("{name}_bytes"));
    data.with_data::<u8>(&bytes);
    if packing == Packing::Deflate && !bytes.is_empty() {
        data.with_chunks(&[STRING_CHUNK.min(bytes.len() as u64)])
            .with_deflate(DeflateLevel::One);
    }
    Ok(size)
}

pub(crate) fn finish(
    file: FileBuilder,
    output: impl Write,
    limit: Option<(u64, &'static str)>,
    fence: &Fence<'_>,
) -> Result<()> {
    fence.poll()?;
    encode_fenced(
        output,
        limit.unwrap_or((u64::MAX, "HDF5 output size overflow")),
        WritePolicy::WholeRequest,
        fence,
        |sink| {
            file.finish_to(sink)?;
            Ok(())
        },
    )?;
    fence.poll()
}
