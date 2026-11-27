use anyhow::{Context, Result};
use hdf5_pure::FileBuilder;
use rnaa_runtime::{
    Fence,
    encoding::{WritePolicy, encode_fenced},
};
use std::io::Write;

pub(crate) const BYTE_WINDOW: usize = 64 * 1024;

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
    strings: impl Iterator<Item = Result<&'a str>>,
    fence: &Fence<'_>,
) -> Result<u64> {
    let (offsets, bytes) = encode_strings(strings, fence)?;
    let size = (offsets.len() as u64)
        .checked_mul(8)
        .and_then(|n| n.checked_add(bytes.len() as u64))
        .context("HDF5 string size overflow")?;
    file.create_dataset(&format!("{name}_offsets"))
        .with_u64_data(&offsets);
    file.create_dataset(&format!("{name}_bytes"))
        .with_u8_data(&bytes);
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
