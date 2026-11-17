//! Authenticate consumed bytes before random-access HDF5 parsing. Callers admit
//! the anonymous private copy's disk lifetime, independently of parser memory.
use anyhow::Result;
use rnaa_core::ManifestArtifact;
use rnaa_runtime::metrics::{self, Counter};
use std::{
    fs::File,
    io::{Read, Seek, SeekFrom, Write},
};

/// Open an authenticated input for reading in place.
///
/// The descriptor is opened first; the witness is then confirmed (from the
/// digest cache when the file is unchanged, otherwise by hashing it) and the
/// path must still name the opened inode. HDF5 readers built on the returned
/// file re-check its identity after every read (`rnaa-formats` pins it), so a
/// later in-place change fails instead of yielding mixed content. Callers that
/// read sequentially must use `ManifestArtifact::reader_checked` instead.
pub(crate) fn freeze(input: &ManifestArtifact, check: &impl Fn() -> Result<()>) -> Result<File> {
    check()?;
    let file = File::open(&input.path)?;
    let opened = file.metadata()?;
    if !opened.is_file() || opened.len() != input.bytes {
        anyhow::bail!("artifact changed before reading: {}", input.path);
    }
    if !input.matches_file_checked(check)? {
        anyhow::bail!("artifact differs from its witness: {}", input.path);
    }
    let named = std::fs::metadata(&input.path)?;
    if !same_file(&opened, &named) || !same_file(&opened, &file.metadata()?) {
        anyhow::bail!("artifact changed before reading: {}", input.path);
    }
    Ok(file)
}

#[cfg(unix)]
fn same_file(left: &std::fs::Metadata, right: &std::fs::Metadata) -> bool {
    use std::os::unix::fs::MetadataExt;
    left.dev() == right.dev()
        && left.ino() == right.ino()
        && left.len() == right.len()
        && (left.mtime(), left.mtime_nsec()) == (right.mtime(), right.mtime_nsec())
        && (left.ctime(), left.ctime_nsec()) == (right.ctime(), right.ctime_nsec())
}

#[cfg(not(unix))]
fn same_file(left: &std::fs::Metadata, right: &std::fs::Metadata) -> bool {
    left.len() == right.len() && left.modified().ok() == right.modified().ok()
}

pub(crate) fn freeze_in(
    input: &ManifestArtifact,
    directory: &std::path::Path,
    created: &impl Fn(&File) -> Result<()>,
    check: &impl Fn() -> Result<()>,
) -> Result<File> {
    let mut output = tempfile::tempfile_in(directory)?;
    // Validate the admitted destination using the file actually created before
    // writing its first payload byte, including across mount changes.
    created(&output)?;
    let mut reader = input.reader_checked(check)?;
    let mut buffer = [0_u8; 64 * 1024];
    loop {
        check()?;
        let n = reader.read(&mut buffer)?;
        if n == 0 {
            break;
        }
        output.write_all(&buffer[..n])?;
        metrics::add(Counter::PrivateCopyBytes, n as u64);
        metrics::add(Counter::TempBytesWritten, n as u64);
    }
    reader.finish()?;
    check()?;
    output.seek(SeekFrom::Start(0))?;
    Ok(output)
}
