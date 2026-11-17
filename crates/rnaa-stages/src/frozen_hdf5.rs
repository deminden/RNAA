//! Authenticate consumed bytes before random-access HDF5 parsing. Callers admit
//! the anonymous private copy's disk lifetime, independently of parser memory.
use anyhow::Result;
use rnaa_core::ManifestArtifact;
use rnaa_runtime::metrics::{self, Counter};
use std::{
    fs::File,
    io::{Read, Seek, SeekFrom, Write},
};

pub(crate) fn freeze(input: &ManifestArtifact, check: &impl Fn() -> Result<()>) -> Result<File> {
    freeze_in(input, &std::env::temp_dir(), &|_| Ok(()), check)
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
