use anyhow::Result;
use rnaa_runtime::Fence;
use std::io::{BufRead, ErrorKind};

/// Poll during long lines without a clock lookup for every short FASTQ line.
pub(crate) fn read_line(
    reader: &mut dyn BufRead,
    remaining: u64,
    line: &mut Vec<u8>,
    fence: &Fence<'_>,
) -> Result<usize> {
    read_line_admitted(reader, remaining, line, fence, |_| Ok(()))
}

pub(crate) fn read_line_admitted(
    reader: &mut dyn BufRead,
    remaining: u64,
    line: &mut Vec<u8>,
    fence: &Fence<'_>,
    mut admit: impl FnMut(usize) -> Result<()>,
) -> Result<usize> {
    visit_line(reader, remaining, fence, |chunk, _| {
        admit(line.len() + chunk.len())?;
        line.extend_from_slice(chunk);
        Ok(())
    })?;
    Ok(line.len())
}

pub(crate) fn visit_line(
    reader: &mut dyn BufRead,
    mut remaining: u64,
    fence: &Fence<'_>,
    mut visit: impl FnMut(&[u8], usize) -> Result<()>,
) -> Result<usize> {
    const POLL_BYTES: u64 = 64 * 1024;
    let mut until_poll = POLL_BYTES;
    let mut read = 0;
    while remaining != 0 {
        let bytes = match reader.fill_buf() {
            Err(error) if error.kind() == ErrorKind::Interrupted => continue,
            result => result?,
        };
        let span = bytes.len().min(remaining.min(until_poll) as usize);
        if span == 0 {
            break;
        }
        let end = memchr::memchr(b'\n', &bytes[..span]);
        let count = end.map_or(span, |index| index + 1);
        read += count;
        visit(&bytes[..count], read)?;
        reader.consume(count);
        if end.is_some() {
            break;
        }
        remaining -= count as u64;
        until_poll -= count as u64;
        if until_poll == 0 && remaining != 0 {
            fence.poll()?;
            until_poll = POLL_BYTES;
        }
    }
    Ok(read)
}
