use anyhow::{Context, Result, bail};
use rnaa_storage::Fence;
use std::{
    fs::File,
    io::{BufRead, BufReader, Read, Seek, SeekFrom},
    path::Path,
};

/// Fixed-buffer reader with nested section bounds. Serialized counts never size
/// an allocation; a count must first fit its enclosing physical byte range.
pub(super) struct Reader<'a> {
    input: BufReader<File>,
    pub pos: u64,
    pub end: u64,
    fence: &'a Fence<'a>,
}
impl<'a> Reader<'a> {
    pub fn open(path: &Path, fence: &'a Fence<'a>) -> Result<Self> {
        fence.poll()?;
        let file = File::open(path)?;
        let metadata = file.metadata()?;
        if !metadata.is_file() {
            bail!("index preflight requires a regular file");
        }
        Ok(Self {
            input: BufReader::with_capacity(64 * 1024, file),
            pos: 0,
            end: metadata.len(),
            fence,
        })
    }
    pub fn fits(&self, count: u64, width: u64) -> Result<u64> {
        let bytes = count
            .checked_mul(width)
            .context("index preflight count overflows")?;
        if bytes > self.end.saturating_sub(self.pos) {
            bail!(
                "index preflight count exceeds its section at byte {}",
                self.pos
            );
        }
        Ok(bytes)
    }
    pub fn skip(&mut self, bytes: u64) -> Result<()> {
        self.fits(bytes, 1)?;
        self.seek(self.pos + bytes)
    }
    pub fn seek(&mut self, position: u64) -> Result<()> {
        if position > self.end {
            bail!("index preflight seek exceeds its section");
        }
        if let Ok(offset) = i64::try_from(i128::from(position) - i128::from(self.pos)) {
            self.input.seek_relative(offset)?;
        } else {
            self.input.seek(SeekFrom::Start(position))?;
        }
        self.pos = position;
        self.fence.check()
    }
    pub fn bytes<const N: usize>(&mut self) -> Result<[u8; N]> {
        self.fits(N as u64, 1)?;
        let mut bytes = [0; N];
        self.input.read_exact(&mut bytes)?;
        self.pos += N as u64;
        self.fence.check()?;
        Ok(bytes)
    }
    pub fn u8(&mut self) -> Result<u8> {
        Ok(self.bytes::<1>()?[0])
    }
    pub fn u16(&mut self) -> Result<u16> {
        Ok(u16::from_le_bytes(self.bytes()?))
    }
    pub fn u32(&mut self) -> Result<u32> {
        Ok(u32::from_le_bytes(self.bytes()?))
    }
    pub fn u64(&mut self) -> Result<u64> {
        Ok(u64::from_le_bytes(self.bytes()?))
    }
    pub fn read_into(&mut self, bytes: u64, output: &mut Vec<u8>) -> Result<()> {
        self.fits(bytes, 1)?;
        output.resize(usize::try_from(bytes)?, 0);
        for chunk in output.chunks_mut(64 * 1024) {
            self.fence.check()?;
            self.input.read_exact(chunk)?;
            self.pos += chunk.len() as u64;
        }
        Ok(())
    }
    pub fn contains(&mut self, bytes: u64, needle: &[u8]) -> Result<bool> {
        self.fits(bytes, 1)?;
        let end = self.pos + bytes;
        let mut matched = 0;
        while self.pos < end {
            self.fence.check()?;
            let available = self.input.fill_buf()?;
            if available.is_empty() {
                bail!("index preflight ended while reading a transcript name");
            }
            let count = (end - self.pos).min(available.len() as u64) as usize;
            if available[..count].iter().any(|&byte| {
                matched = if byte == needle[matched] {
                    matched + 1
                } else {
                    usize::from(byte == needle[0])
                };
                matched == needle.len()
            }) {
                self.seek(end)?;
                return Ok(true);
            }
            self.input.consume(count);
            self.pos += count as u64;
        }
        Ok(false)
    }
    pub fn section<T>(
        &mut self,
        bytes: u64,
        work: impl FnOnce(&mut Self) -> Result<T>,
    ) -> Result<T> {
        self.fits(bytes, 1)?;
        let parent = self.end;
        self.end = self.pos + bytes;
        let result = work(self);
        let end = self.end;
        self.end = parent;
        let result = result?;
        self.seek(end)?;
        Ok(result)
    }
}

pub(super) fn add(total: &mut u64, value: u64) -> Result<()> {
    *total = total
        .checked_add(value)
        .context("index preflight decoded count overflows")?;
    Ok(())
}
