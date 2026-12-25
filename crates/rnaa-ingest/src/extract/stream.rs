//! All biological records are required; no spot/segment sampling or orphan loss.
use crate::fastq::valid_bases_and_quality;
use crate::joined::{JoinedMates, MateBlocks};
use anyhow::{Context, Result};
use rnaa_storage::{
    LibraryLayout,
    error::{Condition, tag},
};
use std::fmt::Write as _;

pub(super) struct Decoder {
    run: String,
    layout: LibraryLayout,
    paired: bool,
    total: u64,
    records: u64,
    max_line: usize,
    record: [Vec<u8>; 4],
    next_line: usize,
    header: String,
    segments: [Option<u64>; 2],
    /// Segments of archives with one read per spot.
    blocks: MateBlocks,
}
impl Decoder {
    pub fn new(run: &str, layout: LibraryLayout, total: u64, max_line: usize) -> Result<Self> {
        if total == 0 {
            return Err(Condition::InvalidInput.with_message("archive has no spots"));
        }
        if max_line == 0 {
            return Err(
                Condition::InvalidConfiguration.with_message("invalid archive line allowance")
            );
        }
        let paired = match layout {
            LibraryLayout::Single | LibraryLayout::PairedJoined => false,
            LibraryLayout::Paired => true,
            LibraryLayout::Unknown => {
                return Err(Condition::InvalidInput
                    .with_message("SRA extraction requires a declared single/paired layout"));
            }
        };
        total
            .checked_mul(if paired { 2 } else { 1 })
            .ok_or_else(|| {
                Condition::ResourceRefused.with_message("archive record count overflows")
            })?;
        Ok(Self {
            run: run.into(),
            layout,
            paired,
            total,
            records: 0,
            max_line,
            record: Default::default(),
            next_line: 0,
            header: String::new(),
            segments: [None, None],
            blocks: MateBlocks::default(),
        })
    }
    pub fn feed(
        &mut self,
        mut bytes: &[u8],
        write: &mut impl FnMut(usize, &[u8]) -> Result<()>,
    ) -> Result<()> {
        while !bytes.is_empty() {
            let n = memchr::memchr(b'\n', bytes).map_or(bytes.len(), |n| n + 1);
            let line = self
                .record
                .get_mut(self.next_line)
                .context("cannot resume an incomplete SRA output write")?;
            if line.len().checked_add(n).is_none_or(|n| n > self.max_line) {
                return Err(Condition::ResourceRefused
                    .with_message("xsra FASTQ line exceeds its byte allowance"));
            }
            line.extend_from_slice(&bytes[..n]);
            bytes = &bytes[n..];
            if line.last() != Some(&b'\n') {
                continue;
            }
            line.pop();
            if line.last() == Some(&b'\r') {
                line.pop();
            }
            self.next_line += 1;
            if self.next_line == self.record.len() {
                self.emit(write)?;
                self.record.iter_mut().for_each(Vec::clear);
                self.next_line = 0;
            }
        }
        Ok(())
    }
    fn emit(&mut self, write: &mut impl FnMut(usize, &[u8]) -> Result<()>) -> Result<()> {
        let [head, seq, plus, qual] = &self.record;
        if !valid_bases_and_quality(seq, qual) || seq.last() == Some(&b'\r') || plus != b"+" {
            return Err(Condition::InvalidInput.with_message(
                "xsra emitted malformed FASTQ or unsupported/missing Phred+33 qualities",
            ));
        }
        let (sid, rid) = read_ids(head).map_err(|error| tag(error, Condition::InvalidInput))?;
        let width = if self.paired { 2 } else { 1 };
        let expected = self.records / width + 1;
        let mut role = (self.records % width) as usize;
        if rid != expected || rid > self.total {
            return Err(Condition::InvalidInput.with_message(format_args!(
                "spots do not have the declared {} biological read(s) each, or are out of order: expected spot {expected}, got {rid}", width
            )));
        }
        let mut number = rid;
        if self.paired {
            if self.segments[role].is_some_and(|s| s != sid) {
                return Err(Condition::InvalidInput
                    .with_message("biological segment identity changes between SRA spots"));
            }
            self.segments[role] = Some(sid);
            if role == 1 && self.segments[0].is_some_and(|first| first >= sid) {
                return Err(Condition::InvalidInput
                    .with_message("paired SRA biological segments are ambiguous or reordered"));
            }
        } else {
            let place = self.blocks.push(Some(sid)).map_err(changing_segment)?;
            if self.layout == LibraryLayout::PairedJoined {
                (role, number) = place;
            }
        }
        self.header.clear();
        if self.paired {
            writeln!(self.header, "@{}.{number}/{}", self.run, role + 1)?;
        } else {
            writeln!(self.header, "@{}.{number}", self.run)?;
        }
        if self.header.len() > self.max_line {
            return Err(Condition::ResourceRefused
                .with_message("extracted FASTQ header exceeds its byte allowance"));
        }
        for bytes in [self.header.as_bytes(), seq, b"\n+\n", qual, b"\n"] {
            write(role, bytes)?;
        }
        self.records += 1;
        Ok(())
    }
    /// The number of reads, and the pattern of joined mates if they have it.
    pub fn finish(self) -> Result<(u64, Option<JoinedMates>)> {
        let expected = self.total * if self.paired { 2 } else { 1 };
        if self.next_line != 0 || !self.record[0].is_empty() || self.records != expected {
            return Err(Condition::InvalidInput.with_message(format_args!(
                "incomplete xsra output: expected {expected} biological reads, received {}",
                self.records
            )));
        }
        let joined = if self.layout == LibraryLayout::PairedJoined || self.blocks.switched() {
            Some(self.blocks.require()?)
        } else {
            None
        };
        Ok((self.records, joined))
    }
}

fn changing_segment(mismatch: crate::joined::Mismatch) -> anyhow::Error {
    anyhow::Error::from(mismatch).context("biological segment identity changes between SRA spots")
}

fn read_ids(head: &[u8]) -> Result<(u64, u64)> {
    let header = std::str::from_utf8(head).context("xsra header is not UTF-8")?;
    let (prefix, sid) = header.rsplit_once('.').context("xsra segment ID missing")?;
    let (prefix, rid) = prefix.rsplit_once('.').context("xsra spot ID missing")?;
    if prefix != "@archive" {
        anyhow::bail!("unexpected xsra header format");
    }
    Ok((
        sid.parse().context("invalid xsra segment ID")?,
        rid.parse().context("invalid xsra spot ID")?,
    ))
}

#[cfg(test)]
#[test]
fn rewritten_header_must_fit_the_output_line_limit() -> Result<()> {
    let mut decoder = Decoder::new(&"R".repeat(24), LibraryLayout::Single, 1, 16)?;
    let error = decoder
        .feed(b"@archive.1.0\nACGT\n+\nIIII\n", &mut |_, _| {
            anyhow::bail!("wrote an overlong record")
        })
        .unwrap_err();
    assert_eq!(
        rnaa_storage::error::condition(&error),
        Some(Condition::ResourceRefused)
    );
    Ok(())
}
