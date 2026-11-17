//! Enforce the decoded shape before the engine allocates sequence batches.
use crate::fastq::FastqSummary;
use anyhow::Result;
use std::{
    io::{BufRead, Read},
    path::Path,
};

/// Position within the decoded stream, advanced as bytes are consumed.
#[derive(Clone, Copy, Default)]
struct Position {
    bytes: u64,
    records: u64,
    record_bytes: u64,
    line: usize,
    line_bytes: usize,
}

/// The preflight promise for one mate.
#[derive(Clone, Copy)]
struct Limits {
    maximum_bytes: u64,
    maximum_records: u64,
    maximum_record: u64,
    maximum_line: usize,
    maximum_sequence: usize,
    minimum_sequence: usize,
}

struct Bounded<R> {
    inner: R,
    limits: Limits,
    position: Position,
    /// Length of the slice last returned by `fill_buf` and the position after it.
    scanned: Option<(usize, Position)>,
}
pub(super) fn open(
    path: &Path,
    summary: &FastqSummary,
    mate: usize,
) -> Result<impl kallistors::io::ReadSource + kallistors::io::PackedSeqBatchSource + Send> {
    let input = crate::fastq::open_reader(path)?;
    Ok(kallistors::io::FastqReader::new(Bounded {
        inner: input,
        limits: Limits {
            maximum_bytes: if mate == 0 {
                summary.r1_normalized_bytes
            } else {
                summary.r2_normalized_bytes
            },
            maximum_records: summary.fragments,
            maximum_record: summary.max_record_bytes.saturating_add(4),
            maximum_line: summary.max_line_bytes.saturating_add(1),
            maximum_sequence: summary.max_sequence_bytes,
            minimum_sequence: summary.min_sequence_bytes,
        },
        position: Position::default(),
        scanned: None,
    }))
}
impl<R: BufRead> Read for Bounded<R> {
    fn read(&mut self, out: &mut [u8]) -> std::io::Result<usize> {
        if out.is_empty() {
            return Ok(0);
        }
        let input = self.fill_buf()?;
        let n = out.len().min(input.len());
        out[..n].copy_from_slice(&input[..n]);
        self.consume(n);
        Ok(n)
    }
}

impl Limits {
    /// Accept the rest of the current record from `input`, line by line, as
    /// far as it keeps the preflight promise.
    /// Returns the accepted length, the position after it, and the reason the
    /// next byte would break the promise (if one does).
    fn scan(&self, from: Position, input: &[u8]) -> (usize, Position, Option<&'static str>) {
        let mut at = from;
        let mut i = 0;
        while i < input.len() {
            let newline = memchr::memchr(b'\n', &input[i..]).map(|offset| i + offset);
            let run = newline.unwrap_or(input.len()) - i;
            // The first byte of this line run that breaks a limit, checked in
            // the same order the per-byte implementation used.
            let records_left = if at.records >= self.maximum_records {
                0
            } else {
                u64::MAX
            };
            let mut limits = [
                ("decoded bytes", self.maximum_bytes.saturating_sub(at.bytes)),
                ("record count", records_left),
                (
                    "record bytes",
                    self.maximum_record.saturating_sub(at.record_bytes),
                ),
                (
                    "line bytes",
                    self.maximum_line.saturating_sub(at.line_bytes) as u64,
                ),
                ("sequence length", u64::MAX),
            ];
            if at.line == 1 {
                limits[4].1 = self.maximum_sequence.saturating_sub(at.line_bytes) as u64;
            }
            let (reason, allowed) =
                limits.iter().fold(
                    ("", u64::MAX),
                    |best, item| if item.1 < best.1 { *item } else { best },
                );
            if allowed < run as u64 {
                let accepted = allowed as usize;
                at.bytes += allowed;
                at.record_bytes += allowed;
                at.line_bytes += accepted;
                return (i + accepted, at, Some(reason));
            }
            at.bytes += run as u64;
            at.record_bytes += run as u64;
            at.line_bytes += run;
            i += run;
            if newline.is_none() {
                break;
            }
            // The newline itself.
            let reason = if at.bytes >= self.maximum_bytes {
                Some("decoded bytes")
            } else if at.records >= self.maximum_records {
                Some("record count")
            } else if at.record_bytes >= self.maximum_record {
                Some("record bytes")
            } else if at.line_bytes >= self.maximum_line {
                Some("line bytes")
            } else if at.line == 1 && at.line_bytes < self.minimum_sequence {
                Some("minimum sequence length")
            } else {
                None
            };
            if reason.is_some() {
                return (i, at, reason);
            }
            at.bytes += 1;
            at.record_bytes += 1;
            at.line += 1;
            at.line_bytes = 0;
            i += 1;
            if at.line == 4 {
                at.line = 0;
                at.record_bytes = 0;
                at.records += 1;
                // Stop at a record boundary: consumers take the buffer a line
                // or a record at a time, and a longer slice would be rescanned.
                break;
            }
        }
        (i, at, None)
    }
}

impl<R: BufRead> BufRead for Bounded<R> {
    fn fill_buf(&mut self) -> std::io::Result<&[u8]> {
        let (length, after, reason) = {
            let (limits, position) = (self.limits, self.position);
            limits.scan(position, self.inner.fill_buf()?)
        };
        if length == 0
            && let Some(reason) = reason
        {
            return Err(std::io::Error::other(format!(
                "quant input exceeds its preflight {reason} promise"
            )));
        }
        self.scanned = Some((length, after));
        let input = self.inner.fill_buf()?;
        Ok(&input[..length])
    }
    fn consume(&mut self, n: usize) {
        match self.scanned.take() {
            Some((length, after)) if length == n => self.position = after,
            _ => {
                // Partial consumption: rescan exactly the consumed bytes.
                let (limits, position) = (self.limits, self.position);
                if let Ok(input) = self.inner.fill_buf() {
                    let consumed = &input[..n.min(input.len())];
                    self.position = limits.scan(position, consumed).1;
                }
            }
        }
        self.inner.consume(n);
    }
}

#[cfg(test)]
mod tests;
