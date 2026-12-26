//! All biological records are required. A spot without its complete reads ends the
//! decoding, unless the project asks to skip and count such spots.
use crate::fastq::valid_bases_and_quality;
use crate::joined::{JoinedMates, MateBlocks};
use anyhow::{Context, Result};
use rnaa_storage::{
    LibraryLayout,
    error::{Condition, Need, needs, tag},
};
use std::fmt::Write as _;

/// Spots that did not give the reads of the layout.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize)]
pub(super) struct SkippedSpots {
    /// Spots of a paired run with a read of only one mate.
    pub one_mate: u64,
    /// Spot numbers that the archive does not hold.
    pub absent: u64,
}

impl SkippedSpots {
    pub fn is_empty(&self) -> bool {
        *self == Self::default()
    }

    pub fn total(self) -> u64 {
        self.one_mate + self.absent
    }
}

/// The first spot that lacks reads. The rest of the archive was not read.
#[derive(Clone, Copy, Debug)]
pub struct IncompleteSpot {
    pub spot: u64,
    /// Spots of the archive.
    pub total: u64,
    one_mate: bool,
}

#[cfg(test)]
impl IncompleteSpot {
    pub(crate) fn one_mate(spot: u64, total: u64) -> Self {
        Self {
            spot,
            total,
            one_mate: true,
        }
    }
}

impl std::fmt::Display for IncompleteSpot {
    fn fmt(&self, formatter: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let Self { spot, total, .. } = self;
        if self.one_mate {
            write!(
                formatter,
                "spot {spot} of {total} in the archive has a read of only one mate"
            )
        } else {
            write!(
                formatter,
                "spot {spot} of {total} is missing in the archive"
            )
        }
    }
}

impl std::error::Error for IncompleteSpot {}

pub(super) struct Decoder {
    run: String,
    layout: LibraryLayout,
    paired: bool,
    total: u64,
    skip_incomplete: bool,
    skipped: SkippedSpots,
    records: u64,
    /// The last spot with an accepted or skipped read.
    spot: u64,
    /// The first mate of `spot + 1`, until its second mate arrives.
    first_mate: Option<u64>,
    /// Text of the first mate and of the current read.
    text: [Vec<u8>; 2],
    max_line: usize,
    record: [Vec<u8>; 4],
    next_line: usize,
    header: String,
    segments: Option<[u64; 2]>,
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
            skip_incomplete: false,
            skipped: SkippedSpots::default(),
            records: 0,
            spot: 0,
            first_mate: None,
            text: Default::default(),
            max_line,
            record: Default::default(),
            next_line: 0,
            header: String::new(),
            segments: None,
            blocks: MateBlocks::default(),
        })
    }
    /// Leave incomplete spots out and count them.
    pub fn skip_incomplete(mut self, skip: bool) -> Self {
        self.skip_incomplete = skip && self.layout != LibraryLayout::PairedJoined;
        self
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
        let record = std::mem::take(&mut self.record);
        let result = self.emit_record(&record, write);
        self.record = record;
        result
    }

    fn emit_record(
        &mut self,
        [head, seq, plus, qual]: &[Vec<u8>; 4],
        write: &mut impl FnMut(usize, &[u8]) -> Result<()>,
    ) -> Result<()> {
        if !valid_bases_and_quality(seq, qual) || seq.last() == Some(&b'\r') || plus != b"+" {
            return Err(Condition::InvalidInput.with_message(
                "xsra emitted malformed FASTQ or unsupported/missing Phred+33 qualities",
            ));
        }
        let (sid, rid) = read_ids(head).map_err(|error| tag(error, Condition::InvalidInput))?;
        // Spots are numbered from one without gaps, and each has all its reads.
        if rid <= self.spot || rid > self.total {
            return Err(Condition::InvalidInput.with_message(format_args!(
                "spots do not have the declared {} biological read(s) each, or are out of order: expected spot {}, got {rid}",
                if self.paired { 2 } else { 1 },
                self.spot + 1,
            )));
        }
        if rid > self.spot + 1 {
            self.leave_out(rid - 1)?;
        }
        let mut role = 0;
        let mut number = rid;
        if !self.paired {
            let place = self.blocks.push(Some(sid)).map_err(changing_segment)?;
            if self.layout == LibraryLayout::PairedJoined {
                (role, number) = place;
            }
        } else if self.first_mate.is_some() {
            role = 1;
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
        let text = &mut self.text[usize::from(self.paired && role == 1)];
        text.clear();
        for bytes in [self.header.as_bytes(), seq, b"\n+\n", qual, b"\n"] {
            text.extend_from_slice(bytes);
        }
        if !self.paired {
            write(role, &self.text[0])?;
            self.records += 1;
        } else if let Some(first) = self.first_mate.take() {
            self.check_segments([first, sid])?;
            for (role, text) in self.text.iter().enumerate() {
                write(role, text)?;
            }
            self.records += 2;
        } else {
            self.first_mate = Some(sid);
            return Ok(());
        }
        self.spot = rid;
        Ok(())
    }

    /// Both mates come from the same two segments in every spot.
    fn check_segments(&mut self, segments: [u64; 2]) -> Result<()> {
        let known = *self.segments.get_or_insert(segments);
        if known != segments {
            return Err(Condition::InvalidInput
                .with_message("biological segment identity changes between SRA spots"));
        }
        if known[0] >= known[1] {
            return Err(Condition::InvalidInput
                .with_message("paired SRA biological segments are ambiguous or reordered"));
        }
        Ok(())
    }

    /// Pass over the spots up to `last`, which gave no complete reads.
    fn leave_out(&mut self, last: u64) -> Result<()> {
        let one_mate = self.first_mate.take().is_some();
        if !self.skip_incomplete {
            let problem = IncompleteSpot {
                spot: self.spot + 1,
                total: self.total,
                one_mate,
            };
            let error = tag(problem.into(), Condition::InvalidInput);
            return Err(if self.layout == LibraryLayout::PairedJoined {
                error
            } else {
                needs(
                    error.context("the archive has incomplete spots; set incomplete_spots = \"skip\" under [extract] in rnaa.toml to leave them out"),
                    Need::Setting("extract.incomplete_spots"),
                )
            });
        }
        self.skipped.one_mate += u64::from(one_mate);
        self.skipped.absent += last - self.spot - u64::from(one_mate);
        self.spot = last;
        Ok(())
    }

    /// The number of reads, the pattern of joined mates if they have it, and
    /// the spots that were left out.
    pub fn finish(mut self) -> Result<(u64, Option<JoinedMates>, SkippedSpots)> {
        if self.next_line != 0 || !self.record[0].is_empty() {
            return Err(Condition::InvalidInput.with_message("xsra output ends within a read"));
        }
        let seen = self.spot + u64::from(self.first_mate.is_some());
        if self.skip_incomplete && seen < self.total {
            return Err(Condition::InvalidInput.with_message(format_args!(
                "the archive describes {} spots but ends after spot {seen}",
                self.total
            )));
        }
        if self.spot < self.total {
            self.leave_out(self.total)?;
        }
        if self.records == 0 {
            return Err(Condition::InvalidInput.with_message(format_args!(
                "none of the {} spots has the reads of the declared layout",
                self.total
            )));
        }
        let joined = if self.layout == LibraryLayout::PairedJoined || self.blocks.switched() {
            Some(self.blocks.require()?)
        } else {
            None
        };
        Ok((self.records, joined, self.skipped))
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

#[cfg(test)]
#[test]
fn spots_without_all_reads_end_the_decoding_or_are_left_out_and_counted() -> Result<()> {
    let decode = |layout, total, skip, reads: &[(u64, u64)]| {
        let mut decoder = Decoder::new("R", layout, total, 64)?.skip_incomplete(skip);
        let mut files = [String::new(), String::new()];
        for (spot, segment) in reads {
            let read = format!("@archive.{spot}.{segment}\nACGT\n+\nIIII\n");
            decoder.feed(read.as_bytes(), &mut |role, bytes| {
                files[role] += std::str::from_utf8(bytes)?;
                Ok(())
            })?;
        }
        let (records, _, skipped) = decoder.finish()?;
        let names = files.map(|file| {
            let lines = file.lines().step_by(4);
            lines.map(|name| name[3..].to_owned()).collect::<Vec<_>>()
        });
        Ok::<_, anyhow::Error>((records, names, skipped))
    };
    let paired = LibraryLayout::Paired;
    // Spot 2 is absent, 4 has only mate 2 and 6 only mate 1.
    let reads = [
        (1, 1),
        (1, 2),
        (3, 1),
        (3, 2),
        (4, 2),
        (5, 1),
        (5, 2),
        (6, 1),
    ];
    let (records, names, skipped) = decode(paired, 6, true, &reads)?;
    assert_eq!(records, 6);
    assert_eq!(names, [["1/1", "3/1", "5/1"], ["1/2", "3/2", "5/2"]]);
    let expected = SkippedSpots {
        one_mate: 2,
        absent: 1,
    };
    assert_eq!(skipped, expected);

    let message = |reads: &[(u64, u64)], layout| {
        let error = decode(layout, 6, false, reads).unwrap_err();
        let problem = rnaa_storage::error::find::<IncompleteSpot>(&error).copied();
        let need = rnaa_storage::error::need(&error);
        assert_eq!(need, Some(Need::Setting("extract.incomplete_spots")));
        problem.unwrap().to_string()
    };
    assert_eq!(
        message(&reads, paired),
        "spot 2 of 6 is missing in the archive"
    );
    assert_eq!(
        message(&[(1, 1), (1, 2), (2, 1), (3, 1)], paired),
        "spot 2 of 6 in the archive has a read of only one mate"
    );
    assert_eq!(
        message(&[(1, 0), (3, 0)], LibraryLayout::Single),
        "spot 2 of 6 is missing in the archive"
    );
    // Output that ends early, goes back or has a third read is never accepted.
    for reads in [
        &[(1, 1), (1, 2)][..],
        &[(2, 1), (2, 2), (1, 1), (1, 2), (6, 1), (6, 2)],
        &[(1, 1), (1, 2), (1, 3), (6, 1), (6, 2)],
        &[(1, 1), (2, 1), (3, 1), (4, 1), (5, 1), (6, 1)],
    ] {
        assert!(decode(paired, 6, true, reads).is_err(), "{reads:?}");
    }
    Ok(())
}
