//! FASTQ text of decoded reads, with the names that RNAA gives them.
use crate::joined::JoinedMates;
use anyhow::Result;
use rnaa_storage::{LibraryLayout, RunRecord, error::Condition};
use rsra::{Batch, Read};

/// Names reads `RUN.SPOT`, with `/1` or `/2` for the mates of a pair.
#[derive(Clone, Copy)]
pub(super) struct Fastq<'a> {
    run: &'a str,
    paired: bool,
    /// Spots before the second block of joined mates that go to separate files.
    first_block: Option<u64>,
}

impl<'a> Fastq<'a> {
    pub fn new(run: &'a RunRecord) -> Self {
        Self {
            run: &run.run_accession,
            paired: run.library_layout == LibraryLayout::Paired,
            first_block: None,
        }
    }

    /// Separate the mates of a run with this pattern.
    pub fn separate(mut self, joined: Option<JoinedMates>) -> Self {
        self.first_block = joined.map(|joined| joined.reads_per_mate);
        self
    }

    /// The size of a record, as [`Self::write`] writes it.
    pub fn record_bytes(&self, number: u64, length: u32) -> u64 {
        let digits = number.checked_ilog10().unwrap_or(0) + 1;
        let name = self.run.len() as u64 + u64::from(digits) + if self.paired { 2 } else { 0 };
        // An at sign, a dot, a plus and four line ends.
        name + 2 * u64::from(length) + 7
    }

    /// The text for each file. Spots without all reads are left out.
    pub fn write(&self, batch: &Batch) -> Result<[Vec<u8>; 2]> {
        let mut texts = [Vec::new(), Vec::new()];
        let mut digits = itoa::Buffer::new();
        for spot in batch.iter() {
            let present = |read: &Read<'_>| read.biological && !read.bases.is_empty();
            let mut reads = spot.reads().filter(present);
            let id = spot.id().unsigned_abs();
            let (Some(first), second) = (reads.next(), reads.next()) else {
                continue;
            };
            if self.paired {
                let Some(second) = second else {
                    continue;
                };
                let number = digits.format(id);
                let [first_text, second_text] = &mut texts;
                self.record(number, b"/1\n", first, first_text)?;
                self.record(number, b"/2\n", second, second_text)?;
            } else {
                let (file, number) = match self.first_block {
                    Some(reads) if id > reads => (1, id - reads),
                    _ => (0, id),
                };
                self.record(digits.format(number), b"\n", first, &mut texts[file])?;
            }
        }
        Ok(texts)
    }

    fn record(&self, number: &str, end: &[u8], read: Read<'_>, text: &mut Vec<u8>) -> Result<()> {
        // Without an early end this uses vector instructions.
        let invalid = |bad, quality: &u8| bad | !(33..=126).contains(quality);
        if read.qualities.iter().fold(false, invalid) {
            return Err(Condition::InvalidInput.with_message(format_args!(
                "read {number} has qualities outside the range of Phred+33"
            )));
        }
        for part in [
            b"@",
            self.run.as_bytes(),
            b".",
            number.as_bytes(),
            end,
            read.bases,
            b"\n+\n",
            read.qualities,
            b"\n",
        ] {
            text.extend_from_slice(part);
        }
        Ok(())
    }
}
