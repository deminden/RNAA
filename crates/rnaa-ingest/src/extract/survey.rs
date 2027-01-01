//! One pass over the read lengths of an archive, before any base is decoded. It
//! shows whether the archive has the reads of the declared layout, and how much
//! text they give.
use super::Fastq;
use crate::joined::{JoinedMates, MateBlocks, Mismatch, warn_mixed};
use crate::layout::{BY_HAND, not_mates};
use anyhow::Result;
use rnaa_storage::{
    Fence, LibraryLayout, RunRecord,
    error::{Condition, Need, needs, tag},
    layout::{LayoutAdvice, LayoutEvidence, LayoutMismatch, LayoutRule},
};
use rsra::{Archive, ReadShape};

/// Spots that did not give the reads of the layout.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize)]
pub(super) struct SkippedSpots {
    /// Spots of a paired run with a read of only one mate.
    pub one_mate: u64,
    /// Spots without a biological read.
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

/// The first spot that lacks reads.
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
                "spot {spot} of {total} in the archive has no read"
            )
        }
    }
}

impl std::error::Error for IncompleteSpot {}

/// What the reads of an archive will be.
#[derive(Debug)]
pub(super) struct Survey {
    pub spots: u64,
    pub records: u64,
    pub skipped: SkippedSpots,
    /// The pattern of joined mates, if the reads have it.
    pub joined: Option<JoinedMates>,
    /// The exact size of the FASTQ text.
    pub text_bytes: u64,
    /// The longest mean length of a mate.
    pub longest_mean: f64,
    /// Spots with the reads of the layout, and those that trimming drops for certain as
    /// one of their reads is too short.
    complete: u64,
    hopeless: u64,
    /// The mean length of the mates of a paired run.
    mates: Option<[f64; 2]>,
}

/// How to treat what an archive can lack.
#[derive(Clone, Copy)]
pub(super) struct Rules {
    /// Leave incomplete spots out and count them.
    pub skip_incomplete: bool,
    pub max_line: usize,
}

impl Survey {
    /// Refuse a run that trimming would exclude whatever its bases are.
    pub fn require_long_reads(&self, least_pass_rate: f64) -> Result<()> {
        let best = 1.0 - self.hopeless as f64 / self.complete.max(1) as f64;
        if best >= least_pass_rate {
            return Ok(());
        }
        let advice = self
            .mates
            .and_then(crate::preprocess::short_mate_advice)
            .map_or_else(String::new, |advice| format!(". {advice}"));
        let reads = if self.mates.is_some() {
            "pairs"
        } else {
            "reads"
        };
        Err(needs(
            Condition::InvalidInput.with_message(format_args!(
                "pass_rate at most {best:.4} < {least_pass_rate:.4}, known before decoding: {:.1}% of {} {reads} are too short, with fewer than {} bases{}{advice}",
                100.0 * (1.0 - best),
                self.complete,
                crate::preprocess::LEAST_LENGTH,
                if self.mates.is_some() { " in a mate" } else { "" },
            )),
            Need::Setting(crate::preprocess::GATE),
        ))
    }

    pub fn read(
        archive: &Archive,
        run: &RunRecord,
        rules: Rules,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let spots = archive.spots();
        let total = u64::try_from(spots.end - 1).unwrap_or(0);
        let mut surveyor = Surveyor::new(run, rules, total)?;
        for range in archive.ranges() {
            fence.poll()?;
            archive.shapes(range.clone(), |spot, reads| {
                surveyor.add(spot.unsigned_abs(), reads);
                Ok::<_, anyhow::Error>(())
            })?;
        }
        surveyor.finish()
    }
}

/// Reads of one mate, or of single reads.
#[derive(Clone, Copy, Default)]
struct Mate {
    reads: u64,
    bases: u64,
}

struct Surveyor<'a> {
    run: &'a RunRecord,
    fastq: Fastq<'a>,
    rules: Rules,
    total: u64,
    records: u64,
    complete: u64,
    hopeless: u64,
    text_bytes: u64,
    longest: u32,
    /// By the position among the biological reads of a spot.
    mates: Vec<Mate>,
    /// Read positions of both mates, which are the same in all spots.
    segments: Option<[usize; 2]>,
    segments_change: bool,
    /// Read positions of spots with one read.
    blocks: MateBlocks,
    mismatch: Option<Mismatch>,
    skipped: SkippedSpots,
    incomplete: Option<IncompleteSpot>,
}

impl<'a> Surveyor<'a> {
    fn new(run: &'a RunRecord, rules: Rules, total: u64) -> Result<Self> {
        if run.library_layout == LibraryLayout::Unknown {
            return Err(Condition::InvalidInput
                .with_message("SRA extraction requires a declared single/paired layout"));
        }
        if total == 0 {
            return Err(Condition::InvalidInput.with_message("archive has no spots"));
        }
        Ok(Self {
            run,
            fastq: Fastq::new(run),
            rules,
            total,
            records: 0,
            complete: 0,
            hopeless: 0,
            text_bytes: 0,
            longest: 0,
            mates: Vec::new(),
            segments: None,
            segments_change: false,
            blocks: MateBlocks::default(),
            mismatch: None,
            skipped: SkippedSpots::default(),
            incomplete: None,
        })
    }

    fn paired(&self) -> bool {
        self.run.library_layout == LibraryLayout::Paired
    }

    fn add(&mut self, spot: u64, reads: &[ReadShape]) {
        let present = || {
            let reads = reads.iter().enumerate();
            reads.filter(|(_, read)| read.biological && read.length > 0)
        };
        let mut count = 0;
        for (_, read) in present() {
            if count == self.mates.len() {
                self.mates.push(Mate::default());
            }
            self.mates[count].reads += 1;
            self.mates[count].bases += u64::from(read.length);
            self.longest = self.longest.max(read.length);
            count += 1;
        }
        let mut number = spot;
        if count == 1 {
            for (segment, _) in present() {
                match self.blocks.push(Some(segment as u64)) {
                    Ok(place) if self.run.library_layout == LibraryLayout::PairedJoined => {
                        number = place.1;
                    }
                    Ok(_) => {}
                    Err(mismatch) => {
                        self.mismatch.get_or_insert(mismatch);
                    }
                }
            }
        }
        if count < 1 + usize::from(self.paired()) {
            self.skipped.one_mate += u64::from(count == 1);
            self.skipped.absent += u64::from(count == 0);
            self.incomplete.get_or_insert(IncompleteSpot {
                spot,
                total: self.total,
                one_mate: count == 1,
            });
            return;
        }
        if self.paired() {
            let mut found = present().map(|(segment, _)| segment);
            let found = [found.next().unwrap_or(0), found.next().unwrap_or(0)];
            self.segments_change |= *self.segments.get_or_insert(found) != found;
        }
        self.complete += 1;
        self.hopeless +=
            u64::from(present().any(|(_, read)| read.length < crate::preprocess::LEAST_LENGTH));
        for (_, read) in present() {
            self.records += 1;
            self.text_bytes += self.fastq.record_bytes(number, read.length);
        }
    }

    fn finish(self) -> Result<Survey> {
        self.check_layout()?;
        if self.records == 0 {
            return Err(Condition::InvalidInput.with_message(format_args!(
                "none of the {} spots has the reads of the declared layout",
                self.total
            )));
        }
        if self.segments_change {
            return Err(Condition::InvalidInput
                .with_message("biological segment identity changes between SRA spots"));
        }
        let layout = self.run.library_layout;
        if layout == LibraryLayout::PairedJoined
            && let Some(mismatch) = self.mismatch
        {
            return Err(anyhow::Error::from(mismatch)
                .context("biological segment identity changes between SRA spots"));
        }
        if let Some(incomplete) = self.incomplete {
            self.check_incomplete(incomplete)?;
        }
        if self.longest as usize >= self.rules.max_line {
            return Err(Condition::ResourceRefused.with_message(format_args!(
                "a read of {} bases exceeds extract.max_line_bytes = {}",
                self.longest, self.rules.max_line
            )));
        }
        let joined = match layout {
            LibraryLayout::PairedJoined => Some(self.blocks.require()?),
            LibraryLayout::Paired => None,
            // Each spot has one read, so single reads are what the archive has,
            // wherever they are stored in the spots.
            _ => self.blocks.joined().filter(|_| self.mismatch.is_none()),
        };
        if !self.paired() && joined.is_none() && self.mixed_mates() {
            warn_mixed(&self.run.run_accession);
        }
        Ok(Survey {
            spots: self.total,
            records: self.records,
            skipped: self.skipped,
            joined,
            text_bytes: self.text_bytes,
            longest_mean: self.means().fold(0.0, f64::max),
            complete: self.complete,
            hopeless: self.hopeless,
            mates: match *self.means().collect::<Vec<_>>() {
                [first, second] => Some([first, second]),
                _ => None,
            },
        })
    }

    /// Whether spots with one read have it in different places, but not as two
    /// equal blocks. Such reads can be mates that lost each other.
    fn mixed_mates(&self) -> bool {
        self.mismatch.is_some() || self.blocks.switched() && self.blocks.joined().is_none()
    }

    fn means(&self) -> impl ExactSizeIterator<Item = f64> + '_ {
        let mean = |mate: &Mate| mate.bases as f64 / mate.reads as f64;
        self.mates.iter().map(mean)
    }

    fn check_incomplete(&self, incomplete: IncompleteSpot) -> Result<()> {
        let error = tag(incomplete.into(), Condition::InvalidInput);
        if self.run.library_layout == LibraryLayout::PairedJoined {
            return Err(error);
        }
        if self.rules.skip_incomplete {
            return Ok(());
        }
        Err(needs(
            error.context("the archive has incomplete spots; set incomplete_spots = \"skip\" under [extract] in rnaa.toml to leave them out"),
            Need::Setting("extract.incomplete_spots"),
        ))
    }

    /// Compare the declared layout with the reads of the spots.
    fn check_layout(&self) -> Result<()> {
        let reads = self.mates.len();
        let run = &self.run.run_accession;
        let declared = self.run.library_layout;
        let (expected, actual, rule) = match declared {
            LibraryLayout::Paired => (2, LibraryLayout::Single, Some(LayoutRule::OneReadPerSpot)),
            LibraryLayout::PairedJoined => (1, LibraryLayout::Paired, None),
            _ => (1, LibraryLayout::Paired, Some(LayoutRule::TwoReadsPerSpot)),
        };
        if reads == 0 || reads == expected {
            return Ok(());
        }
        let evidence = LayoutEvidence::new(declared)
            .with_reads(self.mates.iter().map(|mate| (mate.reads, mate.bases)));
        if self.paired()
            && self.mismatch.is_none()
            && let Some(joined) = self.blocks.joined()
        {
            return Err(joined.refusal(run, evidence));
        }
        let lengths = self
            .means()
            .map(|length| format!("{length:.0}"))
            .collect::<Vec<_>>()
            .join(" and ");
        let advice = match reads {
            1 if self.mixed_mates() => {
                "The reads are stored in two places of the spots, as mates 1 and 2 are, but not in two equal blocks, so they cannot be paired by their order. As SINGLE, a fragment counts twice if both of its mates are there. "
            }
            1 => {
                "The bases can be one read, or two mates joined into one; check the study before deciding. "
            }
            2 if !evidence.similar_lengths() => {
                return Err(not_mates(run, evidence, "the lengths differ too much"));
            }
            2 => "",
            _ => {
                let message = format!(
                    "{run} is declared {declared}, but its archive has {reads} biological reads per spot (mean lengths {lengths}); RNAA supports one or two"
                );
                let advice = LayoutAdvice {
                    evidence,
                    suggested_layout: None,
                };
                let mismatch = LayoutMismatch {
                    message,
                    advice,
                    rule: None,
                };
                return Err(mismatch.into_error());
            }
        };
        Err(LayoutMismatch {
            message: format!(
                "{run} is declared {declared}, but its archive has {reads} biological read{} per spot (mean length {lengths}). {advice}To use it as {actual}, {BY_HAND}",
                if reads == 1 { "" } else { "s" },
            ),
            advice: LayoutAdvice {
                evidence,
                suggested_layout: Some(actual),
            },
            // Whether to count such reads one by one is left to the user.
            rule: rule.filter(|_| reads != 1 || !self.mixed_mates()),
        }
        .into_error())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::run_record;
    use rnaa_storage::RunState;

    fn read(length: u32) -> ReadShape {
        ReadShape {
            length,
            biological: true,
        }
    }

    const BARCODE: ReadShape = ReadShape {
        length: 8,
        biological: false,
    };

    fn survey(layout: LibraryLayout, skip: bool, spots: &[&[ReadShape]]) -> Result<Survey> {
        let run = run_record("project", "RUN1", layout, RunState::Verified);
        let rules = Rules {
            skip_incomplete: skip,
            max_line: 64,
        };
        let mut surveyor = Surveyor::new(&run, rules, spots.len() as u64)?;
        for (reads, spot) in spots.iter().zip(1..) {
            surveyor.add(spot, reads);
        }
        surveyor.finish()
    }

    #[test]
    fn mates_too_short_for_trimming_are_known_before_decoding() {
        // Reads of 14 bases are dropped, and those of 15 may pass.
        let spots = |short: usize| -> Vec<[ReadShape; 2]> {
            let spot = |at| [read(60), read(if at < short { 14 } else { 15 })];
            (0..10).map(spot).collect()
        };
        for (short, refused) in [(0, false), (4, false), (5, true), (10, true)] {
            let spots = spots(short);
            let spots: Vec<&[ReadShape]> = spots.iter().map(<[_; 2]>::as_slice).collect();
            let survey = survey(LibraryLayout::Paired, false, &spots).unwrap();
            let found = survey.require_long_reads(0.6);
            assert_eq!(found.is_err(), refused, "{short}");
            if let Err(error) = found {
                let text = error.to_string();
                assert!(text.contains("mate 1 has 60 bases"), "{text}");
                assert!(text.contains("usually a barcode"), "{text}");
            }
        }
        let single: &[&[ReadShape]] = &[&[read(12)], &[read(12)]];
        let single = survey(LibraryLayout::Single, false, single).unwrap();
        assert!(single.require_long_reads(0.6).is_err());
    }

    #[test]
    fn a_layout_conflict_names_both_sides_and_what_to_do() {
        // BGISEQ-500 runs hold one read and an empty technical segment.
        let mut empty = BARCODE;
        empty.length = 0;
        let single: &[&[ReadShape]] = &[&[read(50), empty], &[read(50), empty]];
        let message = survey(LibraryLayout::Paired, false, single)
            .unwrap_err()
            .to_string();
        for part in [
            "declared PAIRED",
            "1 biological read per spot",
            "length 50",
            "SINGLE",
        ] {
            assert!(message.contains(part), "{message}");
        }
        survey(LibraryLayout::Single, false, single).unwrap();
        let two: &[&[ReadShape]] = &[&[BARCODE, read(50), read(51)]];
        survey(LibraryLayout::Paired, false, two).unwrap();
        assert!(survey(LibraryLayout::Single, false, two).is_err());
        let three: &[&[ReadShape]] = &[&[read(50), read(51), read(52)]];
        let message = survey(LibraryLayout::Paired, false, three).unwrap_err();
        assert!(message.to_string().contains("supports one or two"));
    }

    #[test]
    fn spots_without_all_reads_are_an_error_or_are_left_out_and_counted() {
        // Spot 2 is empty, 4 has only mate 2 and 6 only mate 1.
        let (pair, empty) = ([read(4), read(5)], [read(0), read(0)]);
        let spots: &[&[ReadShape]] = &[
            &pair,
            &empty,
            &pair,
            &[read(0), read(5)],
            &pair,
            &[read(4), read(0)],
        ];
        let found = survey(LibraryLayout::Paired, true, spots).unwrap();
        assert_eq!((found.spots, found.records), (6, 6));
        let expected = SkippedSpots {
            one_mate: 2,
            absent: 1,
        };
        assert_eq!(found.skipped, expected);
        // "@RUN1.1/1", four bases and their qualities, a plus and line ends.
        assert_eq!(
            found.text_bytes,
            3 * (10 + 4 + 3 + 5) + 3 * (10 + 5 + 3 + 6)
        );

        let message = |layout, spots: &[&[ReadShape]]| {
            let error = survey(layout, false, spots).unwrap_err();
            let need = rnaa_storage::error::need(&error);
            assert_eq!(need, Some(Need::Setting("extract.incomplete_spots")));
            let problem = rnaa_storage::error::find::<IncompleteSpot>(&error);
            problem.unwrap().to_string()
        };
        assert_eq!(
            message(LibraryLayout::Paired, spots),
            "spot 2 of 6 in the archive has no read"
        );
        assert_eq!(
            message(LibraryLayout::Paired, &[&pair, &[read(4), read(0)]]),
            "spot 2 of 2 in the archive has a read of only one mate"
        );
        assert_eq!(
            message(LibraryLayout::Single, &[&[read(4)], &[read(0)]]),
            "spot 2 of 2 in the archive has no read"
        );
    }

    #[test]
    fn mates_keep_their_places_and_long_reads_are_refused() {
        let moved: &[&[ReadShape]] = &[&[read(4), read(4), BARCODE], &[BARCODE, read(4), read(4)]];
        let error = survey(LibraryLayout::Paired, true, moved).unwrap_err();
        assert!(error.to_string().contains("changes between"));
        let long: &[&[ReadShape]] = &[&[read(64)]];
        let error = survey(LibraryLayout::Single, true, long).unwrap_err();
        assert_eq!(
            rnaa_storage::error::condition(&error),
            Some(Condition::ResourceRefused)
        );
        assert!(survey(LibraryLayout::Unknown, true, long).is_err());
        assert!(survey(LibraryLayout::Single, true, &[]).is_err());
    }

    #[test]
    fn joined_mates_are_recognised_in_every_layout() {
        let (first, second) = ([read(4), read(0)], [read(0), read(4)]);
        let spots: &[&[ReadShape]] = &[&first, &first, &second, &second];
        let refusal = survey(LibraryLayout::Paired, false, spots).unwrap_err();
        assert!(refusal.to_string().contains("PAIRED_JOINED"));
        for layout in [LibraryLayout::Single, LibraryLayout::PairedJoined] {
            let joined = survey(layout, false, spots).unwrap().joined.unwrap();
            assert_eq!(joined.reads_per_mate, 2);
            assert_eq!(joined.first_block_mate, 1);
        }
        let uneven = survey(LibraryLayout::PairedJoined, false, &spots[..3]);
        assert!(uneven.is_err());
    }

    #[test]
    fn single_reads_can_lie_in_blocks_of_any_size() {
        let (first, second) = ([read(4), read(0)], [read(0), read(4)]);
        let uneven: &[&[ReadShape]] = &[&first, &first, &second];
        let longer: &[&[ReadShape]] = &[&first, &second, &second];
        let back: &[&[ReadShape]] = &[&first, &second, &first];
        for spots in [uneven, longer, back] {
            let found = survey(LibraryLayout::Single, false, spots).unwrap();
            assert_eq!(found.records, 3);
            assert!(found.joined.is_none());
            assert!(survey(LibraryLayout::PairedJoined, false, spots).is_err());
            // Declared paired, they are not used as single reads without a word.
            let refusal = survey(LibraryLayout::Paired, false, spots).unwrap_err();
            let mismatch = rnaa_storage::error::find::<LayoutMismatch>(&refusal).unwrap();
            let suggested = mismatch.advice.suggested_layout;
            assert_eq!(suggested, Some(LibraryLayout::Single));
            assert!(mismatch.rule.is_none());
            assert!(mismatch.message.contains("two places"), "{refusal}");
        }
    }
}
