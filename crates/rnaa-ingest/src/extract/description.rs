//! What xsra reports about an archive before it is decoded.
use super::*;

/// Spots read to describe the segments. This takes well under a second.
pub(super) const SAMPLE_SPOTS: &str = "100000";

#[derive(serde::Deserialize)]
pub(super) struct Description {
    pub total_spots: u64,
    #[serde(default)]
    stats: Vec<Segment>,
}

#[derive(serde::Deserialize)]
struct Segment {
    segment_type: String,
    mean_length: f64,
}

impl Description {
    pub fn parse(data: &[u8]) -> Result<Self> {
        serde_json::from_slice(data)
            .context("invalid xsra description")
            .map_err(|error| tag(error, Condition::InvalidInput))
    }

    /// Mean lengths of the biological reads in each spot.
    fn reads(&self) -> Vec<f64> {
        self.stats
            .iter()
            .filter(|segment| segment.segment_type == "Biological" && segment.mean_length > 0.0)
            .map(|segment| segment.mean_length)
            .collect()
    }

    /// The longest mean length of a biological read.
    pub fn longest_mean(&self) -> Option<f64> {
        self.reads().into_iter().reduce(f64::max)
    }

    pub fn has_one_read(&self) -> bool {
        self.reads().len() == 1
    }

    /// Compare the declared layout with the archive before decoding it.
    pub fn check_layout(&self, run: &RunRecord) -> Result<()> {
        let reads = self.reads();
        let (declared, expected, actual) = match run.library_layout {
            LibraryLayout::Paired => ("PAIRED", 2, "SINGLE"),
            LibraryLayout::Single => ("SINGLE", 1, "PAIRED"),
            LibraryLayout::PairedJoined => ("PAIRED_JOINED", 1, "PAIRED"),
            LibraryLayout::Unknown => return Ok(()),
        };
        if reads.is_empty() || reads.len() == expected {
            return Ok(());
        }
        let lengths = reads
            .iter()
            .map(|length| format!("{length:.0}"))
            .collect::<Vec<_>>()
            .join(" and ");
        let advice = match reads.len() {
            1 => {
                "The bases can be one read, or two mates joined into one; check the study before deciding. "
            }
            2 => "",
            _ => {
                return Err(Condition::InvalidInput.with_message(format_args!(
                    "{} is declared {declared}, but its archive has {} biological reads per spot (mean lengths {lengths}); RNAA supports one or two",
                    run.run_accession,
                    reads.len()
                )));
            }
        };
        Err(needs(Condition::InvalidInput.with_message(format_args!(
            "{} is declared {declared}, but its archive has {} biological read{} per spot (mean length {lengths}). {advice}To use it as {actual}, add a metadata table with the columns run_accession and library_layout using `rnaa add --metadata FILE`, then run `rnaa resolve`",
            run.run_accession,
            reads.len(),
            if reads.len() == 1 { "" } else { "s" },
        )), Need::Setting("library_layout")))
    }

    /// FASTQ size for the declared layout, with a margin for varying lengths.
    pub fn fastq_bytes(&self, run: &RunRecord) -> Option<u64> {
        let reads = self.reads();
        if reads.is_empty() {
            return None;
        }
        // Header: @RUN.SPOT and /1 or /2 for pairs. Four line ends and a plus.
        let mate = if reads.len() > 1 { 2 } else { 0 };
        let header = 2 + run.run_accession.len() + self.total_spots.to_string().len() + mate;
        let spot = reads
            .iter()
            .map(|length| 2.0 * length + header as f64 + 5.0)
            .sum::<f64>();
        Some((spot * self.total_spots as f64 * 1.03) as u64)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_support::run_record;
    use rnaa_storage::RunState;

    fn describe(segments: &[(&str, f64)]) -> Description {
        Description {
            total_spots: 1000,
            stats: segments
                .iter()
                .map(|&(kind, mean_length)| Segment {
                    segment_type: kind.into(),
                    mean_length,
                })
                .collect(),
        }
    }

    #[test]
    fn a_layout_conflict_names_both_sides_and_what_to_do() {
        let run = |layout| run_record("project", "SRR12513944", layout, RunState::Verified);
        let paired = run(LibraryLayout::Paired);
        // BGISEQ-500 runs hold one read and an empty technical segment.
        let single_read = describe(&[("Biological", 100.0), ("Technical", 0.0)]);
        let message = single_read.check_layout(&paired).unwrap_err().to_string();
        for part in [
            "declared PAIRED",
            "1 biological read per spot",
            "length 100",
            "SINGLE",
        ] {
            assert!(message.contains(part), "{message}");
        }
        single_read
            .check_layout(&run(LibraryLayout::Single))
            .unwrap();
        let two = describe(&[
            ("Technical", 8.0),
            ("Biological", 50.0),
            ("Biological", 51.0),
        ]);
        two.check_layout(&paired).unwrap();
        assert!(two.check_layout(&run(LibraryLayout::Single)).is_err());
        // Older descriptions without segments leave the check to the decoder.
        describe(&[]).check_layout(&paired).unwrap();
    }

    #[test]
    fn the_size_estimate_covers_the_exact_fastq_with_a_small_margin() {
        let run = run_record("project", "SRR1", LibraryLayout::Paired, RunState::Verified);
        let estimate = describe(&[("Biological", 101.0), ("Biological", 101.0)])
            .fastq_bytes(&run)
            .unwrap();
        let exact = (1..=1000)
            .flat_map(|spot| {
                [1, 2].map(|mate| format!("@SRR1.{spot}/{mate}\n").len() + 2 * 101 + 4)
            })
            .sum::<usize>() as u64;
        assert!(
            estimate >= exact && estimate < exact * 21 / 20,
            "{estimate} {exact}"
        );
        assert!(describe(&[]).fastq_bytes(&run).is_none());
    }
}
