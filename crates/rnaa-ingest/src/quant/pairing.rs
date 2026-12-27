//! Check that reads are mates of the same fragments, where only their order or
//! their number says so.
use super::orientation::complete_sequences;
use crate::fastq::{CheckedFastq, DecodeBudget, FastqInputs, StreamingBounds};
use crate::layout::not_mates;
use anyhow::Result;
use kallistors::pseudoalign::{
    BifrostIndex, PseudoalignOptions, Strand, ec_for_pair_bifrost_counting,
    ec_for_sequence_bifrost_counting,
};
use rnaa_storage::{Fence, LibraryLayout, RunRecord, error::Condition, layout::LayoutEvidence};
use std::{collections::BTreeMap, io::Read};

/// Pairs from the start of the run that are checked.
const PAIRS: u64 = 1_000_000;
/// Bytes of complete records and part of the next one held for each mate.
const WINDOW: u64 = 2 * 1024 * 1024;
/// Fewer pairs with both mates mapped cannot support a decision.
const MIN_BOTH_MAPPED: u64 = 100;
/// Smallest share of these pairs whose mates fit one transcript.
const MIN_AGREEMENT: f64 = 0.8;
/// Smallest paired mapping rate, relative to that of the single reads.
const MIN_RATE_RATIO: f64 = 0.9;
/// Longest plausible median fragment, in bases.
const MAX_MEDIAN_FRAGMENT: i64 = 700;

/// Reads that RNAA pairs on an assumption that their mapping has to support.
pub(super) struct AssumedPairs {
    run: String,
    reason: Reason,
}

enum Reason {
    /// The mates of a joined run are paired by their order.
    Order,
    /// The run was declared SINGLE, but has two reads for each fragment.
    TwoReads(LayoutEvidence),
}

impl AssumedPairs {
    pub fn of(run: &RunRecord) -> Option<Self> {
        let reason = match (run.library_layout, run.layout_change()) {
            (LibraryLayout::PairedJoined, _) => Reason::Order,
            (LibraryLayout::Paired, Some(change)) => Reason::TwoReads(change.evidence.clone()),
            _ => return None,
        };
        Some(Self {
            run: run.run_accession.clone(),
            reason,
        })
    }

    fn refuse(&self, reason: &str) -> anyhow::Error {
        let run = &self.run;
        match &self.reason {
            Reason::Order => Condition::InvalidInput.with_message(format_args!(
                "pairing check failed for the joined mates of {run}: {reason}. The reads are probably not stored in the same order for both mates, so PAIRED_JOINED cannot be used. library_layout = SINGLE counts each mate as a fragment of its own"
            )),
            Reason::TwoReads(evidence) => not_mates(
                run,
                evidence.clone(),
                &format!("its two reads failed the pairing check: {reason}"),
            ),
        }
    }
}

/// Mapping of the first pairs, as pairs and as single reads.
#[derive(Debug, Clone, Default, serde::Serialize)]
pub struct PairingCheck {
    pub pairs: u64,
    pub mapped_pairs: u64,
    pub mapped_first_mates: u64,
    pub mapped_second_mates: u64,
    /// Pairs whose mates both map as single reads.
    pub both_mates_mapped: u64,
    /// Those of them that also map as a pair, to a common transcript.
    pub agreeing_pairs: u64,
    pub paired_rate: f64,
    pub single_rate: f64,
    pub agreement: f64,
    pub fragment_lengths: u64,
    /// The 10th, 50th and 90th percentile.
    pub fragment_length_percentiles: Option<[i64; 3]>,
}

#[derive(Default)]
struct Counts {
    pairs: u64,
    paired: u64,
    single: [u64; 2],
    both: u64,
    agreeing: u64,
    lengths: BTreeMap<i64, u64>,
}

impl Counts {
    fn map(index: &BifrostIndex, pairs: &[(&[u8], &[u8])], options: PseudoalignOptions) -> Self {
        let mut counts = Self {
            pairs: pairs.len() as u64,
            ..Self::default()
        };
        for &(first, second) in pairs {
            let single = [first, second].map(|read| {
                ec_for_sequence_bifrost_counting(index, read, Strand::Unstranded, options).is_some()
            });
            let pair =
                ec_for_pair_bifrost_counting(index, first, second, Strand::Unstranded, options);
            counts.paired += u64::from(pair.is_some());
            for (count, mapped) in counts.single.iter_mut().zip(single) {
                *count += u64::from(mapped);
            }
            if single == [true; 2] {
                counts.both += 1;
                counts.agreeing += u64::from(pair.is_some());
            }
            if let Some(length) = pair.and_then(|pair| pair.fragment_length) {
                *counts.lengths.entry(length).or_default() += 1;
            }
        }
        counts
    }

    fn add(&mut self, other: Self) {
        self.pairs += other.pairs;
        self.paired += other.paired;
        for (count, more) in self.single.iter_mut().zip(other.single) {
            *count += more;
        }
        self.both += other.both;
        self.agreeing += other.agreeing;
        for (length, count) in other.lengths {
            *self.lengths.entry(length).or_default() += count;
        }
    }

    fn summary(self) -> PairingCheck {
        let share = |part: u64, whole: u64| part as f64 / whole.max(1) as f64;
        let fragment_lengths: u64 = self.lengths.values().sum();
        let percentile = |percent: u64| {
            let mut left = (fragment_lengths * percent).div_ceil(100).max(1);
            self.lengths
                .iter()
                .find(|&(_, &count)| {
                    let found = count >= left;
                    left = left.saturating_sub(count);
                    found
                })
                .map_or(0, |(&length, _)| length)
        };
        PairingCheck {
            pairs: self.pairs,
            mapped_pairs: self.paired,
            mapped_first_mates: self.single[0],
            mapped_second_mates: self.single[1],
            both_mates_mapped: self.both,
            agreeing_pairs: self.agreeing,
            paired_rate: share(self.paired, self.pairs),
            single_rate: share(self.single[0] + self.single[1], 2 * self.pairs),
            agreement: share(self.agreeing, self.both),
            fragment_lengths,
            fragment_length_percentiles: (fragment_lengths > 0)
                .then(|| [10, 50, 90].map(percentile)),
        }
    }
}

impl PairingCheck {
    /// Refuse a run whose reads do not behave like pairs.
    fn require(self, assumed: &AssumedPairs) -> Result<Self> {
        let percent = |share: f64| format!("{:.1}%", 100.0 * share);
        let reason = if self.both_mates_mapped < MIN_BOTH_MAPPED {
            format!(
                "only {} of the first {} pairs have two mapped mates, too few to check the pairing",
                self.both_mates_mapped, self.pairs
            )
        } else if self.agreement < MIN_AGREEMENT {
            format!(
                "in only {} of the pairs with two mapped mates do both fit one transcript; at least {} are expected",
                percent(self.agreement),
                percent(MIN_AGREEMENT)
            )
        } else if self.paired_rate < MIN_RATE_RATIO * self.single_rate {
            format!(
                "{} of the pairs map, against {} of the same reads as single reads",
                percent(self.paired_rate),
                percent(self.single_rate)
            )
        } else {
            match self.fragment_length_percentiles {
                Some([_, median, _]) if (1..=MAX_MEDIAN_FRAGMENT).contains(&median) => {
                    return Ok(self);
                }
                Some([_, median, _]) => {
                    format!("the median fragment length of {median} bases is not plausible")
                }
                None => "no pair gives a fragment length".into(),
            }
        };
        Err(assumed.refuse(&reason))
    }
}

/// Map the first pairs of the run before it is quantified as a paired run.
pub(super) fn check(
    assumed: &AssumedPairs,
    index: &BifrostIndex,
    sources: &FastqInputs,
    options: PseudoalignOptions,
    threads: usize,
    fence: &Fence<'_>,
) -> Result<PairingCheck> {
    let _phase = rnaa_runtime::metrics::phase("quant.pairing-check");
    let budget = DecodeBudget::new(sources.limits.max_decoded_bytes);
    let bounds = StreamingBounds::unlimited(true);
    let mut mates = [0, 1].map(|mate| CheckedFastq::new(sources, mate, bounds, &budget, fence));
    let mut held = [Vec::new(), Vec::new()];
    let mut counts = Counts::default();
    while counts.pairs < PAIRS {
        for (mate, held) in mates.iter_mut().zip(&mut held) {
            let room = WINDOW.saturating_sub(held.len() as u64);
            mate.by_ref().take(room).read_to_end(held)?;
        }
        let pairs = complete_sequences(&held[0])
            .zip(complete_sequences(&held[1]))
            .take((PAIRS - counts.pairs) as usize)
            .collect::<Vec<_>>();
        if pairs.is_empty() {
            break;
        }
        let part = pairs.len().div_ceil(threads.max(1));
        std::thread::scope(|scope| {
            let workers = pairs
                .chunks(part)
                .map(|pairs| scope.spawn(move || Counts::map(index, pairs, options)))
                .collect::<Vec<_>>();
            for worker in workers {
                counts.add(
                    worker
                        .join()
                        .map_err(|_| anyhow::anyhow!("pairing check thread panicked"))?,
                );
            }
            anyhow::Ok(())
        })?;
        let used = pairs.len();
        for held in &mut held {
            let end = memchr::memchr_iter(b'\n', held)
                .nth(4 * used - 1)
                .map_or(held.len(), |line_end| line_end + 1);
            held.drain(..end);
        }
        fence.poll()?;
    }
    let check = counts.summary();
    tracing::info!(
        run = assumed.run,
        pairs = check.pairs,
        paired_rate = check.paired_rate,
        single_rate = check.single_rate,
        agreement = check.agreement,
        fragment_lengths = ?check.fragment_length_percentiles,
        "checked the pairing of the reads"
    );
    check.require(assumed)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample(agreeing: u64, single: [u64; 2], both: u64, length: i64) -> PairingCheck {
        let paired = single[0] + single[1] - 2 * both + agreeing;
        Counts {
            pairs: 1000,
            paired,
            single,
            both,
            agreeing,
            lengths: BTreeMap::from([(length, agreeing)]),
        }
        .summary()
    }

    fn joined() -> AssumedPairs {
        AssumedPairs {
            run: "RUN1".into(),
            reason: Reason::Order,
        }
    }

    #[test]
    fn pairs_need_agreeing_mates_and_plausible_fragments() {
        assert!(sample(780, [900, 880], 800, 250).require(&joined()).is_ok());
        // With few mapped reads, the paired rate alone cannot reveal wrong pairs.
        let wrong = sample(5, [500, 500], 250, 250);
        assert!(wrong.paired_rate >= MIN_RATE_RATIO * wrong.single_rate);
        for (check, reason) in [
            (wrong, "2.0% of the pairs with two mapped mates"),
            (sample(90, [100, 100], 95, 250), "too few to check"),
            (
                sample(780, [900, 880], 800, 900),
                "900 bases is not plausible",
            ),
        ] {
            let error = check.require(&joined()).unwrap_err().to_string();
            assert!(error.contains(reason), "{error}");
            assert!(error.contains("pairing check failed"), "{error}");
        }
    }

    #[test]
    fn percentiles_follow_the_counted_lengths() {
        let lengths = BTreeMap::from([(100, 10), (200, 70), (300, 20)]);
        let check = Counts {
            lengths,
            ..Counts::default()
        }
        .summary();
        assert_eq!(check.fragment_length_percentiles, Some([100, 200, 300]));
    }
}
