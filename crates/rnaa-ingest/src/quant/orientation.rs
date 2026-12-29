//! Estimate library orientation with kallistors' transcript strand filters.
use anyhow::Result;
use kallistors::pseudoalign::{
    BifrostIndex, PseudoalignOptions, Strand, StrandSpecific, ec_for_pair_bifrost_counting,
    ec_for_sequence_bifrost_counting,
};
use rnaa_storage::{Fence, config::QuantStrand};
use std::collections::BTreeMap;

pub(super) const PREFIX_BYTES_PER_MATE: u64 = 1024 * 1024;
const MAX_SAMPLED_FRAGMENTS: usize = 2_000;
const MIN_INFORMATIVE_FRAGMENTS: u32 = 100;

#[derive(Debug, Default, serde::Serialize)]
pub(super) struct Evidence {
    pub position_annotations: bool,
    pub sampled_fragments: u32,
    pub forward_only: u32,
    pub reverse_only: u32,
    pub ambiguous: u32,
    pub unmapped: u32,
    pub inferred: Option<QuantStrand>,
    pub applied: QuantStrand,
    pub fragment_lengths: BTreeMap<i64, u32>,
}

/// How the engine keeps reads of one library orientation.
pub(super) fn engine_filter(strand: QuantStrand) -> Option<StrandSpecific> {
    match strand {
        QuantStrand::Forward => Some(StrandSpecific::FR),
        QuantStrand::Reverse => Some(StrandSpecific::RF),
        QuantStrand::Unstranded | QuantStrand::Auto => None,
    }
}

impl Evidence {
    pub(super) fn warn_if_conflicting(&self, run: &str, requested: QuantStrand) {
        if matches!(
            (requested, self.inferred),
            (QuantStrand::Forward, Some(QuantStrand::Reverse))
                | (QuantStrand::Reverse, Some(QuantStrand::Forward))
        ) {
            tracing::warn!(run, requested = ?requested, observed = ?self.inferred,
                "FASTQ sample favors the opposite library orientation");
        }
    }
}

pub(super) fn infer(
    index: &BifrostIndex,
    first: &[u8],
    second: Option<&[u8]>,
    options: PseudoalignOptions,
    fence: &Fence<'_>,
) -> Result<Evidence> {
    let mut evidence = Evidence {
        position_annotations: index.has_strand_annotations(),
        ..Default::default()
    };
    if !evidence.position_annotations {
        return Ok(evidence);
    }
    for (left, right) in sequences(first, second).take(MAX_SAMPLED_FRAGMENTS) {
        fence.check()?;
        let support = |strand_specific| {
            let options = PseudoalignOptions {
                strand_specific,
                ..options
            };
            match right {
                Some(right) => {
                    ec_for_pair_bifrost_counting(index, left, right, Strand::Unstranded, options)
                        .map(|result| result.fragment_length)
                }
                None => ec_for_sequence_bifrost_counting(index, left, Strand::Unstranded, options)
                    .map(|_| None),
            }
        };
        let size = match (
            support(Some(StrandSpecific::FR)),
            support(Some(StrandSpecific::RF)),
        ) {
            (Some(length), None) => {
                evidence.forward_only += 1;
                length
            }
            (None, Some(length)) => {
                evidence.reverse_only += 1;
                length
            }
            (forward, reverse) => {
                let length = support(None);
                if forward.is_some() || reverse.is_some() || length.is_some() {
                    evidence.ambiguous += 1;
                } else {
                    evidence.unmapped += 1;
                }
                length.flatten()
            }
        };
        if let Some(length) = size {
            *evidence.fragment_lengths.entry(length).or_default() += 1;
        }
        evidence.sampled_fragments += 1;
    }
    evidence.inferred = classify(evidence.forward_only, evidence.reverse_only);
    Ok(evidence)
}

fn classify(forward: u32, reverse: u32) -> Option<QuantStrand> {
    let informative = forward + reverse;
    if informative < MIN_INFORMATIVE_FRAGMENTS {
        None
    } else if forward * 5 >= informative * 4 {
        Some(QuantStrand::Forward)
    } else if reverse * 5 >= informative * 4 {
        Some(QuantStrand::Reverse)
    } else if forward.min(reverse) * 5 >= informative * 2 {
        Some(QuantStrand::Unstranded)
    } else {
        None
    }
}

fn sequences<'a>(
    first: &'a [u8],
    second: Option<&'a [u8]>,
) -> impl Iterator<Item = (&'a [u8], Option<&'a [u8]>)> {
    let mut right = second.map(complete_sequences);
    complete_sequences(first).map_while(move |left| {
        let mate = match &mut right {
            Some(right) => Some(right.next()?),
            None => None,
        };
        Some((left, mate))
    })
}

pub(super) fn complete_sequences(prefix: &[u8]) -> impl Iterator<Item = &[u8]> {
    let mut lines = prefix.split_inclusive(|byte| *byte == b'\n');
    std::iter::from_fn(move || {
        lines.next()?;
        let sequence = lines.next()?;
        lines.next()?;
        lines
            .next()?
            .ends_with(b"\n")
            .then(|| &sequence[..sequence.len() - 1])
    })
}

#[cfg(test)]
mod tests;
