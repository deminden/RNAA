//! Fragment lengths and estimated counts.
use super::*;

/// Mean and spread of the fragment lengths if no read pair shows one.
pub const ASSUMED_FRAGMENTS: (f64, f64) = (200.0, 20.0);

/// Fragment length mean and standard deviation for effective lengths.
pub(super) fn fragment_model(
    paired: bool,
    fragment_length_stats: Option<&kallistors::pseudoalign::FragmentLengthStats>,
    config: &ProjectConfig,
) -> (f64, f64) {
    if paired {
        // kallistors estimates paired effective lengths from the observed fragment histogram.
        let mean = fragment_length_stats
            .and_then(|stats| stats.mean())
            .unwrap_or(ASSUMED_FRAGMENTS.0);
        let sd = fragment_length_stats
            .and_then(|stats| stats.sd())
            .unwrap_or(ASSUMED_FRAGMENTS.1);
        (mean, sd)
    } else {
        // Preserve kallisto's conservative single-end defaults used by RNAA's previous stage.
        (
            config.quant.single_fragment_length,
            config.quant.single_fragment_sd,
        )
    }
}

/// Mapping observations: read counts and the fragment and bias evidence.
pub(super) struct Observed {
    pub(super) processed: u64,
    pub(super) aligned: u64,
    pub(super) unique: u64,
    pub(super) bias: Option<kallistors::bias::BiasCounts>,
    pub(super) fragment_length_hist: Option<Vec<u32>>,
}

impl Observed {
    /// The table of lengths, if there is a pair in it.
    pub(super) fn fragment_lengths(&self) -> Option<&[u32]> {
        let lengths = self.fragment_length_hist.as_deref();
        lengths.filter(|lengths| lengths.iter().any(|&count| count > 0))
    }
}

/// What drawing samples needs beside the classes.
pub(super) struct EmOptions {
    pub(super) quant: kallistors::quant::QuantOptions,
    pub(super) threads: usize,
    pub(super) _idle: Option<rnaa_runtime::spare::Loan>,
}

/// Estimate abundances from the equivalence-class counts.
pub(super) fn em(
    index: &kallistors::pseudoalign::BifrostIndex,
    mapped: kallistors::pseudoalign::EcCounts,
    paired: bool,
    bootstraps: bool,
    one_thread: bool,
    config: &ProjectConfig,
) -> Result<(
    kallistors::quant::QuantResult,
    Observed,
    kallistors::quant::EcCountsInput,
    EmOptions,
)> {
    let unique = kallistors::pseudoalign::unique_pseudoaligned_reads(&mapped);
    let kallistors::pseudoalign::EcCounts {
        ec_list,
        counts,
        reads_processed,
        reads_aligned,
        bias,
        fragment_length_hist,
        fragment_length_stats,
        ..
    } = mapped;
    let ec_input = kallistors::quant::EcCountsInput {
        ec_list: kallistors::ec::EcList { classes: ec_list },
        counts,
    };
    let (mean_fragment_length, fragment_length_sd) =
        fragment_model(paired, fragment_length_stats.as_ref(), config);
    let quant_options = kallistors::quant::QuantOptions {
        mean_fragment_length,
        fragment_length_sd,
        ..kallistors::quant::QuantOptions::default()
    };
    let threads = config.quant.threads.max(1);
    // One thread alone sums in another order than several.
    let alone = match paired {
        true if config.quant.fragment_length_threads > 0 => config.quant.sampling_threads() == 1,
        _ => one_thread,
    };
    let idle = (!alone || bootstraps)
        .then(|| rnaa_runtime::spare::borrow(16_usize.saturating_sub(threads)));
    let more = threads + idle.as_ref().map_or(0, |idle| idle.0);
    let phase = rnaa_runtime::metrics::phase("quant.em");
    let result = kallistors::quant::em_quantify_grouped(
        &ec_input,
        &index.transcript_lengths,
        fragment_length_hist.as_deref(),
        quant_options,
        if alone { 1 } else { more.max(2) },
    )
    .map_err(|err| anyhow::anyhow!("kallistors quantification failed: {err}"))?;
    drop(phase);
    let observed = Observed {
        processed: reads_processed,
        aligned: reads_aligned,
        unique,
        bias,
        fragment_length_hist,
    };
    let options = EmOptions {
        quant: quant_options,
        threads: more,
        _idle: idle,
    };
    Ok((result, observed, ec_input, options))
}
