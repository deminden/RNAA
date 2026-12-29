//! Bootstrap samples of a run: how uncertain the split of its reads between
//! transcripts is.
use super::*;
use kallistors::quant::{
    BootstrapOptions, EcCountsInput, H5QuantOutput, PreparedH5, QuantOptions, QuantResult,
    bootstrap_counts_grouped, write_abundance_h5,
};
use rnaa_formats::bootstrap_h5::BootstrapSummary;
use rnaa_runtime::sha256::{Digest, Sha256};
use rnaa_storage::config::{BootstrapFormat, QuantConfig};
use std::io::Write;

/// What was asked for. The counts themselves do not depend on it.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub(super) struct Settings {
    pub samples: u32,
    seed: u64,
    /// Whether every sample is kept, or only their mean and spread.
    pub kept: bool,
    /// Whether they are kept in the format of RNAA and not in that of kallisto.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub compact: bool,
}

impl Settings {
    pub fn of(config: &QuantConfig) -> Option<Self> {
        (config.bootstraps > 0).then_some(Self {
            samples: config.bootstraps,
            seed: config.bootstrap_seed,
            kept: config.keep_bootstraps,
            compact: config.keep_bootstraps && config.bootstrap_format == BootstrapFormat::Compact,
        })
    }

    /// Each run has random numbers of its own. With the same ones, transcripts that
    /// reads cannot tell apart would be split alike in all runs, and a difference
    /// between samples would look more certain than it is.
    pub fn seed_for(&self, run: &str) -> u64 {
        let digest = Sha256::digest(format!("{} {run}", self.seed));
        u64::from_le_bytes(digest[..8].try_into().expect("a digest has 32 bytes"))
    }
}

/// Bytes for the samples of `transcripts` and for the reads of each class in
/// every sample.
pub(super) fn memory_bytes(samples: u32, transcripts: u128, classes: u128) -> u128 {
    // A second set of samples holds the compressed file.
    u128::from(samples) * (transcripts * 16 + classes * 4)
}

pub(super) struct Bootstraps {
    samples: Vec<Vec<f64>>,
    pub summary: BootstrapSummary,
}

impl Bootstraps {
    /// Resample the reads of the equivalence classes.
    pub fn draw(
        (settings, seed): (&Settings, u64),
        input: &EcCountsInput,
        result: &QuantResult,
        options: QuantOptions,
        threads: usize,
    ) -> Result<Self> {
        let _phase = rnaa_runtime::metrics::phase("quant.bootstrap");
        let bootstrap = BootstrapOptions {
            samples: settings.samples as usize,
            seed,
            ..Default::default()
        };
        let samples =
            bootstrap_counts_grouped(input, &result.eff_lengths, bootstrap, options, threads)
                .map_err(|error| anyhow::anyhow!("kallistors bootstrap failed: {error}"))?;
        let summary = BootstrapSummary::of(&samples)?;
        Ok(Self { samples, summary })
    }

    pub fn write_compact(&self, output: &mut dyn Write, fence: &Fence<'_>) -> Result<()> {
        rnaa_formats::draws_h5::Draws::of(&self.samples)?.write(output, fence)
    }

    pub fn write_kallisto(
        &self,
        output: &mut dyn Write,
        directory: &Path,
        run: Kallisto<'_>,
        threads: usize,
    ) -> Result<()> {
        write_kallisto(output, directory, run, &self.samples, threads)
    }
}

/// Write kallisto's own file format, which other programs read.
pub fn write_kallisto(
    output: &mut dyn Write,
    directory: &Path,
    run: Kallisto<'_>,
    samples: &[Vec<f64>],
    threads: usize,
) -> Result<()> {
    let staged = tempfile::NamedTempFile::new_in(directory)?;
    let zeros = vec![0.0; run.counts.len()];
    let result = |counts: &[f64]| QuantResult {
        est_counts: counts.to_vec(),
        tpm: Vec::new(),
        eff_lengths: run.effective_lengths.to_vec(),
        post_bias: None,
    };
    let engine = |error| anyhow::anyhow!("writing the bootstraps failed: {error}");
    let placeholders = vec![zeros.as_slice(); samples.len()];
    // The samples are compressed by all threads and added to the rest.
    let empty = result(&zeros);
    let prepared = PreparedH5::new(run.output(&empty, &placeholders)).map_err(engine)?;
    if let Some(prepared) = prepared {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()?
            .install(|| prepared.write(staged.path(), run.counts, samples))
            .map_err(engine)?;
    } else {
        let samples: Vec<_> = samples.iter().map(Vec::as_slice).collect();
        let counts = result(run.counts);
        write_abundance_h5(staged.path(), run.output(&counts, &samples)).map_err(engine)?;
    }
    std::io::copy(&mut fs::File::open(staged.path())?, output)?;
    Ok(())
}

/// The other values in kallisto's file.
#[derive(Clone, Copy)]
pub struct Kallisto<'a> {
    pub names: &'a [&'a str],
    pub lengths: &'a [u32],
    pub counts: &'a [f64],
    pub effective_lengths: &'a [f64],
    pub processed: u64,
    pub fragment_lengths: Option<&'a [u32]>,
    pub index_version: u64,
    pub version: &'a str,
    pub call: &'a str,
    pub start_time: &'a str,
}

impl<'a> Kallisto<'a> {
    fn output(
        self,
        result: &'a QuantResult,
        bootstrap_est_counts: &'a [&'a [f64]],
    ) -> H5QuantOutput<'a> {
        H5QuantOutput {
            target_names: self.names,
            target_lengths: self.lengths,
            result,
            bootstrap_est_counts,
            reads_processed: self.processed,
            fragment_length_hist: self.fragment_lengths,
            bias_observed: None,
            index_version: self.index_version,
            kallisto_version: self.version,
            call: self.call,
            start_time: self.start_time,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use kallistors::ec::EcList;

    fn draw(samples: u32, run: &str, base: u64) -> Vec<Vec<f64>> {
        // Two transcripts that no read tells apart, and one of its own.
        let input = EcCountsInput {
            ec_list: EcList {
                classes: vec![vec![0, 1], vec![2], vec![1, 2]],
            },
            counts: vec![500, 300, 40],
        };
        let lengths = vec![800.0; 3];
        let result = QuantResult {
            est_counts: vec![0.0; 3],
            tpm: vec![0.0; 3],
            eff_lengths: lengths,
            post_bias: None,
        };
        let settings = Settings {
            samples,
            seed: base,
            kept: true,
            compact: false,
        };
        let seed = settings.seed_for(run);
        Bootstraps::draw((&settings, seed), &input, &result, Default::default(), 1)
            .unwrap()
            .samples
    }

    #[test]
    fn runs_have_their_own_samples_and_a_longer_set_starts_with_the_shorter() {
        let fifty = draw(50, "SRR1", 42);
        assert_eq!(fifty, draw(50, "SRR1", 42));
        for fewer in [10, 20, 30] {
            assert_eq!(draw(fewer, "SRR1", 42), fifty[..fewer as usize]);
        }
        assert_eq!(draw(100, "SRR1", 42)[..50], fifty);
        assert_ne!(fifty, draw(50, "SRR2", 42));
        assert_ne!(fifty, draw(50, "SRR1", 43));
        // Every sample is one estimate of all transcripts, so its reads add up.
        for sample in &fifty {
            assert!((sample.iter().sum::<f64>() - 840.0).abs() < 1e-6);
        }
    }
}
