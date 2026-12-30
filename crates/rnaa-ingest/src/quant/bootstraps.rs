//! Bootstrap samples of a run: how uncertain the split of its reads between
//! transcripts is.
use super::*;
use kallistors::quant::{
    BootstrapOptions, EcCountsInput, H5QuantOutput, PreparedH5, QuantOptions, QuantResult,
    bootstrap_counts_grouped, write_abundance_h5,
};
use rnaa_formats::bootstrap_h5::{BootstrapSummary, Spread};
use rnaa_runtime::sha256::{Digest, Sha256};
use rnaa_storage::config::QuantConfig;
use std::io::Write;

/// What was asked for. The counts themselves do not depend on it.
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub(super) struct Settings {
    pub samples: u32,
    seed: u64,
    /// Whether every sample is kept, or only their mean and spread.
    pub kept: bool,
}

impl Settings {
    pub fn of(config: &QuantConfig) -> Option<Self> {
        (config.bootstraps > 0).then_some(Self {
            samples: config.bootstraps,
            seed: config.bootstrap_seed,
            kept: config.keep_bootstraps,
        })
    }

    /// Each run has random numbers of its own. With the same ones, transcripts that
    /// reads cannot tell apart would be split alike in all runs, and a difference
    /// between samples would look more certain than it is.
    pub fn seed_for(&self, run: &str) -> u64 {
        seed_for(self.seed, run)
    }
}

pub(super) fn seed_for(seed: u64, run: &str) -> u64 {
    let digest = Sha256::digest(format!("{seed} {run}"));
    u64::from_le_bytes(digest[..8].try_into().expect("a digest has 32 bytes"))
}

/// Samples that are in memory together if only their mean and spread are wanted. All at
/// once are not faster, with 4 threads and with 8.
const PART: usize = 32;

/// Bytes for drawing from `classes` for `transcripts`.
pub(super) fn memory_bytes((samples, kept): (u32, bool), transcripts: u128, classes: u128) -> u128 {
    let together = match kept {
        true => samples as usize,
        false => PART.min(samples as usize),
    };
    // A second set of samples holds the compressed file or the sums.
    (together as u128 + 2) * (transcripts * 16 + classes * 4)
}

/// What the samples of a run are drawn from. Nothing else decides them.
pub(super) struct Source<'a> {
    pub input: &'a EcCountsInput,
    pub effective_lengths: &'a [f64],
    pub options: QuantOptions,
    pub seed: u64,
}

impl Source<'_> {
    fn draw(&self, first: usize, samples: usize, threads: usize) -> Result<Vec<Vec<f64>>> {
        let bootstrap = BootstrapOptions {
            first,
            samples,
            seed: self.seed,
            ..Default::default()
        };
        let lengths = self.effective_lengths;
        bootstrap_counts_grouped(self.input, lengths, bootstrap, self.options, threads)
            .map_err(|error| anyhow::anyhow!("kallistors bootstrap failed: {error}"))
    }

    pub fn all(&self, samples: u32, threads: usize) -> Result<Vec<Vec<f64>>> {
        let _phase = rnaa_runtime::metrics::phase("quant.bootstrap");
        self.draw(0, samples as usize, threads)
    }

    /// The mean and spread of the samples, a few of which are in memory at a time.
    pub fn summary(
        &self,
        samples: u32,
        threads: usize,
        fence: &Fence<'_>,
    ) -> Result<BootstrapSummary> {
        let _phase = rnaa_runtime::metrics::phase("quant.bootstrap");
        let samples = samples as usize;
        let mut spread = Spread::default();
        for first in (0..samples).step_by(PART) {
            fence.poll()?;
            let count = PART.min(samples - first);
            let drawn = self.draw(first, count, threads)?;
            drawn.iter().try_for_each(|sample| spread.add(sample))?;
        }
        finish(spread, self.seed)
    }

    pub fn summary_of(&self, samples: &[Vec<f64>]) -> Result<BootstrapSummary> {
        summary_of(samples, self.seed)
    }
}

pub(super) fn summary_of(samples: &[Vec<f64>], seed: u64) -> Result<BootstrapSummary> {
    let mut spread = Spread::default();
    samples.iter().try_for_each(|sample| spread.add(sample))?;
    finish(spread, seed)
}

fn finish(spread: Spread, seed: u64) -> Result<BootstrapSummary> {
    let mut summary = spread.finish()?;
    summary.seed = Some(seed);
    Ok(summary)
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

/// Write the samples as one matrix in the compact layout of kallistors: a row for each
/// transcript with reads, and a column for each sample.
pub fn write_draws(path: &Path, run: Kallisto<'_>, samples: &[Vec<f64>]) -> Result<()> {
    let result = QuantResult {
        est_counts: run.counts.to_vec(),
        tpm: Vec::new(),
        eff_lengths: run.effective_lengths.to_vec(),
        post_bias: None,
    };
    let samples: Vec<_> = samples.iter().map(Vec::as_slice).collect();
    let output = run.output(&result, &samples);
    kallistors::quant::write_abundance_h5_with(
        path,
        kallistors::quant::BootstrapLayout::Matrix,
        output,
    )
    .map_err(|error| anyhow::anyhow!("writing the bootstraps failed: {error}"))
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
        let source = Source {
            input: &input,
            effective_lengths: &[800.0; 3],
            options: Default::default(),
            seed: seed_for(base, run),
        };
        let drawn = source.all(samples, 1).unwrap();
        // In parts and with any number of threads, nothing changes.
        for threads in [1, 3, 8] {
            let summary = source.summary(samples, threads, &Fence::never()).unwrap();
            assert_eq!(summary, source.summary_of(&drawn).unwrap());
        }
        drawn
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
