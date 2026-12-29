//! Settings of trimming and quantification.
use super::*;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct QuantConfig {
    pub strand: QuantStrand,
    /// Also count the fragments that belong to a single gene, by orientation.
    pub unique_counts: bool,
    /// Bootstrap samples per run, which isoform-level tests need; 0 for none.
    pub bootstraps: u32,
    /// Keep every bootstrap sample, not only their mean and spread.
    pub keep_bootstraps: bool,
    /// The file with every bootstrap sample. A project from before this setting goes on
    /// with that of kallisto.
    #[serde(default = "BootstrapFormat::of_kallisto")]
    pub bootstrap_format: BootstrapFormat,
    /// Together with the name of a run, it decides the run's random numbers.
    pub bootstrap_seed: u64,
    /// Counts without these samples are made again. Only a command that names their
    /// number asks for it, so this is not a setting of the project.
    #[serde(skip)]
    pub recount_bootstraps: bool,
    /// What to record about where the reads of a run went.
    pub read_summary: ReadSummaryDetail,
    pub single_fragment_length: f64,
    pub single_fragment_sd: f64,
    pub worker_budget: usize,
    pub threads: usize,
    /// Mapping threads of each paired-end run, on every machine. The sample of
    /// fragment lengths depends on them, and so do the counts, slightly. A project
    /// from before this setting has 0: `threads`, as far as the machine has them.
    #[serde(default)]
    pub paired_threads: usize,
    /// Count paired-end runs also if others in the project had other `paired_threads`.
    pub mix_paired_threads: bool,
    /// Aggregate exact-match lookup cache across mapping threads for one run, MiB.
    pub match_cache_mb: usize,
    pub fastq_max_line_mb: usize,
    pub fastq_max_decoded_mb: usize,
    pub workers: usize,
    pub preprocess: bool,
    pub fastq_retention: FastqRetention,
    pub preprocess_threads: usize,
    pub qc_gate: PreprocessQcGate,
    pub preprocess_strict: bool,
    pub preprocess_max_input_mb: usize,
    pub cleanup: CleanupMode,
    pub trash_days: u64,
    pub cleanup_on: CleanupWhen,
}

/// How the bootstrap samples of a run are kept.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BootstrapFormat {
    /// `bootstrap_draws.h5`: one table with 32-bit numbers, for transcripts with reads.
    Compact,
    /// `bootstraps.h5`: the format that sleuth and tximport read, half as large again.
    Kallisto,
}

impl BootstrapFormat {
    fn of_kallisto() -> Self {
        Self::Kallisto
    }
}

impl Default for QuantConfig {
    fn default() -> Self {
        Self {
            strand: QuantStrand::Unstranded,
            unique_counts: false,
            bootstraps: 50,
            keep_bootstraps: true,
            bootstrap_format: BootstrapFormat::Compact,
            // The default of kallisto.
            bootstrap_seed: 42,
            recount_bootstraps: false,
            read_summary: ReadSummaryDetail::Compact,
            single_fragment_length: 200.0,
            single_fragment_sd: 20.0,
            worker_budget: 0,
            threads: 2,
            paired_threads: 2,
            mix_paired_threads: false,
            match_cache_mb: 64,
            fastq_max_line_mb: 1,
            fastq_max_decoded_mb: 0,
            workers: 0,
            preprocess: false,
            fastq_retention: FastqRetention::Both,
            // Trimming one run scales little beyond this, so more runs in
            // parallel use the CPUs better.
            preprocess_threads: 3,
            qc_gate: PreprocessQcGate::default(),
            preprocess_strict: true,
            preprocess_max_input_mb: 0,
            cleanup: CleanupMode::None,
            trash_days: 7,
            cleanup_on: CleanupWhen::Success,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PreprocessQcGate {
    #[serde(default)]
    pub min_pass_rate: Option<f64>,
    #[serde(default)]
    pub max_low_quality_rate: Option<f64>,
    #[serde(default)]
    pub max_low_complexity_rate: Option<f64>,
    #[serde(default)]
    pub max_too_many_n_rate: Option<f64>,
    #[serde(default)]
    pub max_too_short_rate: Option<f64>,
    #[serde(default)]
    pub max_duplication_rate: Option<f64>,
}

impl Default for PreprocessQcGate {
    fn default() -> Self {
        Self {
            // Conservative fail-fast defaults intended to block catastrophically bad inputs
            // without excluding runs for biologically variable duplication or complexity alone.
            min_pass_rate: Some(0.60),
            max_low_quality_rate: Some(0.30),
            max_low_complexity_rate: None,
            max_too_many_n_rate: Some(0.10),
            max_too_short_rate: Some(0.40),
            max_duplication_rate: None,
        }
    }
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, clap::ValueEnum)]
#[serde(rename_all = "snake_case")]
pub enum QuantStrand {
    #[default]
    Unstranded,
    Forward,
    Reverse,
    Auto,
}

impl std::str::FromStr for QuantStrand {
    type Err = anyhow::Error;
    fn from_str(value: &str) -> Result<Self> {
        clap::ValueEnum::from_str(value, false)
            .map_err(|_| anyhow::anyhow!("strand must be unstranded, forward, reverse, or auto"))
    }
}

impl QuantConfig {
    /// Threads that map a paired-end run on a machine with enough CPUs.
    pub fn sampling_threads(&self) -> usize {
        match self.paired_threads {
            0 => self.threads.max(1),
            fixed => fixed,
        }
    }

    /// Threads that map a run beside others, with at most `available` CPUs.
    pub fn mapping_threads(&self, paired: bool, available: usize) -> usize {
        if paired && self.paired_threads > 0 {
            self.paired_threads
        } else {
            self.threads.clamp(1, available.max(1))
        }
    }

    /// CPU slots the scheduler may use after leaving the default host reserve.
    pub fn scheduler_cpu_budget(&self, available: usize) -> usize {
        match self.worker_budget {
            0 if available > 4 => available - 2,
            0 => 1,
            requested => requested.min(available).max(1),
        }
    }

    pub fn fastq_max_line_bytes(&self) -> Result<usize> {
        checked_input_mb(self.fastq_max_line_mb, "quant.fastq_max_line_mb", false)
    }
    pub fn fastq_max_decoded_bytes(&self) -> Result<Option<u64>> {
        optional_input_limit(self.fastq_max_decoded_mb, "quant.fastq_max_decoded_mb")
    }
    pub fn preprocess_max_decoded_bytes(&self) -> Result<Option<u64>> {
        let a = self.fastq_max_decoded_bytes()?;
        let b = optional_input_limit(
            self.preprocess_max_input_mb,
            "quant.preprocess_max_input_mb",
        )?;
        Ok(match (a, b) {
            (Some(a), Some(b)) => Some(a.min(b)),
            (a, b) => a.or(b),
        })
    }
    pub fn match_cache_bytes(&self) -> Result<u64> {
        let bytes = self
            .match_cache_mb
            .checked_mul(1024 * 1024)
            .filter(|bytes| *bytes > 0 && *bytes <= isize::MAX as usize)
            .context(
                "quant.match_cache_mb must be positive and fit an addressable byte allowance",
            )?;
        Ok(u64::try_from(bytes)?)
    }

    pub fn validate(&self) -> Result<()> {
        self.match_cache_bytes()?;
        self.fastq_max_line_bytes()?;
        self.preprocess_max_decoded_bytes()?;
        crate::util::trash_deadline_ms(crate::util::now_ms()?, self.trash_days)
            .context("invalid quant.trash_days")?;
        if self.threads == 0 || self.preprocess_threads == 0 {
            anyhow::bail!("quant and preprocess threads must be positive");
        }
        if self.bootstraps == 1 || self.bootstraps > 1000 {
            anyhow::bail!("quant.bootstraps must be 0, or from 2 to 1000");
        }
        for (name, value) in [
            ("single_fragment_length", self.single_fragment_length),
            ("single_fragment_sd", self.single_fragment_sd),
        ] {
            if !value.is_finite() || value <= 0.0 {
                anyhow::bail!("{name} must be finite and positive");
            }
        }
        for threshold in [
            self.qc_gate.min_pass_rate,
            self.qc_gate.max_low_quality_rate,
            self.qc_gate.max_low_complexity_rate,
            self.qc_gate.max_too_many_n_rate,
            self.qc_gate.max_too_short_rate,
            self.qc_gate.max_duplication_rate,
        ]
        .into_iter()
        .flatten()
        {
            if !threshold.is_finite() || !(0.0..=1.0).contains(&threshold) {
                anyhow::bail!("QC thresholds must be finite rates between 0 and 1");
            }
        }
        Ok(())
    }
}

pub(super) fn checked_input_mb(value: usize, name: &str, allow_zero: bool) -> Result<usize> {
    value
        .checked_mul(1024 * 1024)
        .filter(|bytes| (*bytes > 0 || allow_zero) && *bytes < isize::MAX as usize)
        .with_context(|| {
            format!(
                "{name} must fit an addressable byte limit{}",
                if allow_zero { "" } else { " and be positive" }
            )
        })
}

pub(super) fn optional_input_limit(value: usize, name: &str) -> Result<Option<u64>> {
    if value == 0 {
        Ok(None)
    } else {
        Ok(Some(u64::try_from(checked_input_mb(value, name, true)?)?))
    }
}
