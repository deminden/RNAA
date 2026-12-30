//! Settings of differential expression and correlation.
use super::*;
use crate::model::{CorrelationMethod, GeneSet, OutputMode};
use anyhow::{Context, Result};
use rnaa_analysis::design::{CorrelationModelLimits, Purpose};
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Deseq2Config {
    pub design: String,
    pub counts_from_abundance: CountMode,
    /// Also test transcripts, if the runs have bootstrap samples or classes to draw them from.
    pub isoforms: bool,
    /// Samples to draw from the classes of each run. An absent value draws about 200
    /// for all runs together.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bootstraps: Option<u32>,
    /// Also adjust the transcripts for the choice of their genes.
    pub stagewise: bool,
    /// Replace outliers and fit their genes or transcripts again if a group has at least
    /// seven samples, which is the default of DESeq2.
    #[serde(skip_serializing_if = "Clone::clone")]
    pub outlier_replacement: bool,
    /// Why the tests of transcripts, which were asked for, are not in this result.
    #[serde(skip)]
    pub isoforms_failed: Option<String>,
    /// Target significance level for DESeq2 independent filtering.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub independent_filter_alpha: Option<f64>,
    /// Optional test of a minimum or maximum log2 fold change.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub wald_threshold: Option<WaldThreshold>,
    /// Optional effect-size shrinkage applied after inference.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub lfc_shrinkage: Option<LfcShrinkage>,
    /// A reduced formula requests a likelihood-ratio test for differential expression.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reduced_design: Option<String>,
}

impl Deseq2Config {
    pub const DEFAULT_FILTER_ALPHA: f64 = 0.1;

    pub fn filter_alpha(&self) -> f64 {
        self.independent_filter_alpha
            .unwrap_or(Self::DEFAULT_FILTER_ALPHA)
    }

    pub fn non_default_filter_alpha(&self) -> Option<f64> {
        let alpha = self.filter_alpha();
        (alpha != Self::DEFAULT_FILTER_ALPHA).then_some(alpha)
    }

    pub fn reduced_design_for(&self, stage: &str) -> Option<&str> {
        (stage == "deseq2")
            .then_some(self.reduced_design.as_deref())
            .flatten()
    }

    /// Samples to draw for each of `runs` runs. How far uncertain splits inflate the
    /// variance is estimated from all samples of all runs together.
    pub fn draws(&self, runs: usize) -> u32 {
        const TOGETHER: usize = 200;
        // The engine computes this number at once.
        const PART: usize = 16;
        self.bootstraps
            .unwrap_or((TOGETHER.div_ceil(runs.max(1))).next_multiple_of(PART) as u32)
    }

    /// The numbers of samples that studies of any size ask for without a setting.
    pub fn usual_draws() -> std::collections::BTreeSet<u32> {
        (2..=16).map(|runs| Self::default().draws(runs)).collect()
    }

    /// Reject settings the DE stage would reject, before any computation.
    pub fn validate(&self) -> Result<()> {
        Purpose::DifferentialExpression
            .validate_formula(&self.design)
            .context("invalid deseq2.design")?;
        let alpha = self.filter_alpha();
        if !(0.0 < alpha && alpha < 1.0) {
            anyhow::bail!("deseq2.independent_filter_alpha must be strictly between 0 and 1");
        }
        if self
            .bootstraps
            .is_some_and(|draws| !(2..=1000).contains(&draws))
        {
            anyhow::bail!(
                "deseq2.bootstraps must be from 2 to 1000; deseq2.isoforms = false leaves the isoforms out"
            );
        }
        if let Some(threshold) = self.wald_threshold
            && (!threshold.log2_fold_change.is_finite() || threshold.log2_fold_change < 0.0)
        {
            anyhow::bail!("deseq2.wald_threshold.log2_fold_change must be finite and non-negative");
        }
        if let Some(reduced) = &self.reduced_design {
            Purpose::DifferentialExpression
                .validate_formula(reduced)
                .context("invalid deseq2.reduced_design")?;
            if self.wald_threshold.is_some() {
                anyhow::bail!("a likelihood-ratio test cannot use a Wald fold-change threshold");
            }
        }
        Ok(())
    }
}

impl Default for Deseq2Config {
    fn default() -> Self {
        Self {
            design: default_design(),
            counts_from_abundance: CountMode::default(),
            isoforms: true,
            bootstraps: None,
            stagewise: false,
            outlier_replacement: true,
            isoforms_failed: None,
            independent_filter_alpha: None,
            wald_threshold: None,
            lfc_shrinkage: None,
            reduced_design: None,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct CorrConfig {
    pub block_rows: usize,
    pub max_memory_mb: usize,
    pub max_output_mb: usize,
    /// `residualize` removes the nuisance model's effects from each gene
    /// before correlating; `none` correlates the matrix as is.
    pub adjust: Adjustment,
    /// Correlation nuisance model, independent of `deseq2.design`. The default
    /// `~ batch + condition` removes the condition effect too, so group mean
    /// differences cannot manufacture co-expression (owner decision 5).
    pub model: String,
    pub method: ParsedSpec<CorrelationMethod>,
    pub geneset: ParsedSpec<GeneSet>,
    pub output: ParsedSpec<OutputMode>,
    pub threads: usize,
    /// External correlation matrix. An absent value selects the current DE matrix.
    pub matrix: Option<PathBuf>,
    /// Pathway and module settings. An absent value disables module enrichment.
    pub modules: Option<CorrModuleConfig>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct CorrModuleConfig {
    pub gmt_path: PathBuf,
    pub top_genes: usize,
    pub min_module_size: usize,
    /// Neighbours per gene in the mutual k-nearest-neighbour graph.
    pub neighbors: usize,
    pub permutations: usize,
    pub seed: u64,
    pub pathway_min_size: usize,
    pub pathway_max_size: Option<usize>,
    /// Detect modules as Louvain communities of the shared-nearest-neighbour
    /// graph at this resolution instead of connected components.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub community_resolution: Option<Resolution>,
    /// Test pathways with permutations only instead of fgsea's multilevel
    /// method. The p-values then cannot fall below about 1 / permutations.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub simple_permutations: bool,
}

impl CorrModuleConfig {
    pub fn validate(&self) -> Result<()> {
        validate_path(&self.gmt_path, "corr.modules.gmt_path")?;
        if self.top_genes == 0 || self.min_module_size < 2 {
            anyhow::bail!("module-top must be positive and module-min-size must be at least 2");
        }
        if self.neighbors == 0 {
            anyhow::bail!("module-neighbors must be positive");
        }
        if self
            .community_resolution
            .is_some_and(|resolution| !(resolution.0.is_finite() && resolution.0 > 0.0))
        {
            anyhow::bail!("module-communities resolution must be a positive finite number");
        }
        if self.permutations < 100 {
            anyhow::bail!(
                "fgsea-permutations must be at least 100; values are not silently increased"
            );
        }
        if self.pathway_min_size == 0
            || self
                .pathway_max_size
                .is_some_and(|max| max < self.pathway_min_size)
        {
            anyhow::bail!("fgsea pathway sizes must be positive with max-size >= min-size");
        }
        Ok(())
    }
}

/// A community-detection resolution, compared by its bits.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
#[serde(transparent)]
pub struct Resolution(pub f64);

impl PartialEq for Resolution {
    fn eq(&self, other: &Self) -> bool {
        self.0.to_bits() == other.0.to_bits()
    }
}

impl Eq for Resolution {}

impl Default for CorrConfig {
    fn default() -> Self {
        Self {
            // The blocked-product benchmark selected 256-row tiles.
            block_rows: 256,
            max_memory_mb: 1024,
            max_output_mb: 65536,
            adjust: Adjustment::default(),
            model: default_design(),
            method: "pearson".parse().expect("valid default method"),
            geneset: "topvar:5000".parse().expect("valid default geneset"),
            output: "edges:topk=50".parse().expect("valid default output"),
            threads: 0,
            matrix: None,
            modules: None,
        }
    }
}

impl CorrConfig {
    pub(super) fn validate(&self) -> Result<()> {
        if !(1..=1024).contains(&self.block_rows)
            || self.max_memory_mb == 0
            || self.max_output_mb == 0
        {
            anyhow::bail!(
                "corr.block_rows must be in 1..=1024 and correlation memory/output limits must be positive"
            );
        }
        CorrelationModelLimits::from_mebibytes(self.max_memory_mb)
            .context("invalid corr.max_memory_mb")?;
        if self.adjust == Adjustment::Residualize {
            Purpose::Correlation
                .validate_formula(&self.model)
                .context("invalid corr.model")?;
        }
        if let Some(path) = &self.matrix {
            validate_path(path, "corr.matrix")?;
        }
        if let GeneSet::Genes(path) = self.geneset.value() {
            validate_path(path, "corr.geneset")?;
        }
        if let Some(modules) = &self.modules {
            modules.validate().context("invalid corr.modules")?;
        }
        Ok(())
    }
}

pub(super) fn validate_path(path: &Path, setting: &str) -> Result<()> {
    let bytes = path.as_os_str().as_encoded_bytes();
    if bytes.is_empty() || bytes.contains(&0) {
        anyhow::bail!("{setting} must contain a nonempty path without NUL bytes");
    }
    Ok(())
}

pub(super) fn default_design() -> String {
    "~ batch + condition".to_string()
}

/// Neighbours per gene in the default module graph.
pub const DEFAULT_MODULE_NEIGHBORS: usize = 20;
