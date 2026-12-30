//! Configuration observations fence publication without putting execution paths
//! or thread allocations into scientific request identities.
use super::AnalysisRequest;
use anyhow::Result;
use rnaa_storage::config::{Adjustment, CountMode, Deseq2Config, LfcShrinkage, WaldThreshold};
use rnaa_storage::{Database, Fence, ProjectConfig, error::Condition, metadata::MetadataConfig};
use std::path::{Path, PathBuf};

#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub(super) struct QuantObservation {
    strand: rnaa_storage::config::QuantStrand,
    fragment_length: f64,
    fragment_sd: f64,
    preprocess: bool,
    source_preference: rnaa_storage::config::DownloadPreference,
}
impl QuantObservation {
    fn capture(config: &ProjectConfig) -> Self {
        Self {
            strand: config.quant.strand,
            fragment_length: config.quant.single_fragment_length,
            fragment_sd: config.quant.single_fragment_sd,
            preprocess: config.quant.preprocess,
            source_preference: config.download.prefer,
        }
    }
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub(super) struct DeInferenceOptions {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    independent_filter_alpha: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    wald_threshold: Option<WaldThreshold>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    lfc_shrinkage: Option<LfcShrinkage>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    reduced_design: Option<String>,
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    outliers_kept: bool,
}

impl DeInferenceOptions {
    pub(super) fn capture(config: &Deseq2Config) -> Self {
        Self {
            independent_filter_alpha: config.non_default_filter_alpha(),
            wald_threshold: config.wald_threshold,
            lfc_shrinkage: config.lfc_shrinkage,
            reduced_design: config.reduced_design.clone(),
            outliers_kept: !config.outlier_replacement,
        }
    }

    pub(super) fn matches(&self, config: &Deseq2Config) -> bool {
        self.independent_filter_alpha == config.non_default_filter_alpha()
            && self.wald_threshold == config.wald_threshold
            && self.lfc_shrinkage == config.lfc_shrinkage
            && self.reduced_design == config.reduced_design
            && self.outliers_kept != config.outlier_replacement
    }
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
#[serde(tag = "stage", rename_all = "snake_case")]
pub(super) enum ObservedConfig {
    De {
        quant: QuantObservation,
        schema: MetadataConfig,
        design: String,
        counts: CountMode,
        #[serde(flatten)]
        inference: DeInferenceOptions,
    },
    Corr {
        quant: QuantObservation,
        schema: MetadataConfig,
        adjust: Adjustment,
        model: String,
        method: String,
        geneset: String,
        output: String,
        matrix: Option<std::path::PathBuf>,
        modules: Option<rnaa_storage::config::CorrModuleConfig>,
    },
}
impl ObservedConfig {
    pub(super) fn de(config: &ProjectConfig, design: &str) -> Self {
        Self::De {
            quant: QuantObservation::capture(config),
            schema: config.metadata.clone(),
            design: design.into(),
            counts: config.deseq2.counts_from_abundance,
            inference: DeInferenceOptions::capture(&config.deseq2),
        }
    }
    pub(super) fn corr(config: &ProjectConfig) -> Self {
        Self::Corr {
            quant: QuantObservation::capture(config),
            schema: config.metadata.clone(),
            adjust: config.corr.adjust,
            model: config.corr.model.clone(),
            method: config.corr.method.as_str().to_owned(),
            geneset: config.corr.geneset.as_str().to_owned(),
            output: config.corr.output.as_str().to_owned(),
            matrix: config.corr.matrix.clone(),
            modules: config.corr.modules.clone(),
        }
    }
    fn matches(&self, config: &ProjectConfig) -> bool {
        match self {
            Self::De {
                quant,
                schema,
                design,
                counts,
                inference,
            } => {
                *quant == QuantObservation::capture(config)
                    && *schema == config.metadata
                    && *design == config.deseq2.design
                    && *counts == config.deseq2.counts_from_abundance
                    && inference.matches(&config.deseq2)
            }
            Self::Corr {
                quant,
                schema,
                adjust,
                model,
                method,
                geneset,
                output,
                matrix,
                modules,
            } => {
                *quant == QuantObservation::capture(config)
                    && *schema == config.metadata
                    && *adjust == config.corr.adjust
                    && *model == config.corr.model
                    && *method == config.corr.method.as_str()
                    && *geneset == config.corr.geneset.as_str()
                    && *output == config.corr.output.as_str()
                    && *matrix == config.corr.matrix
                    && *modules == config.corr.modules
            }
        }
    }
}
impl<P> AnalysisRequest<P> {
    pub fn configuration_observation(&self) -> Result<serde_json::Value> {
        Ok(serde_json::to_value(&self.policy)?)
    }
    pub(crate) fn verify_config(&self, config: &ProjectConfig) -> Result<()> {
        if let Some(policy) = &self.policy {
            config.validate()?;
            if !policy.matches(config) {
                return Err(stale_settings());
            }
        }
        Ok(())
    }
    pub fn verify_current_settings(&self, db: &Database, fence: &Fence<'_>) -> Result<()> {
        if self.policy.is_none() {
            return Ok(());
        }
        let (config, root) = db.catalog_config_with_root()?;
        self.verify_config(&config)?;
        self.verify_file_settings(db, &root, fence)
    }
    fn verify_file_settings(&self, db: &Database, root: &Path, fence: &Fence<'_>) -> Result<()> {
        let Some(policy) = &self.policy else {
            return Ok(());
        };
        db.verify_config_file(
            &root.join("rnaa.toml"),
            fence,
            "model schema or scientific settings changed on disk during analysis; retry with the current configuration",
            |base, disk| Ok(match (base, policy) {
                (Some(base), ObservedConfig::De { .. }) => ObservedConfig::de(base, &base.deseq2.design).matches(disk),
                (Some(base), ObservedConfig::Corr { .. }) => ObservedConfig::corr(base).matches(disk),
                (None, policy) => policy.matches(disk),
            }),
        )
    }
}

fn stale_settings() -> anyhow::Error {
    Condition::InputChanged.with_message(
        "model schema or scientific settings changed during analysis; retry with the current configuration",
    )
}

/// Keep the selected models in the catalog until the next result is published.
pub struct PendingSettings(ObservedConfig);

impl PendingSettings {
    pub fn begin_de(db: &Database, config: &ProjectConfig) -> Result<Self> {
        Self::begin(db, config, |config| {
            ObservedConfig::de(config, &config.deseq2.design)
        })
    }

    pub fn begin_corr(db: &Database, config: &ProjectConfig) -> Result<Self> {
        Self::begin(db, config, ObservedConfig::corr)
    }

    fn begin(
        db: &Database,
        config: &ProjectConfig,
        observe: impl FnOnce(&ProjectConfig) -> ObservedConfig,
    ) -> Result<Self> {
        db.atomic(|db| {
            let saved = db.catalog_config()?;
            let source = ProjectConfig {
                deseq2: saved.deseq2,
                corr: saved.corr,
                ..config.clone()
            };
            db.set_project_config(&source)?;
            Ok(Self(observe(&source)))
        })
    }

    fn effective_config<P>(
        &self,
        db: &Database,
        config: &ProjectConfig,
        request: &AnalysisRequest<P>,
    ) -> Result<(ProjectConfig, PathBuf)> {
        let (mut current, root) = db.catalog_config_with_root()?;
        if !self.0.matches(&current) {
            return Err(stale_settings());
        }
        match self.0 {
            ObservedConfig::De { .. } => current.deseq2.clone_from(&config.deseq2),
            ObservedConfig::Corr { .. } => current.corr.clone_from(&config.corr),
        }
        request.verify_config(&current)?;
        Ok((current, root))
    }

    pub fn verify_current<P>(
        &self,
        db: &Database,
        config: &ProjectConfig,
        request: &AnalysisRequest<P>,
        fence: &Fence<'_>,
    ) -> Result<()> {
        let (_, root) = self.effective_config(db, config, request)?;
        request.verify_file_settings(db, &root, fence)
    }

    /// The caller supplies the transaction selecting the result generation.
    pub fn publish<P>(
        &self,
        db: &Database,
        config: &ProjectConfig,
        request: &AnalysisRequest<P>,
    ) -> Result<()> {
        let (config, _) = self.effective_config(db, config, request)?;
        db.set_project_config(&config)
    }
}

#[cfg(test)]
mod tests;
