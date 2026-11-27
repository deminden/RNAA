//! Check recorded model designs against the current biological-sample metadata.
use super::{ObservedConfig, ProjectCtx, Validation, inspection::SelectedArtifacts};
use anyhow::{Context, Result, bail};
use rnaa_stages::corr::{CorrelationHeaderPlan, CorrelationInput, MetadataInputPlan};
use rnaa_stages::{analysis_request::DeOptions, design::DesignContract};
use rnaa_storage::{
    Fence, ManifestArtifact, ProjectConfig, RunRecord,
    error::Condition,
    generations::{GenerationHead, OutputGroup},
};
use std::{
    borrow::Cow,
    collections::BTreeSet,
    path::{Path, PathBuf},
};

pub(super) type CorrelationMetadata<'a> = (Cow<'a, Path>, Option<ManifestArtifact>);

enum Model {
    De(DeOptions),
    Corr {
        model: CorrelationModel,
        matrix: ManifestArtifact,
    },
}

#[derive(serde::Deserialize)]
struct CorrelationModel {
    adjust: String,
    model: Option<String>,
    #[serde(with = "rnaa_stages::design::scientific::optional")]
    design_contract: Option<DesignContract>,
}

#[derive(serde::Serialize)]
pub(super) struct Proof<'a> {
    de_checked: bool,
    correlation_checked: bool,
    samplesheet_sha256: &'a str,
    full_freshness: bool,
}

pub(super) struct Guard {
    _scratch: tempfile::TempDir,
    sample_sheet: PathBuf,
    runs: Vec<RunRecord>,
    external: Option<ExternalInputs>,
    source: ManifestArtifact,
    filtered: MetadataInputPlan,
    models: Vec<Model>,
    validation: Validation,
    has_de: bool,
    has_corr: bool,
}

#[derive(serde::Serialize)]
pub(super) struct ExternalInputs {
    pub header: CorrelationHeaderPlan,
    pub metadata: MetadataInputPlan,
    pub model_memory: u64,
    pub filtered_memory: u64,
    pub filtered_output: u64,
}

fn design_settings_match(
    expected: &ProjectConfig,
    current: &ProjectConfig,
    has_de: bool,
    has_corr: bool,
) -> bool {
    expected.metadata == current.metadata
        && (!has_de || expected.deseq2 == current.deseq2)
        && (!has_corr
            || (expected.corr.adjust == current.corr.adjust
                && expected.corr.matrix.as_deref().map(Path::as_os_str)
                    == current.corr.matrix.as_deref().map(Path::as_os_str)
                && (expected.corr.adjust == rnaa_storage::config::Adjustment::None
                    || expected.corr.model == current.corr.model)))
}

impl Guard {
    pub(super) fn external_matrix(&self) -> Result<&ManifestArtifact> {
        self.external
            .as_ref()
            .map(|external| external.header.source())
            .context("external matrix was not admitted")
    }

    pub(super) fn model_limit(
        &self,
        configured: u64,
    ) -> rnaa_stages::design::CorrelationModelLimits {
        rnaa_stages::design::CorrelationModelLimits {
            max_expansion_bytes: self
                .external
                .as_ref()
                .map_or(configured, |input| configured.min(input.model_memory)),
        }
    }

    pub(super) fn filtered(&self) -> &MetadataInputPlan {
        &self.filtered
    }

    pub(super) fn runs(&self) -> &[RunRecord] {
        &self.runs
    }

    pub(super) fn correlation_metadata(
        &self,
        ctx: ProjectCtx<'_>,
        fence: &Fence<'_>,
    ) -> Result<CorrelationMetadata<'_>> {
        let config = ctx.config;
        if config.corr.matrix.is_some() {
            let input = self
                .external
                .as_ref()
                .context("external matrix was not admitted")?;
            let header = &input.header;
            let columns = header.samples(header.memory_bytes(), fence)?;
            let staging = self._scratch.path().join("custom");
            std::fs::create_dir_all(&staging)?;
            let custom = crate::analysis::custom_matrix::prepare_checked(
                ctx,
                &self.runs,
                &columns,
                &staging,
                &input.metadata,
                crate::analysis::custom_matrix::Limits {
                    output_bytes: input.filtered_output,
                    memory_bytes: input.filtered_memory,
                },
                fence,
            )?;
            return Ok((Cow::Owned(custom.sheet), Some(custom.source)));
        }
        let formula = if config.corr.adjust == rnaa_storage::config::Adjustment::None {
            "~ 1"
        } else {
            &config.corr.model
        };
        let plan = self
            .filtered
            .sample_plan_checked(formula, &[], &config.metadata, fence)?;
        plan.write_sheet_checked(&self.sample_sheet, None, fence)?;
        Ok((Cow::Borrowed(&self.sample_sheet), None))
    }

    pub(super) fn capture(
        ctx: ProjectCtx<'_>,
        heads: &[GenerationHead],
        selected: &SelectedArtifacts,
        eligible: &BTreeSet<String>,
        (external, samplesheet_bytes): (Option<ExternalInputs>, u64),
        validation: Validation,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        let ProjectCtx { paths, db, .. } = ctx;
        let runs = db
            .list_active_runs_for_progress()?
            .into_iter()
            .filter(|run| eligible.contains(&run.run_accession))
            .collect::<Vec<_>>();
        if runs.is_empty() {
            bail!("no currently eligible quantified runs for design validation");
        }
        let scratch = tempfile::Builder::new()
            .prefix("rnaa-export-design-")
            .tempdir_in(&paths.support_dir)?;
        let filtered = scratch.path().join("filtered.tsv");
        let (source, filtered) =
            crate::analysis::inputs::write_filtered_deseq2_samplesheet_checked(
                paths,
                &runs,
                &filtered,
                Some(samplesheet_bytes),
                fence,
            )?;
        let mut models = Vec::new();
        let mut has_de = false;
        let mut has_corr = false;
        for head in heads {
            fence.poll()?;
            let parameters = || -> Result<_> {
                Ok(db.scientific_request(&head.request_sha256)?
                    .context("selected generation lacks a verified scientific request; cannot check current design")?
                    .parameters)
            };
            match head.output_group {
                OutputGroup::De => {
                    has_de = true;
                    // Full request reconstruction also fits and checks this design.
                    if validation == Validation::Design {
                        models.push(Model::De(
                            serde_json::from_value(parameters()?)
                                .context("invalid recorded DE design")?,
                        ));
                    }
                }
                OutputGroup::Corr => {
                    has_corr = true;
                    let model = serde_json::from_value(parameters()?)
                        .context("invalid recorded correlation design")?;
                    let matrices = selected.files.iter().filter(|file| {
                        selected.heads[file.owner].generation_id == head.generation_id
                            && !file.is_provenance()
                            && file.source.kind == "ADJUSTED_MATRIX"
                            && Path::new(&file.source.path)
                                .file_name()
                                .is_some_and(|name| name == "adjusted_matrix.h5")
                    });
                    let matrix = &rnaa_runtime::exactly_one(matrices)
                        .context(
                            "correlation design validation requires exactly one adjusted matrix",
                        )?
                        .source;
                    models.push(Model::Corr {
                        model,
                        matrix: matrix.clone(),
                    });
                }
                _ => bail!("unsupported output group for design validation"),
            }
        }
        let sample_sheet = scratch.path().join("samples.tsv");
        Ok(Self {
            _scratch: scratch,
            sample_sheet,
            runs,
            external,
            source,
            filtered,
            models,
            validation,
            has_de,
            has_corr,
        })
    }

    pub(super) fn verify_config(&self, observed: &ObservedConfig<'_>) -> Result<()> {
        observed.verify_settings(
            |expected, current| {
                design_settings_match(expected, current, self.has_de, self.has_corr)
            },
            [
                "model configuration changed during export",
                "model configuration changed on disk during export",
            ],
        )
    }

    pub(super) fn verify_current(
        &self,
        ctx: ProjectCtx<'_>,
        observed: &ObservedConfig<'_>,
        fence: &Fence<'_>,
    ) -> Result<()> {
        let config = ctx.config;
        self.verify_config(observed)?;
        self.verify_sources(fence)?;
        for model in &self.models {
            match model {
                Model::De(options) => {
                    if !options
                        .matches_metadata_checked(&self.filtered, config, fence)
                        .context("current DE design or metadata is invalid")?
                    {
                        return Err(Condition::InputChanged.with_message("selected DE generation does not match current design or used sample metadata"));
                    }
                }
                Model::Corr { model, matrix } => {
                    self.verify_correlation_model(ctx, model, matrix, fence)?;
                }
            }
        }
        Ok(())
    }

    fn verify_correlation_model(
        &self,
        ctx: ProjectCtx<'_>,
        model: &CorrelationModel,
        matrix: &ManifestArtifact,
        fence: &Fence<'_>,
    ) -> Result<()> {
        let config = ctx.config;
        if model.adjust != config.corr.adjust.as_str() {
            return Err(Condition::InputChanged
                .with_message("selected correlation adjustment does not match current settings"));
        }
        let expected = match (
            model.adjust.as_str(),
            model.model.as_deref(),
            &model.design_contract,
        ) {
            ("none", None, None) => return Ok(()),
            ("residualize", Some(formula), Some(design)) if formula == config.corr.model => design,
            _ => {
                return Err(Condition::InputChanged.with_message(
                    "selected correlation generation does not match current model settings",
                ));
            }
        };
        if self.validation == Validation::Current {
            // The request check fits this model from the original input. Check that
            // its samples also describe the published adjusted matrix.
            if !rnaa_stages::matrix_io::verified_columns_match(matrix, &expected.samples, fence)? {
                return Err(Condition::InputChanged.with_message(
                    "selected adjusted matrix samples differ from the recorded correlation design",
                ));
            }
            return Ok(());
        }
        let (sheet, custom_source) = self.correlation_metadata(ctx, fence)?;
        let limits = self.model_limit(
            rnaa_stages::design::CorrelationModelLimits::default().max_expansion_bytes,
        );
        let plan = rnaa_stages::corr::preflight_model_inputs(
            CorrelationInput::Verified(matrix.clone()),
            &sheet,
            fence,
        )?;
        let actual = rnaa_stages::corr::prepare_residualization(
            &plan,
            &config.corr.model,
            &config.metadata,
            limits,
            fence,
        )?
        .contract;
        if let Some(source) = custom_source {
            source.require_current(fence, "sample metadata changed during design validation")?;
        }
        if !actual.same_model(expected) {
            return Err(Condition::InputChanged.with_message(
                "selected correlation generation does not match current design or used sample metadata",
            ));
        }
        Ok(())
    }

    pub(super) fn verify_sources(&self, fence: &Fence<'_>) -> Result<()> {
        self.source
            .require_current(fence, "sample metadata changed during design validation")?;
        if let Some(input) = &self.external {
            input
                .header
                .source()
                .require_current(fence, "external matrix changed during design validation")?;
        }
        Ok(())
    }

    pub(super) fn proof(&self) -> Proof<'_> {
        Proof {
            de_checked: self.has_de,
            correlation_checked: self.has_corr,
            samplesheet_sha256: &self.source.checksum,
            full_freshness: false,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn external_header_is_bounded_and_validates_sample_ids() -> Result<()> {
        use rnaa_stages::corr::CorrelationHeaderPlan;
        use rnaa_storage::error::condition;

        let temp = tempfile::tempdir()?;
        let matrix = temp.path().join("matrix.tsv");
        std::fs::write(
            &matrix,
            b"gene_id\t\"sample one\"\tsample-two\nG1\tnot-a-number\t2\n",
        )?;
        let fence = Fence::never();
        let bytes = std::fs::metadata(&matrix)?.len();
        let inspect = |bytes| {
            CorrelationHeaderPlan::capture_checked(
                CorrelationInput::Path {
                    path: &matrix,
                    admitted_bytes: Some(bytes),
                },
                &fence,
            )
        };
        let plan = inspect(bytes)?;
        assert_eq!(
            plan.samples(plan.memory_bytes(), &fence)?,
            ["sample one", "sample-two"]
        );
        let error = inspect(bytes - 1).unwrap_err();
        assert_eq!(condition(&error), Some(Condition::InputChanged));
        std::fs::write(&matrix, b"gene_id\tdup\tdup\nG1\t1\t2\n")?;
        let plan = CorrelationHeaderPlan::capture_checked(&matrix, &fence)?;
        let error = plan.samples(plan.memory_bytes(), &fence).unwrap_err();
        assert_eq!(condition(&error), Some(Condition::InvalidInput));
        Ok(())
    }

    #[test]
    fn correlation_design_projection_tracks_external_matrix_selection() {
        let before = ProjectConfig::default();
        let mut config = before.clone();
        config.corr.matrix = Some("other.tsv".into());
        assert!(!design_settings_match(&before, &config, false, true));
        assert!(design_settings_match(&before, &config, true, false));
    }
}
