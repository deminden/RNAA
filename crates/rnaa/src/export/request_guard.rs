//! Rebuild supported current scientific requests instead of inferring freshness.
use super::{ObservedConfig, cohort, design};
use crate::context::ProjectCtx;
use crate::ingest::quant::{CountInspection, count_validation_failure};
use anyhow::{Context, Result, bail};
use rnaa_analysis::design::CorrelationModelLimits;
use rnaa_ingest::quant::InputPolicy;
use rnaa_stages::{
    analysis_request::{CorrelationRequestInputs, DeModel, ModelPreparation},
    corr::CorrelationInput,
};
use rnaa_storage::{
    ContrastSpec, Database, Fence, ManifestArtifact, ReferenceBundle, RunRecord,
    error::Condition,
    generations::{GenerationHead, OutputGroup},
    references::ReferenceSelection,
};
use serde_json::Value;
use std::path::Path;

pub(super) struct Guard {
    heads: Vec<GenerationHead>,
    reference: ReferenceBundle,
    contrasts: Vec<ContrastSpec>,
    checks_de_contrasts: bool,
    external_matrix: bool,
}

fn sorted_contrasts(mut contrasts: Vec<ContrastSpec>) -> Vec<ContrastSpec> {
    contrasts.sort_by(|left, right| left.name.cmp(&right.name));
    contrasts
}

#[derive(serde::Deserialize)]
struct RecordedContrasts {
    contrasts: Vec<ContrastSpec>,
    #[serde(default)]
    isoforms: bool,
}

#[derive(serde::Serialize)]
pub(super) struct Proof<'a> {
    requests: Vec<RequestIdentity<'a>>,
    scope: &'static str,
    external_files_locked: bool,
    external_matrix: Option<ExternalMatrix>,
}

#[derive(serde::Serialize)]
struct RequestIdentity<'a> {
    output_group: OutputGroup,
    generation_id: &'a str,
    request_sha256: &'a str,
}

#[derive(serde::Serialize)]
struct ExternalMatrix {
    bytes_match_request: bool,
    upstream_provenance_verified: bool,
}

impl Guard {
    pub(super) fn capture(
        ctx: ProjectCtx<'_>,
        heads: &[GenerationHead],
        admission: &cohort::Admission,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        fence.poll()?;
        let ProjectCtx { paths, db, config } = ctx;
        let selected = admission.reference();
        let reference_paths = selected.generation.paths(paths)?;
        let reference = ReferenceBundle {
            id: selected.reference_id.clone(),
            organism: config.refs.organism.clone(),
            ensembl_release: config.refs.ensembl.clone(),
            cdna_path: selected.cdna.path.clone().into(),
            gtf_path: selected.gtf.path.clone().into(),
            kallisto_index_path: selected.index.path.clone().into(),
            tx2gene_path: selected.mapping.path.clone().into(),
            gene_annotation_path: Some(selected.annotation.path.clone().into()),
            manifest_path: reference_paths.manifest_path("refs", &selected.reference_id),
        };
        let checks_de_contrasts = heads
            .iter()
            .any(|head| head.output_group == OutputGroup::De && head.stage == "deseq2");
        let contrasts = if checks_de_contrasts {
            sorted_contrasts(db.list_contrasts()?)
        } else {
            Vec::new()
        };
        Ok(Self {
            heads: heads.to_vec(),
            reference,
            contrasts,
            checks_de_contrasts,
            external_matrix: config.corr.matrix.is_some()
                && heads
                    .iter()
                    .any(|head| head.output_group == OutputGroup::Corr),
        })
    }

    pub(super) fn verify_catalog(
        &self,
        db: &Database,
        config: &ObservedConfig<'_>,
        runs: Option<&[RunRecord]>,
    ) -> Result<()> {
        let (file, stored) = (config.effective, &config.catalog);
        let differing = [
            ("quant", file.quant != stored.quant),
            ("metadata", file.metadata != stored.metadata),
            ("deseq2", file.deseq2 != stored.deseq2),
            ("corr", file.corr != stored.corr),
            ("refs", file.refs != stored.refs),
        ]
        .into_iter()
        .filter(|(_, differs)| *differs)
        .map(|(section, _)| format!("[{section}]"))
        .collect::<Vec<_>>();
        if !differing.is_empty() {
            return Err(Condition::InputChanged.with_message(format!(
                "{} in rnaa.toml differs from the settings last used, for example because an \
                 option was given on the command line; set the same values in rnaa.toml, or \
                 rerun the command without the option",
                differing.join(", ")
            )));
        }
        config.verify_settings(
            |expected, current| {
                expected.quant == current.quant
                    && expected.download.prefer == current.download.prefer
                    && expected.metadata == current.metadata
                    && expected.deseq2 == current.deseq2
                    && expected.corr == current.corr
                    && expected.corr.matrix.as_deref().map(Path::as_os_str)
                        == current.corr.matrix.as_deref().map(Path::as_os_str)
                    && expected
                        .corr
                        .modules
                        .as_ref()
                        .map(|module| module.gmt_path.as_os_str())
                        == current
                            .corr
                            .modules
                            .as_ref()
                            .map(|module| module.gmt_path.as_os_str())
                    && expected.refs == current.refs
            },
            [
                "scientific configuration changed during current request validation",
                "scientific configuration changed on disk during current request validation",
            ],
        )?;
        if self.checks_de_contrasts && sorted_contrasts(db.list_contrasts()?) != self.contrasts {
            return Err(Condition::InputChanged
                .with_message("contrast selection changed during current request validation"));
        }
        for head in &self.heads {
            if db
                .generation_head(head.output_group, &head.subject)?
                .as_ref()
                != Some(head)
            {
                return Err(Condition::InputChanged.with_message(
                    "selected generation changed during current request validation",
                ));
            }
        }
        for run in runs.into_iter().flatten() {
            InputPolicy::InspectCounts.verify_catalog(db, run, config.effective)?;
        }
        Ok(())
    }

    fn validate_quant(
        project: ProjectCtx<'_>,
        selected: &ReferenceSelection,
        runs: &[RunRecord],
        fence: &Fence<'_>,
    ) -> Result<()> {
        let ProjectCtx { db, config, .. } = project;
        for run in runs {
            fence.poll()?;
            db.with_idle_run(&run.run_accession, |db| {
                InputPolicy::InspectCounts.verify_current(db, run, config, fence)?;
                if count_validation_failure(ProjectCtx { db, ..project }, selected,
                    run, CountInspection::CurrentExport, fence)?.is_some() {
                    return Err(Condition::InputChanged.with_message(format_args!(
                        "quantification for {} does not match current scientific inputs and settings", run.run_accession
                    )));
                }
                Ok(())
            })?.with_context(|| format!("run {} is busy; retry current request validation", run.run_accession))?;
        }
        Ok(())
    }

    pub(super) fn verify_current(
        &self,
        ctx: ProjectCtx<'_>,
        observed: &ObservedConfig<'_>,
        admission: &cohort::Admission,
        design: &design::Guard,
        fence: &Fence<'_>,
    ) -> Result<()> {
        fence.poll()?;
        let ProjectCtx { paths, db, config } = ctx;
        // The per-run check below verifies the same catalog policy under its
        // run lock, along with the disk settings and authenticated count files.
        self.verify_catalog(db, observed, None)?;
        Self::validate_quant(ctx, admission.reference(), design.runs(), fence)?;
        let de = self
            .heads
            .iter()
            .find(|head| head.output_group == OutputGroup::De);
        if let Some(head) = de {
            let current_paths = paths.with_count_paths(
                db,
                design.runs().iter().map(|run| run.run_accession.as_str()),
            )?;
            self.verify_de(
                ProjectCtx::new(&current_paths, db, config),
                (admission, design),
                head,
                fence,
            )?;
        }
        for head in self
            .heads
            .iter()
            .filter(|head| head.output_group == OutputGroup::Corr)
        {
            self.verify_corr(ctx, (admission, design), head, de, fence)?;
        }
        Ok(())
    }

    /// The selected DE generation is the one a current request would produce.
    fn verify_de(
        &self,
        ctx: ProjectCtx<'_>,
        (admission, design): (&cohort::Admission, &design::Guard),
        head: &GenerationHead,
        fence: &Fence<'_>,
    ) -> Result<()> {
        let ProjectCtx { paths, db, config } = ctx;
        let saved = db
            .scientific_request(&head.request_sha256)?
            .context("DE scientific request missing")?;
        let RecordedContrasts {
            contrasts,
            isoforms,
        } = serde_json::from_value(saved.parameters)
            .context("invalid recorded DE contrast selection")?;
        if head.stage == "deseq2" {
            let mut selected = contrasts.iter().collect::<Vec<_>>();
            selected.sort_by(|left, right| left.name.cmp(&right.name));
            if !selected.into_iter().eq(&self.contrasts) {
                return Err(Condition::InputChanged.with_message(
                    "selected DE generation does not match current contrast selection",
                ));
            }
        }
        if head.stage == "normalize" && !contrasts.is_empty() {
            bail!("normalization request unexpectedly contains contrasts");
        }
        let mut current = rnaa_stages::analysis_request::deseq_request_with_plan(
            paths,
            design.filtered(),
            DeModel {
                reference: &self.reference,
                contrasts: &contrasts,
                isoforms,
            },
            config,
            &head.stage,
            fence,
        )?;
        admission.verify_request(&mut current, db, head, fence)
    }

    /// The selected correlation generation is the one a current request would
    /// produce, from the configured external matrix or the selected DE VST.
    fn verify_corr(
        &self,
        ctx: ProjectCtx<'_>,
        (admission, design): (&cohort::Admission, &design::Guard),
        head: &GenerationHead,
        de: Option<&GenerationHead>,
        fence: &Fence<'_>,
    ) -> Result<()> {
        let ProjectCtx { db, config, .. } = ctx;
        let saved = db
            .scientific_request(&head.request_sha256)?
            .context("correlation scientific request missing")?;
        let recorded_modules = saved
            .parameters
            .get("modules")
            .context("correlation module settings missing")?;
        let modules = config.corr.modules.as_ref();
        if recorded_modules.is_null() != modules.is_none() {
            return Err(Condition::InputChanged.with_message(
                "current module-analysis settings do not match the selected result",
            ));
        }
        let matrix = if config.corr.matrix.is_some() {
            design.external_matrix()?.clone()
        } else {
            selected_de_matrix(
                db,
                &saved,
                de.context("current request validation requires a selected DE matrix")?,
            )?
        };
        let (sheet, custom_source) = design.correlation_metadata(ctx, fence)?;
        let inputs = CorrelationRequestInputs::capture_checked(
            CorrelationInput::Verified(&matrix),
            &sheet,
            self.reference.gene_annotation_path.as_deref(),
            config,
            modules,
            fence,
        )?;
        let preparation = if custom_source.is_some() && inputs.model_inputs().is_some() {
            let configured = CorrelationModelLimits::from_mebibytes(config.corr.max_memory_mb)?;
            ModelPreparation::Limited(design.model_limit(configured.max_expansion_bytes))
        } else {
            ModelPreparation::Configured
        };
        let mut current = inputs.prepare_checked(config, modules, preparation, fence)?;
        if let Some(source) = custom_source {
            crate::analysis::inputs::bind_metadata(&mut current, &source);
        }
        admission.verify_request(&mut current, db, head, fence)
    }

    pub(super) fn proof(&self) -> Proof<'_> {
        Proof {
            requests: self
                .heads
                .iter()
                .map(|head| RequestIdentity {
                    output_group: head.output_group,
                    generation_id: &head.generation_id,
                    request_sha256: &head.request_sha256,
                })
                .collect(),
            scope: "current supported DE and correlation requests",
            external_files_locked: false,
            external_matrix: self.external_matrix.then_some(ExternalMatrix {
                bytes_match_request: true,
                upstream_provenance_verified: false,
            }),
        }
    }
}

/// The selected DE VST matrix, which must be the correlation's recorded input.
fn selected_de_matrix(
    db: &Database,
    saved: &rnaa_storage::fingerprint::StageRequest<Value>,
    producer: &GenerationHead,
) -> Result<ManifestArtifact> {
    let candidates = db
        .generation_output_artifacts(producer)?
        .into_iter()
        .filter(super::is_native_vst);
    let matrix = rnaa_runtime::exactly_one(candidates)
        .context("current request validation requires exactly one selected DE VST matrix")?;
    if super::recorded_matrix(&saved.inputs, &matrix).is_none_or(|input| {
        Some(input.name.as_str())
            != Path::new(&matrix.path)
                .file_name()
                .and_then(|name| name.to_str())
    }) {
        return Err(Condition::InputChanged
            .with_message("selected correlation input does not match the current DE matrix"));
    }
    Ok(matrix)
}
