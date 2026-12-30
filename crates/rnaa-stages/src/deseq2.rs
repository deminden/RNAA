mod manifest;
pub use manifest::*;
use std::borrow::Cow;
use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};
use rnaa_analysis::deseq2::{fitting, results};
use rnaa_analysis::design::{DesignContract, ResolvedContrast, confounding};
use rnaa_storage::Fence;
use rnaa_storage::config::{
    CountMode, Deseq2Config, LfcShrinkage, ProjectConfig, Transform, WaldThreshold,
};
use rnaa_storage::generations::Generation;
use rnaa_storage::manifest::{ManifestArtifact, StageManifest};
use rnaa_storage::model::{ArtifactKind, StageOutput};
use rnaa_storage::paths::ProjectPaths;
use rnaa_storage::util::{now_rfc3339, write_json_pretty_fenced};
use rsdeseq2::{
    core::DeseqFit,
    matrix::{CountMatrix, RowMajorMatrix},
    prelude::DeseqBuilder,
    results::DeseqResults,
};
use serde::{Deserialize, Serialize};

use crate::tximport::{
    IMPORT_ALGORITHM_VERSION, ImportDiagnostics, ImportedCounts, QuantifiedSample, RunAbundance,
    complete_length_offsets, import_kallisto_abundances,
};
use crate::{
    analysis_request::{AnalysisRequest, DeOptions, required_input},
    corr::MetadataInputPlan,
};
pub mod cohort_qc;
pub mod isoforms;
mod matrices;
mod output;
mod sex_markers;
mod tables;
mod unique;
use output::read_annotation;
use tables::{write_results, write_size_factors};
/// Fitting policy changes invalidate normalization/DE requests as well as results.
pub const DE_ALGORITHM_VERSION: u32 = 12;
pub const DISPERSION_FIT_POLICY: &str = "parametric_with_deseq2_local_fallback_v1";

/// One DE fit and the input witnesses that authorize it.
pub struct DeseqJob<'a> {
    pub project_id: &'a str,
    pub reference: &'a rnaa_storage::ReferenceBundle,
    pub request: &'a AnalysisRequest<DeOptions>,
    pub metadata: &'a MetadataInputPlan,
    /// Execution workers, with a minimum of one.
    pub threads: usize,
    /// Memory admitted for the gene-level fit.
    pub memory_bytes: u64,
}

/// Whether a difference rests on samples that share the other factors' levels.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum Estimability {
    Direct,
    Indirect,
}

impl Estimability {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Direct => "direct",
            Self::Indirect => "indirect",
        }
    }
}

fn estimability(design: &DesignContract, contrast: &ResolvedContrast) -> Estimability {
    let levels = [contrast.numerator.as_str(), &contrast.denominator];
    match confounding::indirect(&design.metadata, &contrast.factor, levels) {
        Some(_) => Estimability::Indirect,
        None => Estimability::Direct,
    }
}

/// Test one contrast of a fit, with the likelihood ratio if it has one.
fn contrast_results(
    fit: &DeseqFit,
    counts: &CountMatrix,
    contrast: &ResolvedContrast,
    config: &Deseq2Config,
) -> Result<DeseqResults> {
    let levels = rsdeseq2::contrasts::FactorLevelContrast {
        factor: &contrast.factor,
        numerator: &contrast.numerator,
        denominator: &contrast.denominator,
        // Keep the fitted coding and character-contrast all-zero handling.
        reference: None,
        sample_levels: &contrast.sample_levels,
    };
    let names = counts.gene_names();
    if fit.lrt.is_some() {
        fit.lrt_results_factor_level_contrast(counts, levels, names)
    } else {
        let wald = results::wald_options(config.wald_threshold);
        fit.wald_results_factor_level_contrast_with_options(counts, levels, names, &wald)
    }
    .with_context(|| format!("failed to assemble contrast {}", contrast.name))
}

struct CountInputs {
    counts: CountMatrix,
    length_factors: Option<Vec<f64>>,
    diagnostics: Vec<ImportDiagnostics>,
}

impl DeseqJob<'_> {
    /// Bind consumed abundance bytes to the owned request before numerical import.
    /// Protect completed outputs when writing into an owned generation.
    pub fn run(
        &self,
        paths: &ProjectPaths,
        config: &ProjectConfig,
        generation: Option<&Generation>,
        fence: &Fence<'_>,
        mut admit: impl FnMut(u64) -> Result<()>,
    ) -> Result<(Vec<StageOutput>, Vec<ManifestArtifact>)> {
        let reference = self.reference;
        let options = &self.request.request.parameters;
        let design = &options.design_contract;
        let inputs = &self.request.inputs;
        let reduced = config
            .deseq2
            .reduced_design_for(&self.request.request.stage);
        fence.poll()?;
        self.request.verify_config(config)?;
        let started_at = now_rfc3339();
        let measurement = rnaa_runtime::metrics::Measurement::start();
        let de_dir = paths.de_project_dir(self.project_id);
        fs::create_dir_all(&de_dir)
            .with_context(|| format!("failed to create {}", de_dir.display()))?;
        let design_path = de_dir.join("model_design.json");
        let sample_plan = write_verified_design(self, config, &design_path, fence)?;
        let CountInputs {
            counts,
            length_factors,
            diagnostics,
        } = self.import_counts(&sample_plan, config, fence)?;
        fence.check_now()?;
        let sample_metadata_path = de_dir.join("sample_metadata.tsv");
        sample_plan.write_sheet_checked(&sample_metadata_path, None, fence)?;
        let keep_outliers = !config.deseq2.outlier_replacement;
        let (mut fit, imported_size_factors) = self.fit(
            &counts,
            length_factors,
            design,
            (reduced, keep_outliers),
            fence,
        )?;
        fence.poll()?;
        let annotation = reference
            .gene_annotation_path
            .as_ref()
            .map(|path| {
                let source = required_input(inputs, "ANNOTATION")?;
                if Path::new(&source.path) != path {
                    bail!("DE annotation path differs from its frozen witness");
                }
                read_annotation(source, fence)
            })
            .transpose()?
            .unwrap_or_default();
        let fitted = Fitted {
            fit: &fit.model,
            counts: &counts,
            annotation: &annotation,
            replacement: &fit.replacement,
        };
        let qc = cohort_qc::Cohort {
            plan: &sample_plan,
            design: &design.metadata,
            contrasts: &options.contrasts,
            sex_markers: sex_markers::assess(&sample_plan, reference, &counts, &annotation, fence)?,
        };
        let (matrices, cohort_qc) =
            fitted.write_matrices(&de_dir, imported_size_factors.as_deref(), qc, fence)?;
        let mut outputs = vec![
            (ArtifactKind::Samplesheet, sample_metadata_path),
            (ArtifactKind::Manifest, design_path),
        ];
        outputs.extend(matrices);
        outputs.extend(unique::write_matrices(
            inputs,
            &sample_plan,
            &counts,
            &annotation,
            &de_dir,
            self.threads,
            fence,
        )?);
        let mut screening = options.stagewise().then(isoforms::Screening::default);
        let (result_policies, results) = fitted.write_contrasts(
            &de_dir,
            (design, &config.deseq2),
            fit.default_lrt.take(),
            fence,
            &mut admit,
            screening.as_mut(),
        )?;
        outputs.extend(
            results
                .into_iter()
                .map(|path| (ArtifactKind::DeTable, path)),
        );
        let genes = counts.n_genes() as u64;
        let samples = counts
            .sample_names()
            .context("missing imported sample IDs")?
            .to_vec();
        let fit = FitRecord::of(fit);
        let isoforms = if options.isoforms() {
            // The largest matrices go before the larger ones of the transcripts.
            drop(counts);
            let (tables, summary) = isoforms::analyse(
                self,
                isoforms::Cohort {
                    samples: &abundance_groups(&sample_plan, inputs)?,
                    design,
                    config: &config.deseq2,
                    annotation: &annotation,
                    screening: screening.as_ref(),
                },
                &de_dir,
                fence,
                &mut admit,
            )
            .map_err(isoforms::failure)?;
            outputs.extend(tables);
            Some(summary)
        } else {
            None
        };
        let manifest = producer_manifest(ManifestParts {
            job: self,
            started_at,
            config,
            sample_plan: &sample_plan,
            has_length_offsets: imported_size_factors.is_some(),
            fit: &fit,
            reduced_design: reduced,
            result_policies: &result_policies,
            cohort_qc: &cohort_qc,
            isoforms,
            genes,
            samples: &samples,
            import_diagnostics: &diagnostics,
        })?;
        self.publish_outputs(
            outputs,
            manifest,
            generation,
            &de_dir.join("deseq2_manifest.json"),
            &measurement,
            fence,
        )
    }

    fn publish_outputs(
        &self,
        mut outputs: Vec<StageOutput>,
        mut manifest: StageManifest,
        generation: Option<&Generation>,
        path: &Path,
        measurement: &rnaa_runtime::metrics::Measurement,
        fence: &Fence<'_>,
    ) -> Result<(Vec<StageOutput>, Vec<ManifestArtifact>)> {
        if let Some(generation) = generation {
            generation
                .protect_payload_files(outputs.iter().map(|(_, path)| path.as_path()), fence)?;
        }
        let mut witnesses = outputs
            .iter()
            .map(|(_, path)| {
                let witness = ManifestArtifact::snapshot_checked("ANALYSIS_OUTPUT", path, fence)?;
                Ok((path.clone(), witness))
            })
            .collect::<Result<BTreeMap<_, _>>>()?;
        manifest.set_execution_metrics(measurement)?;
        self.request.write_manifest(
            manifest,
            &mut outputs,
            &mut witnesses,
            ("ANALYSIS_MANIFEST", path),
            None,
            fence,
        )?;
        Ok((outputs, witnesses.into_values().collect()))
    }

    fn import_counts(
        &self,
        sample_plan: &crate::sample_plan::SamplePlan,
        config: &ProjectConfig,
        fence: &Fence<'_>,
    ) -> Result<CountInputs> {
        let inputs = &self.request.inputs;
        let mapping = required_input(inputs, "TX2GENE")?;
        if mapping.path() != self.reference.tx2gene_path {
            return Err(rnaa_storage::error::Condition::InputChanged
                .with_message("transcript-to-gene mapping differs from its frozen witness"));
        }
        let groups = abundance_groups(sample_plan, inputs)?;
        let _import_phase = rnaa_runtime::metrics::phase("de.import");
        // Samples are decoded in parallel within the stage's CPU budget.
        let import_pool = rayon::ThreadPoolBuilder::new()
            .num_threads(self.threads.max(1))
            .build()?;
        let ImportedCounts {
            gene_ids,
            sample_ids,
            counts,
            normalization_factors,
            diagnostics,
        } = import_pool.install(|| {
            import_kallisto_abundances(&groups, mapping, config.deseq2.counts_from_abundance, fence)
        })?;
        let counts = CountMatrix::from_row_major_u32_with_names(
            gene_ids.len(),
            sample_ids.len(),
            counts,
            Some(gene_ids),
            Some(sample_ids),
        )?;
        Ok(CountInputs {
            counts,
            length_factors: normalization_factors,
            diagnostics,
        })
    }

    /// Fit the model, with tximport's length offsets when the count mode
    /// supplies them; returns the fit and the size factors to report.
    fn fit(
        &self,
        counts: &CountMatrix,
        length_factors: Option<Vec<f64>>,
        design: &DesignContract,
        (reduced, keep_outliers): (Option<&str>, bool),
        fence: &Fence<'_>,
    ) -> Result<(fitting::Fit, Option<Vec<f64>>)> {
        let mut builder = DeseqBuilder::new().threads(self.threads.max(1));
        let mut imported_size_factors = None;
        if let Some(mut values) = length_factors {
            // DESeq2 combines tximport's gene/sample length correction with
            // sample size factors; rsdeseq2 correctly treats a supplied
            // normalization matrix as the complete offset matrix.
            let size_factors =
                complete_length_offsets(counts.as_slice(), &mut values, counts.n_samples())?;
            let factors =
                RowMajorMatrix::from_row_major(counts.n_genes(), counts.n_samples(), values)?;
            builder = builder.normalization_factors(factors);
            imported_size_factors = Some(size_factors);
        }
        let builder = builder.try_model_frame(design.model_frame_checked(fence)?)?;
        let fit_phase = rnaa_runtime::metrics::phase("de.fit");
        let outliers = match keep_outliers {
            true => fitting::Outliers::Keep,
            false => fitting::Outliers::Replace,
        };
        let fit = fitting::fit_formula(&builder, counts, design, reduced, outliers).with_context(
            || {
                format!(
                    "rsdeseq2 fit failed for {} genes, {} samples, and {} design coefficients",
                    counts.n_genes(),
                    counts.n_samples(),
                    design.coefficient_names.len()
                )
            },
        )?;
        drop(fit_phase);
        Ok((fit, imported_size_factors))
    }
}

/// Verify the sample sheet and publish the model prepared before admission.
fn write_verified_design(
    job: &DeseqJob<'_>,
    config: &ProjectConfig,
    path: &Path,
    fence: &Fence<'_>,
) -> Result<crate::sample_plan::SamplePlan> {
    let options = &job.request.request.parameters;
    let expected = required_input(&job.request.inputs, "SAMPLESHEET")?;
    let plan = job.metadata.for_copy(expected)?.sample_plan_checked(
        &options.design,
        &options.contrasts,
        &config.metadata,
        fence,
    )?;
    if plan.membership() != options.sample_plan {
        return Err(rnaa_storage::error::Condition::InputChanged
            .with_message("DE sample membership differs from the frozen request"));
    }
    write_json_pretty_fenced(
        path,
        &options.design_contract.contract_view(&config.metadata),
        None,
        fence,
    )?;
    Ok(plan)
}

/// Each sample's runs and their abundance payloads, which must be non-empty.
fn abundance_groups<'a>(
    sample_plan: &crate::sample_plan::SamplePlan,
    inputs: &'a [ManifestArtifact],
) -> Result<Vec<QuantifiedSample<'a>>> {
    let mut files = BTreeMap::new();
    for source in inputs {
        if let Some(run) = source.kind.strip_prefix("ABUNDANCE:")
            && files.insert(run, source).is_some()
        {
            bail!("DE request has ambiguous abundance witnesses for run '{run}'");
        }
    }
    sample_plan
        .samples
        .iter()
        .map(|sample| {
            let runs = sample
                .runs
                .iter()
                .map(|run| {
                    let source = files.get(run.as_str()).with_context(|| {
                        format!("DE request lacks an abundance witness for run '{run}'")
                    })?;
                    if source.bytes == 0 {
                        bail!(
                            "quant abundance payload is empty for run '{run}' at {}",
                            source.path
                        );
                    }
                    Ok(RunAbundance {
                        run_id: run.clone(),
                        input: Cow::Borrowed(source),
                    })
                })
                .collect::<Result<_>>()?;
            Ok(QuantifiedSample {
                sample_id: sample.sample_id.clone(),
                runs,
            })
        })
        .collect::<Result<Vec<_>>>()
}

/// Numerical matrix and size-factor output files shared by fitting and reuse.
pub const MATRIX_OUTPUTS: [(ArtifactKind, &str); 4] = [
    (ArtifactKind::Counts, "gene_counts.h5"),
    (ArtifactKind::NormalizedCounts, "gene_norm_counts.h5"),
    (ArtifactKind::Vst, "vst.h5"),
    (ArtifactKind::SizeFactors, "size_factors.h5"),
];

/// Fragments of one gene only, by library orientation. Written when all runs
/// were quantified with unique counts.
pub const UNIQUE_OUTPUTS: [(ArtifactKind, &str); 2] = [
    (ArtifactKind::UniqueForward, "unique_forward.h5"),
    (ArtifactKind::UniqueReverse, "unique_reverse.h5"),
];

pub fn contrast_filename(name: &str) -> String {
    format!("de_{name}.h5")
}

struct Fitted<'a> {
    fit: &'a DeseqFit,
    counts: &'a CountMatrix,
    annotation: &'a output::Annotation,
    replacement: &'a fitting::Replacement,
}

impl Fitted<'_> {
    /// Write raw, normalised and transformed counts and the size factors.
    fn write_matrices(
        &self,
        de_dir: &Path,
        imported_size_factors: Option<&[f64]>,
        cohort: cohort_qc::Cohort<'_>,
        fence: &Fence<'_>,
    ) -> Result<([StageOutput; 4], cohort_qc::CohortQc)> {
        let Self {
            fit,
            counts,
            annotation,
            ..
        } = *self;
        let outputs = MATRIX_OUTPUTS.map(|(kind, name)| (kind, de_dir.join(name)));
        let [
            (_, raw_path),
            (_, norm_path),
            (_, vst_path),
            (_, size_factors_path),
        ] = &outputs;
        let samples = counts
            .sample_names()
            .context("missing imported sample IDs")?;
        let genes = counts.gene_names().context("missing imported gene IDs")?;
        let labels = matrices::Labels::new(genes, samples, annotation);
        labels.write(raw_path, counts.as_slice(), fence)?;
        let normalized = fit.normalized_counts(counts)?;
        labels.write(norm_path, normalized.as_slice(), fence)?;
        drop(normalized);
        let transformed = fit.vst(counts)?;
        labels.write(vst_path, transformed.as_slice(), fence)?;
        drop(labels);
        let qc = {
            let _phase = rnaa_runtime::metrics::phase("de.cohort_qc");
            cohort.summarize(transformed.as_slice(), fence)?
        };
        drop(transformed);
        write_size_factors(
            size_factors_path,
            samples,
            imported_size_factors.unwrap_or(&fit.size_factors),
            fence,
        )?;
        Ok((outputs, qc))
    }

    /// Write one result table per contrast; returns each one's result policy.
    fn write_contrasts<'p>(
        &self,
        de_dir: &Path,
        (design, config): (&'p DesignContract, &Deseq2Config),
        default_lrt: Option<DeseqResults>,
        fence: &Fence<'_>,
        mut admit_shrinkage: impl FnMut(u64) -> Result<()>,
        mut screening: Option<&mut isoforms::Screening>,
    ) -> Result<(BTreeMap<&'p str, RecordedContrast>, Vec<PathBuf>)> {
        let Self {
            fit,
            counts,
            annotation,
            replacement,
        } = *self;
        let mut outputs = Vec::new();
        let mut result_policies = BTreeMap::new();
        let mut write = |name: &'p str,
                         mut results: DeseqResults,
                         estimability: Option<Estimability>|
         -> Result<()> {
            let mut policy = results::finalize(
                &mut results,
                fit,
                counts,
                design,
                config.filter_alpha(),
                &replacement.new_all_zero_rows,
            )?;
            if let Some(method) = config.lfc_shrinkage {
                fence.poll()?;
                let _phase = rnaa_runtime::metrics::phase("de.shrinkage");
                policy.shrinkage_warnings =
                    results::shrink(&mut results, method, &mut admit_shrinkage)
                        .with_context(|| format!("ashr failed for contrast {name}"))?;
                for warning in &policy.shrinkage_warnings {
                    tracing::warn!(contrast = name, %warning, "ashr fold-change shrinkage");
                }
            }
            result_policies.insert(
                name,
                RecordedContrast {
                    estimability,
                    policy,
                },
            );
            if let Some(screening) = &mut screening {
                screening.add(name, &results.rows);
            }
            let result_path = de_dir.join(contrast_filename(name));
            let estimability = estimability.map(Estimability::as_str);
            write_results(&result_path, &results.rows, annotation, estimability, fence)?;
            outputs.push(result_path);
            Ok(())
        };
        if design.contrasts.is_empty() {
            if let Some(result) = default_lrt {
                write("lrt", result, None)?;
            }
        } else {
            drop(default_lrt);
            for contrast in &design.contrasts {
                let result = contrast_results(fit, counts, contrast, config)?;
                write(&contrast.name, result, Some(estimability(design, contrast)))?;
            }
        }
        Ok((result_policies, outputs))
    }
}
