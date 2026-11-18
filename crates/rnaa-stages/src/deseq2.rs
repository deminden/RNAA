use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use anyhow::{Context, Result, bail};
use rnaa_core::config::ProjectConfig;
use rnaa_core::manifest::{ManifestArtifact, StageManifest};
use rnaa_core::paths::ProjectPaths;
use rnaa_core::util::{compute_sha256, file_size, now_rfc3339, write_json_pretty};
use rsdeseq2::prelude::{CountMatrix, DeseqBuilder, RowMajorMatrix};
use serde_json::json;

use crate::tximport::{
    IMPORT_ALGORITHM_VERSION, QuantifiedSample, RunAbundance, complete_length_offsets,
    import_grouped_kallisto_abundances_with_sources_checked,
};
mod fitting;
mod matrices;
mod output;
mod results;
mod tables;
use output::read_annotation;
use tables::{write_results, write_size_factors};
/// Fitting policy changes invalidate normalization/DE requests as well as results.
pub const DE_ALGORITHM_VERSION: u32 = 7;
pub const DISPERSION_FIT_POLICY: &str = "parametric_with_deseq2_local_fallback_v1";

/// Runs import, DESeq2 fitting and output. rsdeseq2 results are identical for
/// every thread count (checked on the identity fixture and a 24-sample by
/// 10,000-gene cohort at 1 and 8 threads), so threads are an execution detail.
#[derive(Debug, Clone)]
pub struct RustDeseq2Runner {
    threads: usize,
}

impl Default for RustDeseq2Runner {
    fn default() -> Self {
        Self { threads: 1 }
    }
}

/// One DE fit: the project it writes under, its filtered sample sheet, the
/// model, and the frozen request's input witnesses when there is one.
#[derive(Clone, Copy)]
pub struct DeseqJob<'a> {
    pub project_id: &'a str,
    pub samplesheet: &'a Path,
    pub model: crate::analysis_request::DeModel<'a>,
    pub inputs: Option<&'a [ManifestArtifact]>,
}

impl RustDeseq2Runner {
    /// Fit with up to `threads` worker threads (at least one).
    pub fn with_threads(threads: usize) -> Self {
        Self {
            threads: threads.max(1),
        }
    }

    /// Bind consumed abundance bytes to the owned request before numerical import.
    pub fn deseq2_checked(
        &self,
        job: DeseqJob<'_>,
        paths: &ProjectPaths,
        config: &ProjectConfig,
        check: &(impl Fn() -> Result<()> + Sync),
    ) -> Result<Vec<PathBuf>> {
        self.deseq2_with_sources_checked(
            job,
            paths,
            config,
            &crate::abundance_source::OriginalAbundanceSources,
            check,
        )
    }

    /// Consume original or genuinely pinned converted abundance while keeping
    /// the scientific request's original witnesses and numerical import policy.
    pub fn deseq2_with_sources_checked(
        &self,
        job: DeseqJob<'_>,
        paths: &ProjectPaths,
        config: &ProjectConfig,
        sources: &(impl crate::abundance_source::AbundanceSources + Sync),
        check: &(impl Fn() -> Result<()> + Sync),
    ) -> Result<Vec<PathBuf>> {
        let DeseqJob {
            project_id,
            samplesheet: samplesheet_path,
            model:
                crate::analysis_request::DeModel {
                    reference,
                    design,
                    contrasts,
                },
            inputs,
        } = job;
        check()?;
        if !samplesheet_path.exists() {
            bail!(
                "samplesheet missing at {}; run `rnaa resolve` first",
                samplesheet_path.display()
            );
        }
        let started_at = now_rfc3339();
        let de_dir = paths.de_project_dir(project_id);
        fs::create_dir_all(&de_dir)
            .with_context(|| format!("failed to create {}", de_dir.display()))?;
        let manifest_path = de_dir.join("deseq2_manifest.json");
        let metadata_plan = verified_sheet(samplesheet_path, inputs, check)?;
        let sample_plan =
            metadata_plan.sample_plan_checked(design, contrasts, &config.metadata, check)?;
        let (prepared, design_path) = prepare_design(&sample_plan, job.model, config, &de_dir)?;
        let groups = abundance_groups(&sample_plan, paths, config)?;
        let abundance_paths = groups
            .iter()
            .flat_map(|sample| &sample.runs)
            .map(|run| (run.run_id.clone(), run.path.clone()))
            .collect::<Vec<_>>();
        let import_phase = rnaa_runtime::metrics::phase("de.import");
        // Samples are decoded in parallel within the stage's CPU budget.
        let import_pool = rayon::ThreadPoolBuilder::new()
            .num_threads(self.threads)
            .build()?;
        let mut imported = import_pool.install(|| {
            import_grouped_kallisto_abundances_with_sources_checked(
                &groups,
                &reference.tx2gene_path,
                &config.deseq2.counts_from_abundance,
                inputs,
                sources,
                check,
            )
        })?;
        drop(import_phase);
        let sample_metadata_path = de_dir.join("sample_metadata.tsv");
        sample_plan.write_sheet(&sample_metadata_path)?;
        let counts = CountMatrix::from_row_major_u32_with_names(
            imported.gene_ids.len(),
            imported.sample_ids.len(),
            imported.counts.clone(),
            Some(imported.gene_ids.clone()),
            Some(imported.sample_ids.clone()),
        )?;
        let (fit, dispersion_fit, imported_size_factors) =
            self.fit(&mut imported, &counts, &prepared, design)?;
        let annotation = reference
            .gene_annotation_path
            .as_ref()
            .map(|path| read_annotation(path))
            .transpose()?
            .unwrap_or_default();
        let fitted = Fitted {
            imported: &imported,
            fit: &fit,
            counts: &counts,
            annotation: &annotation,
        };
        let [raw_path, norm_path, vst_path, size_factors_path] = fitted.write_matrices(
            &de_dir,
            &config.deseq2.transform,
            imported_size_factors.as_deref(),
            check,
        )?;

        let mut outputs = vec![
            sample_metadata_path,
            design_path,
            raw_path,
            norm_path,
            vst_path,
            size_factors_path,
        ];
        let (result_policies, results) = fitted.write_contrasts(&de_dir, &prepared, check)?;
        outputs.extend(results);
        outputs.push(manifest_path.clone());
        let input_artifacts = input_artifacts(samplesheet_path, reference, &abundance_paths)?;
        write_manifest(
            &ManifestParts {
                project_id,
                started_at,
                design,
                config,
                sample_plan: &sample_plan,
                dispersion_fit: &dispersion_fit,
                result_policies: &result_policies,
                imported: &imported,
                contrasts,
                samplesheet: samplesheet_path,
                reference,
                abundance_paths: &abundance_paths,
            },
            input_artifacts,
            &outputs,
            &manifest_path,
        )?;
        Ok(outputs)
    }

    /// Fit the model, with tximport's length offsets when the count mode
    /// supplies them; returns the fit and the size factors to report.
    fn fit(
        &self,
        imported: &mut crate::tximport::ImportedCounts,
        counts: &CountMatrix,
        prepared: &crate::design::PreparedDesign,
        design: &str,
    ) -> Result<(
        rsdeseq2::prelude::DeseqFit,
        fitting::DispersionFit,
        Option<Vec<f64>>,
    )> {
        let mut builder = DeseqBuilder::new().threads(self.threads);
        let mut imported_size_factors = None;
        if let Some(mut values) = imported.normalization_factors.take() {
            // DESeq2 combines tximport's gene/sample length correction with
            // sample size factors; rsdeseq2 correctly treats a supplied
            // normalization matrix as the complete offset matrix.
            let size_factors =
                complete_length_offsets(&imported.counts, &mut values, imported.sample_ids.len())?;
            let factors = RowMajorMatrix::from_row_major(
                imported.gene_ids.len(),
                imported.sample_ids.len(),
                values,
            )?;
            builder = builder.normalization_factors(factors);
            imported_size_factors = Some(size_factors);
        }
        let builder = builder.try_model_frame(prepared.frame.clone())?;
        let fit_phase = rnaa_runtime::metrics::phase("de.fit");
        let (fit, dispersion_fit) = fitting::fit_formula(&builder, counts, design)
            .context("rsdeseq2 failed to fit the Rust DESeq2 workflow")?;
        drop(fit_phase);
        Ok((fit, dispersion_fit, imported_size_factors))
    }
}

/// The sample sheet, checked against the frozen request's witness if any.
fn verified_sheet(
    samplesheet_path: &Path,
    inputs: Option<&[ManifestArtifact]>,
    check: &(impl Fn() -> Result<()> + Sync),
) -> Result<crate::corr::MetadataInputPlan> {
    let expected_sheet = if let Some(inputs) = inputs {
        let mut sheets = inputs.iter().filter(|source| source.kind == "SAMPLESHEET");
        let expected = sheets
            .next()
            .context("DE request lacks its samplesheet witness")?;
        if sheets.next().is_some() {
            bail!("DE request has ambiguous samplesheet witnesses");
        }
        Some(expected)
    } else {
        None
    };
    let metadata_plan = crate::corr::MetadataInputPlan::capture_checked(
        samplesheet_path,
        expected_sheet.map(|source| source.bytes),
        check,
    )?;
    if let Some(expected) = expected_sheet {
        let actual = metadata_plan.source();
        if actual.path != expected.path
            || actual.bytes != expected.bytes
            || actual.checksum != expected.checksum
            || actual.checksum_type != expected.checksum_type
        {
            bail!("DE samplesheet differs from its frozen witness");
        }
    }
    Ok(metadata_plan)
}

/// Each sample's runs and their abundance payloads, which must be non-empty.
fn abundance_groups(
    sample_plan: &rnaa_core::sample_plan::SamplePlan,
    paths: &ProjectPaths,
    config: &ProjectConfig,
) -> Result<Vec<QuantifiedSample>> {
    sample_plan
        .samples
        .iter()
        .map(|sample| {
            let runs = sample
                .runs
                .iter()
                .map(|run| {
                    let path = crate::abundance::path_for_run(
                        &paths.quant_run_dir(run, &config.quant.engine),
                    );
                    if !path.is_file() || file_size(&path).unwrap_or_default() == 0 {
                        bail!(
                            "quant abundance payload is missing or empty for run '{run}' at {}",
                            path.display()
                        );
                    }
                    Ok(RunAbundance {
                        run_id: run.clone(),
                        path,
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

/// A fitted model with the imported counts it was fitted to.
struct Fitted<'a> {
    imported: &'a crate::tximport::ImportedCounts,
    fit: &'a rsdeseq2::prelude::DeseqFit,
    counts: &'a CountMatrix,
    annotation: &'a output::Annotation,
}

impl Fitted<'_> {
    /// Write raw, normalised and transformed counts and the size factors.
    fn write_matrices(
        &self,
        de_dir: &Path,
        transform: &str,
        imported_size_factors: Option<&[f64]>,
        check: &(impl Fn() -> Result<()> + Sync),
    ) -> Result<[PathBuf; 4]> {
        let Self {
            imported,
            fit,
            counts,
            annotation,
        } = *self;
        let raw_path = de_dir.join("gene_counts.h5");
        let norm_path = de_dir.join("gene_norm_counts.h5");
        let vst_path = de_dir.join("vst.h5");
        matrices::write(
            &raw_path,
            &imported.gene_ids,
            &imported.sample_ids,
            &imported.counts,
            annotation,
            check,
        )?;
        let normalized = fit.normalized_counts(counts)?;
        matrices::write(
            &norm_path,
            &imported.gene_ids,
            &imported.sample_ids,
            normalized.as_slice(),
            annotation,
            check,
        )?;
        drop(normalized);
        let transformed = match transform {
            "vst" => fit.vst(counts)?,
            // rlog was removed until validated against DESeq2 (ADR 0001).
            other => bail!("unsupported DE transform '{other}'; expected 'vst'"),
        };
        matrices::write(
            &vst_path,
            &imported.gene_ids,
            &imported.sample_ids,
            transformed.as_slice(),
            annotation,
            check,
        )?;
        drop(transformed);
        let size_factors_path = de_dir.join("size_factors.h5");
        write_size_factors(
            &size_factors_path,
            &imported.sample_ids,
            imported_size_factors.unwrap_or(&fit.size_factors),
            check,
        )?;
        Ok([raw_path, norm_path, vst_path, size_factors_path])
    }

    /// Write one result table per contrast; returns each one's result policy.
    fn write_contrasts<'p>(
        &self,
        de_dir: &Path,
        prepared: &'p crate::design::PreparedDesign,
        check: &(impl Fn() -> Result<()> + Sync),
    ) -> Result<(BTreeMap<&'p String, results::ResultPolicy>, Vec<PathBuf>)> {
        let Self {
            imported,
            fit,
            counts,
            annotation,
        } = *self;
        let mut outputs = Vec::new();
        let mut result_policies = BTreeMap::new();
        for contrast in &prepared.contract.contrasts {
            let name = &contrast.name;
            let mut results = fit
                .wald_results_factor_level_contrast(
                    counts,
                    rsdeseq2::contrasts::FactorLevelContrast {
                        factor: &contrast.factor,
                        numerator: &contrast.numerator,
                        denominator: &contrast.denominator,
                        // Infer from actual coding, retaining full indicators and
                        // releveling. Explicit levels preserve character-contrast
                        // all-zero handling instead of a generic numeric shortcut.
                        reference: None,
                        sample_levels: &contrast.sample_levels,
                    },
                    Some(&imported.gene_ids),
                )
                .with_context(|| format!("failed to assemble contrast {name}"))?;
            result_policies.insert(
                name,
                results::finalize(&mut results, fit, counts, &prepared.contract)?,
            );
            let result_path = de_dir.join(format!("de_{name}.h5"));
            write_results(&result_path, &results.rows, annotation, check)?;
            outputs.push(result_path);
        }
        Ok((result_policies, outputs))
    }
}

/// Witnesses of the sheet, mapping, annotation and abundance inputs.
fn input_artifacts(
    samplesheet_path: &Path,
    reference: &rnaa_core::model::ReferenceBundle,
    abundance_paths: &[(String, PathBuf)],
) -> Result<Vec<ManifestArtifact>> {
    let mut input_paths = vec![
        ("SAMPLESHEET", samplesheet_path),
        ("TX2GENE", reference.tx2gene_path.as_path()),
    ];
    if let Some(annotation) = &reference.gene_annotation_path {
        input_paths.push(("GENE_ANNOTATION", annotation));
    }
    input_paths.extend(abundance_paths.iter().map(|(_, path)| {
        (
            if crate::abundance::is_hdf5(path) {
                "ABUNDANCE_H5"
            } else {
                "ABUNDANCE_TSV"
            },
            path.as_path(),
        )
    }));
    input_paths
        .into_iter()
        .map(|(kind, path)| {
            Ok(ManifestArtifact {
                kind: kind.to_string(),
                path: path.display().to_string(),
                checksum_type: "sha256".into(),
                checksum: compute_sha256(path)?,
                bytes: file_size(path)?,
            })
        })
        .collect::<Result<Vec<_>>>()
}

/// Everything the DE manifest records besides inputs and outputs.
struct ManifestParts<'a> {
    project_id: &'a str,
    started_at: String,
    design: &'a str,
    config: &'a ProjectConfig,
    sample_plan: &'a rnaa_core::sample_plan::SamplePlan,
    dispersion_fit: &'a fitting::DispersionFit,
    result_policies: &'a BTreeMap<&'a String, results::ResultPolicy>,
    imported: &'a crate::tximport::ImportedCounts,
    contrasts: &'a [rnaa_core::model::ContrastSpec],
    samplesheet: &'a Path,
    reference: &'a rnaa_core::model::ReferenceBundle,
    abundance_paths: &'a [(String, PathBuf)],
}

fn write_manifest(
    parts: &ManifestParts<'_>,
    input_artifacts: Vec<ManifestArtifact>,
    outputs: &[PathBuf],
    manifest_path: &Path,
) -> Result<()> {
    let ManifestParts {
        project_id,
        ref started_at,
        design,
        config,
        sample_plan,
        dispersion_fit,
        result_policies,
        imported,
        contrasts,
        samplesheet: samplesheet_path,
        reference,
        abundance_paths,
    } = *parts;
    let manifest = StageManifest {
        schema_version: 1,
        stage: "deseq2".to_string(),
        id: project_id.to_string(),
        started_at: started_at.clone(),
        finished_at: now_rfc3339(),
        parameters: json!({
            "design": design,
            "transform": config.deseq2.transform,
            "counts_from_abundance": config.deseq2.counts_from_abundance,
            "sample_plan": sample_plan,
            "pooling_policy": "fractional_transcript_mass_v1",
            // DESeq2 replaces outlier counts and refits for levels with
            // seven or more replicates; rsdeseq2 does not, so RNAA keeps
            // Cook's-cutoff NA p-values in that regime (docs/model-designs.md).
            "outlier_policy": "cooks_cutoff_without_replacement",
            "quant_engine": "kallistors",
            "de_engine": "rsdeseq2",
            "de_engine_version": crate::engines::RSDESEQ2,
            "import_algorithm_version": IMPORT_ALGORITHM_VERSION,
            "de_algorithm_version":DE_ALGORITHM_VERSION,
            "dispersion_fit_policy":DISPERSION_FIT_POLICY,
            "dispersion_fit":dispersion_fit,
            "result_policy":"deseq2_cooks_then_independent_filtering_v1",
            "result_policies":result_policies,
            "import_diagnostics": imported.diagnostics,
            "samples": imported.sample_ids,
            "genes": imported.gene_ids.len(),
            "contrasts": contrasts.iter().map(|contrast| format!("{}:{}-{}", contrast.factor, contrast.level_a, contrast.level_b)).collect::<Vec<_>>(),
            "input_checksums": {
                "samplesheet_sha256": compute_sha256(samplesheet_path)?,
                "tx2gene_sha256": compute_sha256(&reference.tx2gene_path)?,
                "abundance_sha256": abundance_paths.iter().map(|(run, path)| Ok((run.clone(), compute_sha256(path)?))).collect::<Result<BTreeMap<_, _>>>()?
            }
        }),
        tool_versions: BTreeMap::from([
            ("rsdeseq2".to_string(), crate::engines::RSDESEQ2.to_string()),
            ("kallistors".to_string(), crate::engines::KALLISTORS.to_string()),
        ]),
        input_artifacts,
        output_artifacts: outputs.iter().filter(|path| path.as_path() != manifest_path).map(|path| Ok(ManifestArtifact {
            kind: "DE_OUTPUT".to_string(), path: path.display().to_string(),
            checksum_type: "sha256".to_string(), checksum: compute_sha256(path)?,
            bytes: file_size(path).unwrap_or_default(),
        })).collect::<Result<Vec<_>>>()?,
        notes: vec!["Native Rust transcript-to-gene import and rsdeseq2 fitting; no R runtime or Bioconductor packages required.".to_string()],
    };
    write_json_pretty(manifest_path, &manifest)
}

/// Build the DE design from the sample plan and record it beside the outputs.
fn prepare_design(
    sample_plan: &rnaa_core::sample_plan::SamplePlan,
    model: crate::analysis_request::DeModel<'_>,
    config: &ProjectConfig,
    de_dir: &Path,
) -> Result<(crate::design::PreparedDesign, PathBuf)> {
    let (headers, rows) = sample_plan.model_table()?;
    let prepared = crate::design::PreparedDesign::new(
        &headers,
        &rows,
        &sample_plan.sample_ids(),
        model.design,
        &config.metadata,
        model.contrasts,
        crate::design::Purpose::DifferentialExpression,
    )?;
    let design_path = de_dir.join("model_design.json");
    write_json_pretty(&design_path, &prepared.contract)?;
    Ok((prepared, design_path))
}
