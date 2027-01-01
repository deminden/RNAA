//! Differential expression and usage of transcripts.
//!
//! Reads that fit several transcripts are split between them by estimation, which
//! adds variance that DESeq2 does not expect. Its size is known from the bootstrap
//! samples of the runs. Counts divided by it have the mean-variance relation of the
//! model again (Baldoni et al. 2024, <https://doi.org/10.1093/nar/gkad1167>).
use super::{DeseqJob, contrast_results, matrices::Labels, output::Annotation, tables};
use crate::{
    abundance::{BOOTSTRAP_ROLE, CLASSES_ROLE},
    tximport::{QuantifiedSample, RunAbundance, transcript_genes},
};
use anyhow::{Context, Result, bail, ensure};
use rayon::prelude::*;
use rnaa_analysis::{
    deseq2::{
        fitting::{self, Outliers},
        results, stagewise,
    },
    design::{DesignContract, ResolvedContrast},
};
use rnaa_formats::bootstrap_h5::BootstrapSummary;
use rnaa_storage::{
    Fence, ManifestArtifact, config::Deseq2Config, model::ArtifactKind, model::StageOutput,
    util::normalize_feature_id,
};
use rsdeseq2::{
    core::DeseqFit,
    matrix::{CountMatrix, RowMajorMatrix},
    options::SizeFactorMethod,
    prelude::DeseqBuilder,
    transcript::{
        FeatureGroups, ResampleSummary, RtaAccumulator, UsageOptions, divided_counts,
        impute_effective_lengths, length_normalization_factors,
    },
};
use serde::Serialize;
use std::{
    collections::{BTreeMap, HashMap},
    path::Path,
};

/// Transcripts with fewer reads in all samples together are not tested.
const MIN_COUNT: f64 = 10.0;
pub const COUNTS: &str = "isoform_counts.h5";

pub fn table_name(contrast: &str) -> String {
    format!("isoforms_{contrast}.h5")
}

/// Memory for the values of every transcript, and for a fit of the tested ones.
pub fn memory_bytes(transcripts: u64, tested: u64, samples: u64) -> u64 {
    let all = transcripts.saturating_mul(samples).saturating_mul(16);
    // Replacement keeps a second fit and its counts. Smaller groups do not have it.
    let fit = if samples >= 7 { 216 } else { 120 };
    all.saturating_add(tested.saturating_mul(samples).saturating_mul(fit))
        .saturating_add(transcripts.saturating_mul(1024))
}

/// The genes are tested, and the transcripts could not be.
#[derive(Debug)]
pub struct IsoformFailure(pub String);

impl std::fmt::Display for IsoformFailure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "isoforms could not be tested (rsdeseq2 {}, RNAA {})",
            crate::engines::RSDESEQ2,
            env!("CARGO_PKG_VERSION")
        )
    }
}

/// Tell a problem of these tests from one that ends the whole analysis.
pub fn failure(error: anyhow::Error) -> anyhow::Error {
    use rnaa_runtime::error::{Condition, condition};
    match condition(&error) {
        Some(Condition::Cancelled | Condition::InputChanged) => error,
        _ => {
            let reason = format!("{error:#}");
            error.context(IsoformFailure(reason))
        }
    }
}

/// What the manifest records about these tests.
#[derive(Serialize)]
pub(super) struct Summary<'a> {
    transcripts: usize,
    tested: usize,
    minimum_count: f64,
    /// Runs with bootstrap samples, of all runs.
    bootstrapped_runs: usize,
    bootstraps: BTreeMap<String, Resampled>,
    runs: usize,
    /// Median variance inflation of the tested transcripts.
    median_overdispersion: f64,
    size_factors: &'static str,
    /// Transcripts that were fitted again without their outliers.
    outlier_refitted: usize,
    policies: BTreeMap<&'a str, results::ResultPolicy>,
}

/// The bootstrap samples of one run.
#[derive(Serialize)]
struct Resampled {
    samples: u32,
    /// `summary` if they were drawn with the counts, or `classes`.
    source: &'static str,
    /// A text, because many programs round numbers of this size.
    #[serde(skip_serializing_if = "Option::is_none")]
    seed: Option<String>,
}

/// The transcripts of the index in the order of the first run.
struct Transcripts {
    names: Vec<String>,
    position: HashMap<String, usize>,
    lengths: Vec<f64>,
}

/// One biological sample, a value per transcript.
struct Sample {
    counts: Vec<f64>,
    lengths: Vec<f64>,
    bootstraps: Option<ResampleSummary>,
    /// By run.
    resampled: Vec<(String, u32, Option<u64>)>,
}

impl Transcripts {
    fn read(first: &ManifestArtifact, fence: &Fence<'_>) -> Result<Self> {
        let (mut names, mut lengths) = (Vec::new(), Vec::new());
        crate::abundance::visit(first, fence, |row| {
            names.push(normalize_feature_id(row.target_id).into_owned());
            lengths.push(row.length);
            Ok(())
        })?;
        let position: HashMap<_, _> = names.iter().cloned().zip(0..).collect();
        ensure!(
            position.len() == names.len() && !names.is_empty(),
            "transcript names are not unique without their versions"
        );
        Ok(Self {
            names,
            position,
            lengths,
        })
    }

    /// Add the runs of a sample. The bootstraps of runs are independent, so
    /// their variances add up as their counts do.
    fn sample(
        &self,
        runs: &[RunAbundance<'_>],
        summaries: &HashMap<&str, &ManifestArtifact>,
        fence: &Fence<'_>,
    ) -> Result<Sample> {
        let n = self.names.len();
        let zeros = || vec![0.0_f64; n];
        let (mut counts, mut rates, mut lengths) = (zeros(), zeros(), zeros());
        let (mut mean, mut variance) = (zeros(), zeros());
        let mut resamples = Some(u32::MAX);
        let mut resampled = Vec::new();
        for run in runs {
            let mut order = Vec::with_capacity(n);
            crate::abundance::visit(&run.input, fence, |row| {
                let name = normalize_feature_id(row.target_id);
                // All runs of an index have the same order.
                let next = order.len();
                let at = if self.names.get(next).is_some_and(|known| *known == name) {
                    next
                } else {
                    *self.position.get(name.as_ref()).with_context(|| {
                        format!("run {} has another set of transcripts", run.run_id)
                    })?
                };
                order.push(at);
                counts[at] += row.est_counts;
                lengths[at] += row.eff_length;
                if row.est_counts > 0.0 {
                    rates[at] += row.est_counts / row.eff_length;
                }
                Ok(())
            })?;
            ensure!(
                order.len() == n,
                "run {} has another set of transcripts",
                run.run_id
            );
            resamples = match summaries.get(run.run_id.as_str()) {
                Some(file) => {
                    let (opened, observed) = file.open_verified_file(fence)?;
                    let summary = BootstrapSummary::read(opened, Some(&observed), fence)?;
                    ensure!(
                        summary.mean.len() == n,
                        "bootstraps of run {} do not fit its counts",
                        run.run_id
                    );
                    resampled.push((run.run_id.clone(), summary.samples, summary.seed));
                    for ((&at, value), sd) in order.iter().zip(summary.mean).zip(summary.sd) {
                        mean[at] += value;
                        variance[at] += sd * sd;
                    }
                    resamples.map(|fewest| fewest.min(summary.samples))
                }
                None => None,
            };
        }
        for ((length, rate), count) in lengths.iter_mut().zip(rates).zip(&counts) {
            *length = if rate > 0.0 {
                count / rate
            } else {
                *length / runs.len() as f64
            };
        }
        let bootstraps = resamples
            .map(|resamples| {
                let sd: Vec<_> = variance.iter().map(|variance| variance.sqrt()).collect();
                ResampleSummary::from_moments(&mean, &sd, resamples.into())
            })
            .transpose()?;
        Ok(Sample {
            counts,
            lengths,
            bootstraps,
            resampled,
        })
    }
}

/// Counts and lengths of the transcripts that are worth testing.
struct Tested {
    names: Vec<String>,
    genes: Vec<Option<String>>,
    counts: RowMajorMatrix<f64>,
    lengths: RowMajorMatrix<f64>,
    annotated_lengths: Vec<f64>,
    overdispersion: Vec<f64>,
}

impl Tested {
    fn select(
        transcripts: Transcripts,
        genes: &HashMap<String, String>,
        samples: &[Sample],
    ) -> Result<Self> {
        let mut pooled = RtaAccumulator::new(transcripts.names.len());
        for summary in samples
            .iter()
            .filter_map(|sample| sample.bootstraps.as_ref())
        {
            pooled.add(summary)?;
        }
        let overdispersion = pooled.finish()?.overdispersion;
        let kept: Vec<usize> = (0..transcripts.names.len())
            .filter(|&row| {
                let total: f64 = samples.iter().map(|sample| sample.counts[row]).sum();
                total / overdispersion[row] >= MIN_COUNT
                    && genes.contains_key(&transcripts.names[row])
            })
            .collect();
        if kept.is_empty() {
            bail!(
                "no transcript has {MIN_COUNT} reads or more; leave the isoforms out with --genes-only"
            );
        }
        let matrix = |values: fn(&Sample) -> &[f64]| {
            let cells = kept
                .iter()
                .flat_map(|&row| samples.iter().map(move |sample| values(sample)[row]))
                .collect();
            RowMajorMatrix::from_row_major(kept.len(), samples.len(), cells)
        };
        Ok(Self {
            counts: matrix(|sample| &sample.counts)?,
            lengths: matrix(|sample| &sample.lengths)?,
            genes: kept
                .iter()
                .map(|&row| genes.get(&transcripts.names[row]).cloned())
                .collect(),
            annotated_lengths: kept.iter().map(|&row| transcripts.lengths[row]).collect(),
            overdispersion: kept.iter().map(|&row| overdispersion[row]).collect(),
            names: kept
                .iter()
                .map(|&row| transcripts.names[row].clone())
                .collect(),
        })
    }

    fn median_overdispersion(&self) -> f64 {
        let mut values = self.overdispersion.clone();
        values.sort_by(f64::total_cmp);
        values[values.len() / 2]
    }
}

/// Adjusted p-values of the genes of each contrast.
#[derive(Default)]
pub(super) struct Screening(HashMap<String, HashMap<String, f64>>);

impl Screening {
    pub fn add(&mut self, contrast: &str, rows: &[rsdeseq2::results::DeseqResultRow]) {
        let genes = rows
            .iter()
            .filter_map(|row| Some((row.gene.clone()?, row.padj?)))
            .collect();
        self.0.insert(contrast.into(), genes);
    }

    /// Adjust the changes of transcripts after their genes' changes, and the changes
    /// of their shares after those of the gene as a whole.
    fn adjust(
        &self,
        contrast: &str,
        groups: &FeatureGroups,
        rows: &[rsdeseq2::results::DeseqResultRow],
        usage: &rsdeseq2::transcript::UsageResults,
        alpha: f64,
    ) -> Result<[Vec<Option<f64>>; 2]> {
        let tested = self
            .0
            .get(contrast)
            .with_context(|| format!("no gene results for contrast {contrast}"))?;
        let genes: Vec<_> = usage.transcripts.iter().map(|row| row.gene).collect();
        let changed: Vec<_> = groups
            .names()
            .iter()
            .map(|gene| tested.get(gene).copied())
            .collect();
        let pvalues: Vec<_> = rows.iter().map(|row| row.pvalue).collect();
        let shares: Vec<_> = usage.genes.iter().map(|gene| gene.padj).collect();
        let share_pvalues: Vec<_> = usage.transcripts.iter().map(|row| row.pvalue).collect();
        let sizes: Vec<_> = usage.genes.iter().map(|gene| gene.n_transcripts).collect();
        Ok([
            stagewise::adjust(
                &stagewise::Screening {
                    genes: &changed,
                    alpha,
                    // The change can be in a transcript with too few reads to be here.
                    implied: 0,
                },
                &genes,
                &pvalues,
                None,
            ),
            stagewise::adjust(
                &stagewise::Screening {
                    genes: &shares,
                    alpha,
                    // Shares add up to one, so at least two of them change.
                    implied: 2,
                },
                &genes,
                &share_pvalues,
                Some(&sizes),
            ),
        ])
    }
}

/// The cohort whose transcripts are tested.
pub(super) struct Cohort<'a, 'i> {
    pub samples: &'i [QuantifiedSample<'i>],
    pub design: &'a DesignContract,
    pub config: &'i Deseq2Config,
    pub annotation: &'i Annotation,
    pub screening: Option<&'i Screening>,
}

/// The fit of the transcripts, and what its tests need.
struct Fitted<'a> {
    fit: &'a DeseqFit,
    counts: &'a CountMatrix,
    /// The counts that the fit belongs to.
    fitted_counts: &'a CountMatrix,
    overdispersion: &'a [f64],
    groups: &'a FeatureGroups,
    annotation: &'a Annotation,
    design: &'a DesignContract,
    config: &'a Deseq2Config,
    screening: Option<&'a Screening>,
    pool: &'a rayon::ThreadPool,
}

impl Fitted<'_> {
    /// Test the changes and the usage of the transcripts in one contrast.
    fn write_contrast(
        &self,
        contrast: &ResolvedContrast,
        path: &Path,
        fence: &Fence<'_>,
        admit: &mut dyn FnMut(u64) -> Result<()>,
    ) -> Result<results::ResultPolicy> {
        let (fit, counts, design) = (self.fit, self.counts, self.design);
        let alpha = self.config.filter_alpha();
        let mut rows = contrast_results(fit, counts, contrast, self.config)?;
        let mut policy = results::finalize(&mut rows, fit, counts, design, alpha, &[])?;
        if let Some(method) = self.config.lfc_shrinkage {
            policy.shrinkage_warnings = results::shrink(&mut rows, method, admit)?;
        }
        let options = UsageOptions::contrast(contrast.weights.clone());
        let usage = self
            .pool
            .install(|| fit.differential_usage(self.fitted_counts, self.groups, &options))?;
        let stagewise = self
            .screening
            .map(|genes| genes.adjust(&contrast.name, self.groups, &rows.rows, &usage, alpha))
            .transpose()?;
        tables::write_isoforms(
            path,
            tables::Isoforms {
                results: &rows.rows,
                overdispersion: self.overdispersion,
                usage: &usage,
                stagewise: stagewise.as_ref(),
            },
            self.annotation,
            super::estimability(design, contrast).as_str(),
            fence,
        )?;
        Ok(policy)
    }
}

/// Test the transcripts for every contrast. The caller has dropped the gene-level
/// fit, and `admit` asks for memory beyond what it needed.
pub(super) fn analyse<'a>(
    job: &DeseqJob<'_>,
    cohort: Cohort<'a, '_>,
    directory: &Path,
    fence: &Fence<'_>,
    admit: &mut dyn FnMut(u64) -> Result<()>,
) -> Result<(Vec<StageOutput>, Summary<'a>)> {
    let _phase = rnaa_runtime::metrics::phase("de.isoforms");
    let Cohort {
        samples: groups,
        design,
        config,
        annotation,
        screening,
    } = cohort;
    let inputs = &job.request.inputs;
    let summaries: HashMap<_, _> = inputs
        .iter()
        .filter_map(|input| Some((input.kind.strip_prefix(BOOTSTRAP_ROLE)?, input)))
        .collect();
    let runs = groups.iter().map(|sample| sample.runs.len()).sum();
    let first = &groups[0].runs[0].input;
    let transcripts = Transcripts::read(first, fence)?;
    let total = transcripts.names.len();
    let mut allow = |tested: usize| {
        let sizes = [total, tested, groups.len()].map(|size| size as u64);
        let required = memory_bytes(sizes[0], sizes[1], sizes[2]);
        match required.saturating_sub(job.memory_bytes) {
            0 => Ok(()),
            more => admit(more).context(
                "isoform-level tests need more memory; raise resources.memory_mb, or leave them out with --genes-only",
            ),
        }
    };
    allow(0)?;
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(job.threads.max(1))
        .build()?;
    let samples = pool.install(|| {
        groups
            .par_iter()
            .map(|sample| transcripts.sample(&sample.runs, &summaries, fence))
            .collect::<Result<Vec<_>>>()
    })?;
    let genes = transcript_genes(inputs, fence)?;
    let mut tested = Tested::select(transcripts, &genes, &samples)?;
    let bootstraps = samples
        .into_iter()
        .flat_map(|sample| sample.resampled)
        .map(|(run, samples, seed)| {
            let role = format!("{CLASSES_ROLE}{run}");
            let drawn = inputs.iter().any(|input| input.kind == role);
            let resampled = Resampled {
                samples,
                source: if drawn { "classes" } else { "summary" },
                seed: seed.map(|seed| seed.to_string()),
            };
            (run, resampled)
        })
        .collect();
    drop(genes);
    allow(tested.names.len())?;
    impute_effective_lengths(&mut tested.lengths, &tested.annotated_lengths)?;
    let sample_names: Vec<_> = groups
        .iter()
        .map(|sample| sample.sample_id.clone())
        .collect();
    let names = &tested.names;
    let counts = divided_counts(
        &tested.counts,
        &tested.overdispersion,
        Some(names.clone()),
        Some(sample_names.clone()),
    )?;
    // In a large cohort every transcript can be missing in some sample.
    let mut size_factors = "ratio";
    let factors = |method| length_normalization_factors(&counts, &tested.lengths, method, None);
    let factors = factors(SizeFactorMethod::Ratio).or_else(|_| {
        size_factors = "poscounts";
        factors(SizeFactorMethod::PosCounts)
    })?;
    fence.poll()?;
    let builder = DeseqBuilder::new()
        .threads(job.threads.max(1))
        .normalization_factors(factors)
        .try_model_frame(design.model_frame_checked(fence)?)?;
    let outliers = match config.outlier_replacement {
        true => Outliers::ReplaceAndReturn,
        false => Outliers::Keep,
    };
    let fitted = fitting::fit_formula(&builder, &counts, design, None, outliers)
        .context("the isoform-level fit failed")?;
    let (fit, replacement) = (fitted.model, fitted.replacement);
    let gene_annotation: Annotation = names
        .iter()
        .zip(&tested.genes)
        .map(|(name, gene)| {
            let gene = gene.clone().unwrap_or_default();
            let symbol = annotation.get(&gene).map(|(symbol, _)| symbol.clone());
            (name.clone(), (gene, symbol.unwrap_or_default()))
        })
        .collect();
    let path = directory.join(COUNTS);
    Labels::new(names, &sample_names, &gene_annotation).write(
        &path,
        tested.counts.as_slice(),
        fence,
    )?;
    let mut outputs = vec![(ArtifactKind::TranscriptCounts, path)];
    let groups = FeatureGroups::from_labels(&tested.genes)?;
    let mut policies = BTreeMap::new();
    let fitted = Fitted {
        fit: &fit,
        counts: &counts,
        // The counts that the fit belongs to.
        fitted_counts: replacement.counts.as_ref().unwrap_or(&counts),
        overdispersion: &tested.overdispersion,
        groups: &groups,
        annotation: &gene_annotation,
        design,
        config,
        screening,
        pool: &pool,
    };
    for contrast in &design.contrasts {
        fence.poll()?;
        let path = directory.join(table_name(&contrast.name));
        let policy = fitted.write_contrast(contrast, &path, fence, admit)?;
        policies.insert(contrast.name.as_str(), policy);
        outputs.push((ArtifactKind::TranscriptDeTable, path));
    }
    let summary = Summary {
        transcripts: total,
        tested: names.len(),
        minimum_count: MIN_COUNT,
        bootstrapped_runs: summaries.len(),
        bootstraps,
        runs,
        median_overdispersion: tested.median_overdispersion(),
        size_factors,
        outlier_refitted: replacement.refitted_genes,
        policies,
    };
    Ok((outputs, summary))
}
