//! Correlation computation and edge/dense output serialization.
use anyhow::{Context, Result, bail};
use rayon::ThreadPoolBuilder;
use rnaa_core::manifest::{ManifestArtifact, StageManifest};
use rnaa_core::model::{AdjustedMatrix, CorrelationMethod, OutputMode};
use rnaa_core::paths::ProjectPaths;
use rnaa_core::traits::Correlator;
use rnaa_core::util::{now_rfc3339, publish_file_checked, write_json_pretty};
use serde_json::json;
use std::collections::BTreeMap;
use std::fs;

#[derive(Debug, Clone, Default)]
pub struct MinCorrCorrelator;
pub const CORRELATION_ALGORITHM_VERSION: u32 = 8;
use super::{
    limits::{CorrelationEstimate, CorrelationLimits},
    prepared::Prepared,
    stream,
};

/// What a correlation run computes: the coefficient, the output form and the
/// thread count.
#[derive(Clone, Copy)]
pub struct CorrelationSpec<'a> {
    pub method: CorrelationMethod,
    pub output: &'a OutputMode,
    pub threads: usize,
}

pub struct BudgetedCorrelator {
    limits: CorrelationLimits,
    admission: Option<CorrelationEstimate>,
    input: Option<ManifestArtifact>,
    degrees_of_freedom: Option<usize>,
}
impl MinCorrCorrelator {
    pub fn with_limits(self, limits: CorrelationLimits) -> BudgetedCorrelator {
        BudgetedCorrelator {
            limits,
            admission: None,
            input: None,
            degrees_of_freedom: None,
        }
    }
}

impl BudgetedCorrelator {
    /// Bind actual consumed bytes across the shared-pool wait, including
    /// same-shape, same-length numerical rewrites.
    pub fn with_input_witness(mut self, source: ManifestArtifact) -> Self {
        self.input = Some(source);
        self
    }
    /// Degrees of freedom for edge p-values when the input was residualised
    /// (see `correlation_degrees_of_freedom`); otherwise `samples - 2`.
    pub fn with_degrees_of_freedom(mut self, degrees_of_freedom: usize) -> Self {
        self.degrees_of_freedom = Some(degrees_of_freedom);
        self
    }
    /// Require the execution preflight to match the shared-pool reservation.
    pub fn with_admission(mut self, estimate: CorrelationEstimate) -> Self {
        self.admission = Some(estimate);
        self
    }
}

impl BudgetedCorrelator {
    /// Check the caller's ownership fence between input preparation and tiles.
    pub fn correlate_checked(
        &self,
        matrix: &AdjustedMatrix,
        spec: CorrelationSpec<'_>,
        paths: &ProjectPaths,
        project_id: &str,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Vec<std::path::PathBuf>> {
        let CorrelationSpec {
            method,
            output: output_mode,
            threads,
        } = spec;
        check()?;
        let started_at = now_rfc3339();
        let corr_threads = threads.max(1);
        let source = if let Some(source) = &self.input {
            if std::path::Path::new(&source.path) != matrix.matrix_path {
                bail!("correlation input path differs from its admitted witness");
            }
            source.clone()
        } else {
            ManifestArtifact::snapshot_checked("ADJUSTED_MATRIX", &matrix.matrix_path, check)?
        };
        let shape = super::matrix_input::inspect(&source, check)?;
        let estimate =
            self.limits
                .estimate_shape(shape, source.bytes, method, output_mode, corr_threads)?;
        if self.admission.is_some_and(|admitted| admitted != estimate) {
            bail!("correlation input or resource estimate changed after shared admission");
        }
        check()?;
        let matrix_data = super::matrix_input::read(&source, shape, check)?;
        check()?;
        let pool = ThreadPoolBuilder::new()
            .num_threads(corr_threads)
            .build()
            .context("failed to build correlation thread pool")?;
        let prepared = Prepared::new(matrix_data.values, method);
        check()?;
        let corr_dir = paths.corr_project_dir(project_id);
        fs::create_dir_all(&corr_dir)
            .with_context(|| format!("failed to create {}", corr_dir.display()))?;

        let out_path = corr_dir.join(output_name(output_mode));
        let output_budget = u64::try_from(estimate.output_bytes)
            .context("correlation output estimate exceeds byte accounting")?;
        let degrees_of_freedom = match self.degrees_of_freedom {
            Some(df) => df,
            None => super::edge_stats::degrees_of_freedom(matrix_data.col_ids.len(), None)?,
        };
        let counts = super::edge_stats::applies(method, output_mode)
            .then(super::edge_stats::PairCounts::new);
        let mut statistics = None;
        let mut edge_statistics = None;
        publish_file_checked(
            &out_path,
            |staged| {
                let table = Table {
                    genes: &matrix_data.row_ids,
                    prepared: &prepared,
                    mode: output_mode,
                    budget: output_budget,
                    block_rows: self.limits.block_rows,
                    pool: &pool,
                    counts: counts.as_ref(),
                    degrees_of_freedom,
                };
                let (observed, summary) = table.write(staged, &corr_dir, check)?;
                edge_statistics = summary;
                if !source.matches_file_checked(check)? {
                    bail!("correlation input changed before publication");
                }
                statistics = Some(observed);
                Ok(())
            },
            check,
        )?;
        let statistics = statistics.context("correlation output statistics missing")?;
        let mut outputs = vec![out_path];

        let manifest_path = paths.manifest_path("corr", project_id);
        let output_artifacts = outputs
            .iter()
            .map(|path| ManifestArtifact::snapshot_checked("CORR_OUTPUT", path, check))
            .collect::<Result<Vec<_>>>()?;
        let manifest = StageManifest {
            schema_version: 1,
            stage: "corr".to_string(),
            id: project_id.to_string(),
            started_at,
            finished_at: now_rfc3339(),
            parameters: self.parameters(
                CorrelationSpec {
                    method,
                    output: output_mode,
                    threads: corr_threads,
                },
                matrix_data
                    .row_ids
                    .iter()
                    .zip(&prepared.constant)
                    .filter(|(_, constant)| **constant)
                    .map(|(gene, _)| gene)
                    .collect(),
                &estimate,
                &statistics,
                edge_statistics.as_ref(),
            ),
            tool_versions: BTreeMap::new(),
            input_artifacts: vec![source],
            output_artifacts,
            notes: vec!["Correlation matrix computed via mincorr crate integration.".to_string()],
        };
        write_json_pretty(&manifest_path, &manifest)?;
        outputs.push(manifest_path);
        Ok(outputs)
    }
}

impl BudgetedCorrelator {
    /// Settings, policies and observations recorded in the stage manifest.
    fn parameters(
        &self,
        spec: CorrelationSpec<'_>,
        constant_genes: Vec<&String>,
        estimate: &CorrelationEstimate,
        statistics: &stream::Statistics,
        edge_statistics: Option<&super::edge_stats::Summary>,
    ) -> serde_json::Value {
        json!({
            "method": spec.method.to_string(),
            "output_mode": spec.output,
            "threads": spec.threads,
            "algorithm_version":CORRELATION_ALGORITHM_VERSION,
            "constant_genes":constant_genes,
            "constant_row_policy":"undefined_correlations_v1",
            "endpoint_policy":"snap_within_8_machine_epsilons_v1",
            "computation":"bounded_tiles_and_row_stripes_v1",
            "limits":self.limits,
            "resource_estimate":estimate,
            "statistics":statistics,
            "edge_statistics":edge_statistics,
            "topk_tie_policy":"absolute_coefficient_then_input_target_order",
            "threshold_policy":"inclusive_absolute_coefficient_upper_triangle"
        })
    }
}

/// One correlation table: what is written, how, and with which statistics.
struct Table<'a> {
    genes: &'a [String],
    prepared: &'a Prepared,
    mode: &'a OutputMode,
    budget: u64,
    block_rows: usize,
    pool: &'a rayon::ThreadPool,
    counts: Option<&'a super::edge_stats::PairCounts>,
    degrees_of_freedom: usize,
}

impl Table<'_> {
    /// Write to `staged`; with edge statistics the table is first written to
    /// a scratch file in `scratch_dir`, because BH needs counts over every
    /// evaluated pair.
    fn write(
        &self,
        staged: &std::path::Path,
        scratch_dir: &std::path::Path,
        check: &impl Fn() -> Result<()>,
    ) -> Result<(stream::Statistics, Option<super::edge_stats::Summary>)> {
        let scratch = self
            .counts
            .map(|_| tempfile::NamedTempFile::new_in(scratch_dir))
            .transpose()?;
        let observed = stream::write(
            stream::Target {
                path: scratch.as_ref().map_or(staged, |file| file.path()),
                mode: self.mode,
                budget: self.budget,
            },
            self.genes,
            self.prepared,
            self.block_rows,
            self.pool,
            self.counts,
            check,
        )?;
        let summary = if let (Some(scratch), Some(counts)) = (&scratch, self.counts) {
            let output = std::io::BufWriter::new(stream::OutputBudget::new(
                fs::File::create(staged)?,
                self.budget,
            ));
            Some(super::edge_stats::finish(
                scratch.path(),
                output,
                counts,
                self.degrees_of_freedom,
                check,
            )?)
        } else {
            None
        };
        Ok((observed, summary))
    }
}

fn output_name(mode: &OutputMode) -> &'static str {
    match mode {
        OutputMode::TopK { .. } => "edges_topk.tsv",
        OutputMode::Threshold { .. } => "edges_threshold.tsv",
        OutputMode::Dense => "corr_dense.h5",
    }
}

impl Correlator for BudgetedCorrelator {
    fn correlate(
        &self,
        matrix: &AdjustedMatrix,
        method: CorrelationMethod,
        output_mode: &OutputMode,
        threads: usize,
        paths: &ProjectPaths,
        project_id: &str,
    ) -> Result<Vec<std::path::PathBuf>> {
        self.correlate_checked(
            matrix,
            CorrelationSpec {
                method,
                output: output_mode,
                threads,
            },
            paths,
            project_id,
            &|| Ok(()),
        )
    }
}

impl Correlator for MinCorrCorrelator {
    fn correlate(
        &self,
        matrix: &AdjustedMatrix,
        method: CorrelationMethod,
        output_mode: &OutputMode,
        threads: usize,
        paths: &ProjectPaths,
        project_id: &str,
    ) -> Result<Vec<std::path::PathBuf>> {
        self.clone()
            .with_limits(CorrelationLimits::default())
            .correlate(matrix, method, output_mode, threads, paths, project_id)
    }
}

#[cfg(test)]
mod admission_tests {
    use super::*;
    use anyhow::Result;

    #[test]
    fn an_admitted_witness_rejects_same_shape_same_size_numeric_rewrites() -> Result<()> {
        for native in [false, true] {
            let root = tempfile::tempdir()?;
            let path = root
                .path()
                .join(if native { "matrix.h5" } else { "matrix.tsv" });
            let mut data = rnaa_formats::matrix::MatrixData {
                row_ids: vec!["a".into(), "b".into(), "c".into()],
                col_ids: vec!["S1".into(), "S2".into(), "S3".into()],
                values: vec![vec![1., 2., 4.], vec![3., 5., 4.], vec![2., 4., 3.]],
            };
            let write = |data: &rnaa_formats::matrix::MatrixData| {
                if native {
                    super::super::matrix_input::write_for_test(&path, data)
                } else {
                    rnaa_formats::matrix::write_matrix_tsv(&path, data)
                }
            };
            write(&data)?;
            let source = ManifestArtifact::snapshot("ADJUSTED_MATRIX", &path)?;
            let limits = CorrelationLimits::default();
            let mode = OutputMode::TopK { k: 1 };
            let estimate = limits.preflight_source_checked(
                &source,
                CorrelationMethod::Pearson,
                &mode,
                1,
                &|| Ok(()),
            )?;
            data.values[0][0] = 2.;
            write(&data)?;
            assert_eq!(source.bytes, fs::metadata(&path)?.len());
            let paths = ProjectPaths::new(root.path());
            fs::create_dir_all(paths.corr_project_dir("test"))?;
            let previous = paths.corr_project_dir("test").join("edges_topk.tsv");
            fs::write(&previous, b"previous network")?;
            let result = MinCorrCorrelator
                .with_limits(limits)
                .with_admission(estimate)
                .with_input_witness(source)
                .correlate_checked(
                    &AdjustedMatrix {
                        matrix_path: path,
                        genes: vec![],
                        samples: vec![],
                    },
                    CorrelationSpec {
                        method: CorrelationMethod::Pearson,
                        output: &mode,
                        threads: 1,
                    },
                    &paths,
                    "test",
                    &|| Ok(()),
                );
            assert!(result.is_err(), "native={native}");
            assert_eq!(fs::read(&previous)?, b"previous network");
        }
        Ok(())
    }
    #[test]
    fn refuses_changed_input_before_using_an_old_reservation() -> Result<()> {
        let temp = tempfile::tempdir()?;
        let matrix_path = temp.path().join("matrix.tsv");
        fs::write(
            &matrix_path,
            "gene_id\tA\tB\ng1\t1\t2\ng2\t3\t4\ng3\t5\t6\n",
        )?;
        let limits = CorrelationLimits::default();
        let mode = OutputMode::TopK { k: 1 };
        let estimate = limits.preflight(&matrix_path, CorrelationMethod::Pearson, &mode, 1)?;
        fs::write(
            &matrix_path,
            "gene_id\tA\tB\nlonger_gene\t1\t2\ng2\t3\t4\ng3\t5\t6\n",
        )?;
        let matrix = AdjustedMatrix {
            matrix_path,
            genes: vec![],
            samples: vec![],
        };
        let error = MinCorrCorrelator
            .with_limits(limits)
            .with_admission(estimate)
            .correlate(
                &matrix,
                CorrelationMethod::Pearson,
                &mode,
                1,
                &ProjectPaths::new(temp.path()),
                "test",
            )
            .unwrap_err();
        assert!(error.to_string().contains("changed after shared admission"));
        Ok(())
    }
}
