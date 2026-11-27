//! Correlation computation and edge/dense output serialization.
use anyhow::{Context, Result};
use rayon::ThreadPoolBuilder;
use rnaa_storage::Fence;
use rnaa_storage::generations::Generation;
use rnaa_storage::manifest::{ManifestArtifact, StageManifest};
use rnaa_storage::model::{ArtifactKind, CorrelationMethod, OutputMode};
use rnaa_storage::paths::ProjectPaths;
use rnaa_storage::util::{now_rfc3339, publish_file};
use serde::Serialize;
use std::fs;
use std::path::Path;

use super::{
    Prepared, ProducedTables,
    limits::{CorrelationEstimate, CorrelationLimits, Shape},
    stream,
};

pub(crate) fn correlation_algorithm_version(method: CorrelationMethod) -> u32 {
    match method {
        CorrelationMethod::Hellcor
        | CorrelationMethod::GaussianRank
        | CorrelationMethod::Dcor
        | CorrelationMethod::Xi => 13,
        _ => 11,
    }
}

/// What a correlation run computes: the coefficient, the output form and the
/// thread count.
#[derive(Clone, Copy)]
pub struct CorrelationSpec<'a> {
    pub method: CorrelationMethod,
    pub output: &'a OutputMode,
    pub threads: usize,
}

#[derive(Serialize)]
struct CorrelationParameters<'a> {
    method: String,
    output_mode: &'a OutputMode,
    threads: usize,
    algorithm_version: u32,
    constant_genes: Vec<&'a String>,
    constant_row_policy: &'static str,
    endpoint_policy: &'static str,
    computation: &'static str,
    limits: CorrelationLimits,
    resource_estimate: &'a CorrelationEstimate,
    statistics: &'a stream::Statistics,
    edge_statistics: Option<&'a super::edge_stats::Summary>,
    topk_tie_policy: &'static str,
    threshold_policy: &'static str,
}

pub enum CorrelationInput<'a> {
    Path {
        path: &'a Path,
        admitted_bytes: Option<u64>,
    },
    Verified(ManifestArtifact),
}

impl<'a, P: AsRef<Path> + ?Sized> From<&'a P> for CorrelationInput<'a> {
    fn from(path: &'a P) -> Self {
        Self::Path {
            path: path.as_ref(),
            admitted_bytes: None,
        }
    }
}

impl CorrelationInput<'_> {
    pub(crate) fn path(&self) -> &Path {
        match self {
            Self::Path { path, .. } => path,
            Self::Verified(source) => Path::new(&source.path),
        }
    }

    pub(crate) fn into_witness(self, kind: &str, fence: &Fence<'_>) -> Result<ManifestArtifact> {
        match self {
            Self::Path {
                path,
                admitted_bytes: Some(bytes),
            } => ManifestArtifact::snapshot_exact_checked(kind, path, bytes, fence),
            Self::Path {
                path,
                admitted_bytes: None,
            } => ManifestArtifact::snapshot_checked(kind, path, fence),
            Self::Verified(source) => Ok(source),
        }
    }
}

/// The input, shape and settings captured before reserving network capacity.
pub struct CorrelationPlan<'a> {
    source: ManifestArtifact,
    shape: Shape,
    estimate: CorrelationEstimate,
    limits: CorrelationLimits,
    spec: CorrelationSpec<'a>,
}
impl<'spec> CorrelationPlan<'spec> {
    pub fn capture<'input>(
        input: impl Into<CorrelationInput<'input>>,
        limits: CorrelationLimits,
        mut spec: CorrelationSpec<'spec>,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        fence.poll()?;
        let source = input.into().into_witness("ADJUSTED_MATRIX", fence)?;
        let shape = super::matrix_input::inspect(&source, fence)?;
        spec.threads = spec.threads.max(1);
        let estimate =
            limits.estimate_shape(shape, source.bytes, spec.method, spec.output, spec.threads)?;
        Ok(Self {
            source,
            shape,
            estimate,
            limits,
            spec,
        })
    }

    pub fn estimate(&self) -> CorrelationEstimate {
        self.estimate
    }

    pub fn source(&self) -> &ManifestArtifact {
        &self.source
    }

    /// Check the caller's ownership fence between input preparation and tiles.
    /// Protect the finished network before recording its digest when writing
    /// into an owned generation.
    pub fn correlate(
        &self,
        paths: &ProjectPaths,
        project_id: &str,
        generation: Option<&Generation>,
        degrees_of_freedom: Option<usize>,
        fence: &Fence<'_>,
    ) -> Result<ProducedTables> {
        let CorrelationSpec {
            method,
            output: output_mode,
            threads: corr_threads,
        } = self.spec;
        let (source, shape, estimate) = (&self.source, self.shape, self.estimate);
        fence.poll()?;
        let started_at = now_rfc3339();
        let measurement = rnaa_runtime::metrics::Measurement::start();
        let super::matrix_input::Matrix { genes, values, .. } =
            super::matrix_input::read_flat(source, shape, fence)?;
        fence.poll()?;
        let pool = ThreadPoolBuilder::new()
            .num_threads(corr_threads)
            .build()
            .context("failed to build correlation thread pool")?;
        let prepared = Prepared::from_flat(values, shape.samples, method, &pool, fence)?;
        fence.poll()?;
        let corr_dir = paths.corr_project_dir(project_id);
        fs::create_dir_all(&corr_dir)
            .with_context(|| format!("failed to create {}", corr_dir.display()))?;

        let (kind, name) = network_output(output_mode);
        let out_path = corr_dir.join(name);
        let output_budget = u64::try_from(estimate.output_bytes)
            .context("correlation output estimate exceeds byte accounting")?;
        let degrees_of_freedom = match degrees_of_freedom {
            Some(df) => df,
            None => super::edge_stats::degrees_of_freedom(shape.samples, None)?,
        };
        let (statistics, edge_statistics) = Table {
            genes: &genes,
            prepared: &prepared,
            mode: output_mode,
            budget: output_budget,
            edge_plan: estimate
                .edge_tsv_bytes
                .map(rnaa_formats::edge_h5::EdgePlan::new)
                .transpose()?,
            block_rows: self.limits.block_rows,
            pool: &pool,
            edge_statistics: super::edge_stats::applies(method, output_mode),
            degrees_of_freedom,
        }
        .publish(&out_path, &corr_dir, source, fence)?;
        let manifest_path = paths.manifest_path("corr", project_id);
        let output_artifacts = vec![output_witness(&out_path, generation, fence)?];
        let envelope = StageManifest::completed("corr", project_id, started_at);
        let mut manifest = StageManifest {
            parameters: serde_json::to_value(
                self.parameters(
                    genes
                        .iter()
                        .zip(prepared.constant_rows())
                        .filter(|(_, constant)| **constant)
                        .map(|(gene, _)| gene)
                        .collect(),
                    &estimate,
                    &statistics,
                    edge_statistics.as_ref(),
                ),
            )?,
            input_artifacts: vec![source.clone()],
            output_artifacts,
            notes: vec!["Correlation matrix computed via mincorr crate integration.".to_string()],
            ..envelope
        };
        manifest.set_execution_metrics(&measurement)?;
        let receipt = ManifestArtifact::write_json_checked(
            "MANIFEST",
            &manifest_path,
            &manifest,
            None,
            fence,
        )?;
        Ok(ProducedTables {
            outputs: vec![(kind, out_path), (ArtifactKind::Manifest, manifest_path)],
            witnesses: manifest
                .output_artifacts
                .into_iter()
                .chain(manifest.input_artifacts)
                .chain([receipt])
                .collect(),
        })
    }

    /// Settings, policies and observations recorded in the stage manifest.
    fn parameters<'a>(
        &'a self,
        constant_genes: Vec<&'a String>,
        estimate: &'a CorrelationEstimate,
        statistics: &'a stream::Statistics,
        edge_statistics: Option<&'a super::edge_stats::Summary>,
    ) -> CorrelationParameters<'a> {
        let spec = self.spec;
        CorrelationParameters {
            method: spec.method.to_string(),
            output_mode: spec.output,
            threads: spec.threads,
            algorithm_version: correlation_algorithm_version(spec.method),
            constant_genes,
            constant_row_policy: "undefined_correlations_v1",
            endpoint_policy: "snap_within_8_machine_epsilons_v1",
            computation: "bounded_tiles_and_row_stripes_v1",
            limits: self.limits,
            resource_estimate: estimate,
            statistics,
            edge_statistics,
            topk_tie_policy: "absolute_coefficient_then_input_target_order",
            threshold_policy: "inclusive_absolute_coefficient_upper_triangle",
        }
    }
}

fn output_witness(
    path: &Path,
    generation: Option<&Generation>,
    fence: &Fence<'_>,
) -> Result<ManifestArtifact> {
    if let Some(generation) = generation {
        generation.protect_payload_files([path], fence)?;
    }
    ManifestArtifact::snapshot_checked("CORR_OUTPUT", path, fence)
}

/// One correlation table: what is written, how, and with which statistics.
struct Table<'a> {
    genes: &'a [String],
    prepared: &'a Prepared,
    mode: &'a OutputMode,
    budget: u64,
    edge_plan: Option<rnaa_formats::edge_h5::EdgePlan>,
    block_rows: usize,
    pool: &'a rayon::ThreadPool,
    edge_statistics: bool,
    degrees_of_freedom: usize,
}

impl Table<'_> {
    fn publish(
        &self,
        path: &std::path::Path,
        scratch: &std::path::Path,
        source: &ManifestArtifact,
        fence: &Fence<'_>,
    ) -> Result<(stream::Statistics, Option<super::edge_stats::Summary>)> {
        publish_file(
            path,
            |staged| {
                let written = self.write(staged, scratch, fence)?;
                source.require_current(fence, "correlation input changed before publication")?;
                Ok(written)
            },
            fence,
        )
    }

    /// Write to `staged`; with edge statistics the table is first written to
    /// a scratch file in `scratch_dir` while BH orders every evaluated pair.
    fn write(
        &self,
        staged: &std::path::Path,
        scratch_dir: &std::path::Path,
        fence: &Fence<'_>,
    ) -> Result<(stream::Statistics, Option<super::edge_stats::Summary>)> {
        let scratch = self
            .edge_statistics
            .then(|| tempfile::NamedTempFile::new_in(scratch_dir))
            .transpose()?;
        let mut pairs = self
            .edge_statistics
            .then(|| {
                super::edge_stats::PairPValues::new(
                    scratch_dir,
                    self.genes.len(),
                    self.degrees_of_freedom,
                )
            })
            .transpose()?;
        let observed = stream::write(
            stream::Target {
                path: scratch.as_ref().map_or(staged, |file| file.path()),
                mode: self.mode,
                budget: if scratch.is_some() {
                    self.edge_plan
                        .context("sparse output plan missing")?
                        .decoded_bytes()
                } else {
                    self.budget
                },
                edge_plan: self.edge_plan.filter(|_| scratch.is_none()),
            },
            self.genes,
            self.prepared,
            self.block_rows,
            self.pool,
            pairs.as_mut(),
            fence,
        )?;
        let summary = if let (Some(scratch), Some(pairs)) = (&scratch, pairs) {
            let plan = self.edge_plan.context("sparse output plan missing")?;
            let mut output = rnaa_formats::edge_h5::EdgeWriter::create(staged, plan, fence)?;
            let summary = super::edge_stats::finish(scratch.path(), &mut output, pairs, fence)?;
            output.finish()?;
            Some(summary)
        } else {
            None
        };
        Ok((observed, summary))
    }
}

pub fn network_output(mode: &OutputMode) -> (ArtifactKind, &'static str) {
    match mode {
        OutputMode::TopK { .. } => (ArtifactKind::CorrEdges, "edges_topk.h5"),
        OutputMode::Threshold { .. } => (ArtifactKind::CorrEdges, "edges_threshold.h5"),
        OutputMode::Dense => (ArtifactKind::CorrDense, "corr_dense.h5"),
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
            let mut data = rnaa_formats::matrix::fixture::MatrixData {
                row_ids: vec!["a".into(), "b".into(), "c".into()],
                col_ids: vec!["S1".into(), "S2".into(), "S3".into()],
                values: vec![vec![1., 2., 4.], vec![3., 5., 4.], vec![2., 4., 3.]],
            };
            let write = |data: &rnaa_formats::matrix::fixture::MatrixData| {
                if native {
                    rnaa_formats::matrix::fixture::write_expression_hdf5(&path, data, None)
                } else {
                    rnaa_formats::matrix::fixture::write_matrix_tsv(&path, data)
                }
            };
            write(&data)?;
            let source = ManifestArtifact::snapshot("ADJUSTED_MATRIX", &path)?;
            let limits = CorrelationLimits::default();
            let mode = OutputMode::TopK { k: 1 };
            let fence = &Fence::never();
            let plan = CorrelationPlan::capture(
                CorrelationInput::Verified(source),
                limits,
                CorrelationSpec {
                    method: CorrelationMethod::Pearson,
                    output: &mode,
                    threads: 1,
                },
                fence,
            )?;
            let source_bytes = plan.source().bytes;
            data.values[0][0] = 2.;
            write(&data)?;
            assert_eq!(source_bytes, fs::metadata(&path)?.len());
            let paths = ProjectPaths::new(root.path());
            fs::create_dir_all(paths.corr_project_dir("test"))?;
            let previous = paths.corr_project_dir("test").join("edges_topk.h5");
            fs::write(&previous, b"previous network")?;
            let result = plan.correlate(&paths, "test", None, None, fence);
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
        let fence = &Fence::never();
        let plan = CorrelationPlan::capture(
            &matrix_path,
            limits,
            CorrelationSpec {
                method: CorrelationMethod::Pearson,
                output: &mode,
                threads: 1,
            },
            fence,
        )?;
        fs::write(
            &matrix_path,
            "gene_id\tA\tB\nlonger_gene\t1\t2\ng2\t3\t4\ng3\t5\t6\n",
        )?;
        let error = plan
            .correlate(&ProjectPaths::new(temp.path()), "test", None, None, fence)
            .unwrap_err();
        assert_eq!(
            rnaa_storage::error::condition(&error),
            Some(rnaa_storage::error::Condition::InputChanged)
        );
        Ok(())
    }
}
