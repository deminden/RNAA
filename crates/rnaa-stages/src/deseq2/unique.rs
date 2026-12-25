//! Gene matrices of the fragments that belong to one gene only.
use super::{UNIQUE_OUTPUTS, matrices::Labels, output::Annotation};
use crate::{abundance::UNIQUE_ROLE, sample_plan::SamplePlan};
use anyhow::{Context, Result, bail};
use rayon::prelude::*;
use rnaa_storage::{Fence, ManifestArtifact, error::Condition, model::StageOutput};
use rsdeseq2::matrix::CountMatrix;
use std::{collections::HashMap, path::Path};

/// Sum the runs of each sample, in the gene and sample order of `counts`.
/// Writes nothing when the request has no unique fragment tables.
pub(super) fn write_matrices(
    inputs: &[ManifestArtifact],
    plan: &SamplePlan,
    counts: &CountMatrix,
    annotation: &Annotation,
    directory: &Path,
    threads: usize,
    fence: &Fence<'_>,
) -> Result<Vec<StageOutput>> {
    let tables = inputs
        .iter()
        .filter_map(|input| Some((input.kind.strip_prefix(UNIQUE_ROLE)?, input)))
        .collect::<HashMap<_, _>>();
    if tables.is_empty() {
        return Ok(Vec::new());
    }
    let _phase = rnaa_runtime::metrics::phase("de.unique");
    let genes = counts.gene_names().context("missing imported gene IDs")?;
    let samples = counts
        .sample_names()
        .context("missing imported sample IDs")?;
    if !plan.samples.iter().map(|s| &s.sample_id).eq(samples) {
        bail!("unique fragment samples differ from the count matrix");
    }
    let rows = genes
        .iter()
        .enumerate()
        .map(|(row, gene)| (gene.as_str(), row))
        .collect::<HashMap<_, _>>();
    let mut matrices = [(); 2].map(|()| vec![0_u32; genes.len() * samples.len()]);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads.max(1))
        .build()?;
    for (batch, plans) in plan.samples.chunks(threads.max(1)).enumerate() {
        fence.poll()?;
        let sums = pool.install(|| {
            plans
                .par_iter()
                .map(|sample| {
                    let runs = sample.runs.iter().map(|run| {
                        tables.get(run.as_str()).copied().with_context(|| {
                            format!("DE request lacks the unique fragments of run '{run}'")
                        })
                    });
                    sum_runs(runs.collect::<Result<Vec<_>>>()?, &rows, fence)
                })
                .collect::<Result<Vec<_>>>()
        })?;
        for (offset, sums) in sums.into_iter().enumerate() {
            let column = batch * threads.max(1) + offset;
            for (row, sides) in sums.into_iter().enumerate() {
                for (matrix, count) in matrices.iter_mut().zip(sides) {
                    matrix[row * samples.len() + column] = count;
                }
            }
        }
    }
    let labels = Labels::new(genes, samples, annotation);
    UNIQUE_OUTPUTS
        .iter()
        .zip(&matrices)
        .map(|(&(kind, name), matrix)| {
            let path = directory.join(name);
            labels.write(&path, matrix, fence)?;
            Ok((kind, path))
        })
        .collect()
}

fn sum_runs(
    runs: Vec<&ManifestArtifact>,
    rows: &HashMap<&str, usize>,
    fence: &Fence<'_>,
) -> Result<Vec<[u32; 2]>> {
    let mut sums = vec![[0_u32; 2]; rows.len()];
    for run in runs {
        let mut found = 0;
        let input = run.reader_checked(fence)?;
        rnaa_formats::unique_counts::visit(input, fence, |(gene, counts)| {
            // The table has every annotated gene, also those without a
            // transcript in the index.
            let Some(&row) = rows.get(gene) else {
                return Ok(());
            };
            found += 1;
            for (sum, count) in sums[row].iter_mut().zip(counts) {
                *sum = u32::try_from(count)
                    .ok()
                    .and_then(|count| sum.checked_add(count))
                    .with_context(|| format!("too many unique fragments for gene '{gene}'"))?;
            }
            Ok(())
        })?
        .finish()?;
        if found != rows.len() {
            return Err(Condition::InputChanged.with_message(format_args!(
                "genes of the unique fragment table differ from the count matrix: {}",
                run.path
            )));
        }
    }
    Ok(sums)
}
