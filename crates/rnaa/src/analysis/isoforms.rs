//! Whether an analysis can also test transcripts, and the samples that it needs for it.
use super::{
    draw_cache::{DrawCache, Origin},
    draws,
};
use crate::context::StageCtx;
use anyhow::{Context, Result};
use rnaa_ingest::quant::classes::{RunClasses, Transcripts, run_seed};
use rnaa_stages::{
    abundance::{self, Resamples},
    deseq2::isoforms::memory_bytes,
};
use rnaa_storage::{
    Fence, ManifestArtifact, ProjectConfig, ProjectPaths, QuantArtifacts, RunRecord,
    resources::ResourceRequest,
};
use std::path::PathBuf;

/// The samples of these runs are not drawn yet.
#[derive(Default)]
pub(crate) struct Undrawn(Vec<Source>);

struct Source {
    run: String,
    classes: PathBuf,
    summary: PathBuf,
    samples: u32,
}

/// Decide from the settings and the files of the runs, and say why not.
pub(crate) fn possible(
    paths: &ProjectPaths,
    config: &ProjectConfig,
    runs: &[RunRecord],
    lrt: bool,
    fence: &Fence<'_>,
) -> Result<Option<Undrawn>> {
    if !config.deseq2.isoforms {
        return Ok(None);
    }
    let left_out = |reason: String| {
        eprintln!("note: isoforms are not tested: {reason}");
        tracing::warn!(%reason, "isoforms are not tested");
        Ok(None)
    };
    if lrt {
        return left_out(
            "their tests are Wald tests, and deseq2.reduced_design asks for a likelihood ratio"
                .into(),
        );
    }
    let mut undrawn = Vec::new();
    let mut known = 0;
    for run in runs {
        let run = run.run_accession.as_str();
        match Resamples::of(paths, config, (run, runs.len()), fence)? {
            Resamples::Unknown => continue,
            Resamples::Classes { classes, summary } if !summary.exists() => undrawn.push(Source {
                run: run.into(),
                classes,
                summary,
                samples: config.deseq2.draws(runs.len()),
            }),
            Resamples::Counted(_) | Resamples::Classes { .. } => {}
        }
        known += 1;
    }
    let (Some(first), true) = (runs.first(), known > 0) else {
        return left_out(
            "no run has bootstrap samples, or the read classes to draw them from. RNAA 0.14 keeps the classes with new counts; see docs/guide.md#genes-and-isoforms"
                .into(),
        );
    };
    let (table, _) = abundance::run_paths(&paths.quant_run_dir(&first.run_accession));
    let table = ManifestArtifact::snapshot_checked("ABUNDANCE", &table, fence)?;
    let (transcripts, _) = abundance::bounds(&table, fence)?;
    // Usually less than half of all transcripts have reads.
    let needed = memory_bytes(transcripts, transcripts / 2, runs.len() as u64);
    let limit = config.resources.limits()?.memory_bytes;
    if needed > limit {
        const MB: u64 = 1024 * 1024;
        return left_out(format!(
            "{} runs need about {} MB of memory for it, and resources.memory_mb allows {} MB",
            runs.len(),
            needed / MB,
            limit / MB
        ));
    }
    if known < runs.len() {
        eprintln!(
            "note: {known} of {} runs have bootstrap samples or read classes; the uncertainty of the isoform counts is taken from them",
            runs.len()
        );
    }
    Ok(Some(Undrawn(undrawn)))
}

impl std::fmt::Display for Undrawn {
    fn fmt(&self, output: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self.0.first() {
            None => output.write_str("tested; all runs have bootstrap samples"),
            Some(first) => write!(
                output,
                "tested, after {} bootstrap samples are drawn for each of {} runs",
                first.samples,
                self.0.len()
            ),
        }
    }
}

impl Undrawn {
    pub fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    /// Draw the samples from the classes of the runs and keep their mean and spread, so
    /// that each run is drawn once for all contrasts and analyses.
    pub fn draw(&self, ctx: StageCtx<'_>, threads: usize) -> Result<()> {
        if self.is_empty() {
            return Ok(());
        }
        let _phase = rnaa_runtime::metrics::phase("de.bootstraps");
        eprintln!(
            "drawing {} bootstrap samples for each of {} runs, for this and later tests of isoforms ...",
            self.0[0].samples,
            self.0.len()
        );
        let paths = self.0.iter().map(|source| source.classes.as_path());
        let each = draws::bytes_each(paths, (self.0[0].samples, false))?;
        let memory = ctx.resources.limits().memory_bytes;
        let workers = draws::workers(threads, each, memory, self.0.len());
        let request = ResourceRequest::compute(threads as u64, each * workers as u64);
        let _claim = ctx
            .resources
            .reserve("bootstrap samples", request, ctx.fence)?;
        let cache = DrawCache::of(ctx.project.config);
        let result = draws::each(
            &self.0,
            threads,
            workers,
            |source| &source.run,
            |source, threads| source.provide(ctx, cache.as_ref(), threads),
        );
        if let Some(cache) = &cache {
            cache.report();
        }
        result
    }
}

impl Source {
    /// Take the samples from the cache, or draw them and keep them there.
    fn provide(&self, ctx: StageCtx<'_>, cache: Option<&DrawCache>, threads: usize) -> Result<()> {
        let Some(cache) = cache else {
            return self.draw(ctx, threads);
        };
        let fence = ctx.fence;
        let (table, _) = abundance::run_paths(&ctx.project.paths.quant_run_dir(&self.run));
        let seed = run_seed(ctx.project.config.quant.bootstrap_seed, &self.run);
        let drawn = (self.samples, seed);
        let origin = Origin::of(&self.run, (&self.classes, &table), drawn, fence)?;
        if cache.take(&origin, &self.summary, fence)? {
            return Ok(());
        }
        self.draw(ctx, threads)?;
        cache.put(&origin, &self.summary, fence)
    }

    fn draw(&self, ctx: StageCtx<'_>, threads: usize) -> Result<()> {
        let fence = ctx.fence;
        let (table, _) = abundance::run_paths(&ctx.project.paths.quant_run_dir(&self.run));
        let table = ManifestArtifact::snapshot_checked("ABUNDANCE", &table, fence)?;
        let info =
            std::fs::read(QuantArtifacts::for_run(ctx.project.paths, &self.run).run_info_json)?;
        let (transcripts, lengths) = transcripts(&table, &serde_json::from_slice(&info)?, fence)?;
        let classes = RunClasses::read(&self.classes, &self.run, transcripts)?;
        let seed = run_seed(ctx.project.config.quant.bootstrap_seed, &self.run);
        let summary = classes.summary((self.samples, seed), &lengths, threads, fence)?;
        if let Some(directory) = self.summary.parent() {
            std::fs::create_dir_all(directory)?;
        }
        rnaa_storage::util::publish_file(
            &self.summary,
            |staged| summary.write(staged.as_file_mut(), fence),
            fence,
        )
    }
}

/// The transcripts that a run was counted for, with their effective lengths.
pub(crate) fn transcripts(
    abundance: &ManifestArtifact,
    run_info: &serde_json::Value,
    fence: &Fence<'_>,
) -> Result<(Transcripts, Vec<f64>)> {
    let number = |name: &str| {
        let value = run_info[name].as_u64();
        value.with_context(|| format!("run_info.json has no {name:?}"))
    };
    let mut transcripts = Transcripts {
        names: Vec::new(),
        lengths: Vec::new(),
        k: number("k-mer length")?.try_into()?,
        index_version: number("index_version")?,
    };
    let mut effective = Vec::new();
    abundance::visit(abundance, fence, |row| {
        transcripts.names.push(row.target_id.to_owned());
        transcripts.lengths.push(row.length as u32);
        effective.push(row.eff_length);
        Ok(())
    })?;
    Ok((transcripts, effective))
}
