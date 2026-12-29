//! Whether an analysis can also test transcripts, and the samples that it needs for it.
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
use std::{
    path::PathBuf,
    sync::{Mutex, atomic::AtomicUsize, atomic::Ordering},
};

/// Threads that one run uses well.
const RUN_THREADS: usize = 8;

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
        let started = std::time::Instant::now();
        eprintln!(
            "drawing {} bootstrap samples for each of {} runs, for this and later tests of isoforms ...",
            self.0[0].samples,
            self.0.len()
        );
        let mut each = 0;
        for source in &self.0 {
            let bytes = RunClasses::draw_bytes(&source.classes, source.samples, RUN_THREADS)?;
            each = each.max(bytes);
        }
        let memory = ctx.resources.limits().memory_bytes;
        let workers = (threads / RUN_THREADS)
            .min(usize::try_from(memory / each.max(1)).unwrap_or(usize::MAX))
            .clamp(1, self.0.len());
        let request = ResourceRequest::compute(threads as u64, each * workers as u64);
        let _claim = ctx
            .resources
            .reserve("bootstrap samples", request, ctx.fence)?;
        let next = AtomicUsize::new(0);
        let done = AtomicUsize::new(0);
        let failed = Mutex::new(None);
        std::thread::scope(|scope| {
            for worker in 0..workers {
                let share = threads / workers + usize::from(worker < threads % workers);
                let (next, done, failed) = (&next, &done, &failed);
                scope.spawn(move || {
                    while let Some(source) = self.0.get(next.fetch_add(1, Ordering::Relaxed)) {
                        let result = source.draw(ctx, share.max(1));
                        if let Err(error) = result {
                            next.store(self.0.len(), Ordering::Relaxed);
                            failed.lock().unwrap().get_or_insert(error);
                            return;
                        }
                        let done = done.fetch_add(1, Ordering::Relaxed) + 1;
                        eprintln!(
                            "bootstrap samples\t{done}/{}\t{}\t{:.0} s",
                            self.0.len(),
                            source.run,
                            started.elapsed().as_secs_f64()
                        );
                    }
                });
            }
        });
        failed.into_inner().unwrap().map_or(Ok(()), Err)
    }
}

impl Source {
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
