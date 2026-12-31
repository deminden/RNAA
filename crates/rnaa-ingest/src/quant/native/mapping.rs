//! Mapping the reads of a run.
use super::*;

/// Pseudoalign the input lanes on a scoped mapping thread.
pub(super) fn pseudoalign(
    index: &kallistors::pseudoalign::BifrostIndex,
    sources: &FastqInputs,
    bounds: StreamingBounds,
    config: &ProjectConfig,
    match_cache: kallistors::pseudoalign::MatchCacheSize,
    (admit_shape, release): (Option<&ShapeAdmission<'_>>, Option<&ScratchRelease<'_>>),
    fence: &Fence<'_>,
) -> Result<Option<(Counts, FastqSummary, Option<orientation::Evidence>)>> {
    // Without a setting, the sample is that of the threads in use.
    let sampling = config.quant.fragment_length_threads;
    let options = PseudoalignOptions {
        match_cache_size: match_cache,
        fragment_length_threads: (sampling > 0).then_some(sampling),
        reuse_repeated_reads: resources::reuses_repeated_reads(sources),
        ..Default::default()
    };
    let threads = config.quant.threads.max(1);
    let elide_metadata = !resources::paired_record_trace(sources.paired(), threads);
    let mapped = std::thread::scope(|scope| -> Result<_> {
        std::thread::Builder::new()
            .spawn_scoped(scope, || -> Result<_> {
                let _phase = rnaa_runtime::metrics::phase("quant.pseudoalign");
                let mut budget = DecodeBudget::new(sources.limits.max_decoded_bytes);
                if let Some(release) = release {
                    budget = budget.with_scratch_release(release);
                }
                if sources.paired() {
                    budget = budget.with_paired_shape(bounds);
                }
                let stream = |mate| {
                    CheckedFastq::new(sources, mate, bounds, &budget, fence)
                        .elide_metadata(elide_metadata)
                        .parallel_gzip(crate::fastq::parallel_gzip(threads))
                        .with_shape_admission(
                            crate::fastq::mapper_batch_records(sources.paired()),
                            admit_shape,
                        )
                };
                let mut first = stream(0);
                let mut second = sources.paired().then(|| stream(1));
                let aligned = map_with_orientation(
                    index,
                    &mut first,
                    second.as_mut(),
                    (config.quant.strand, config.quant.unique_counts),
                    options,
                    threads,
                    fence,
                );
                let Some(((mapped, orientation), summary)) =
                    first.finish_engine(second, aligned)?
                else {
                    return Ok(None);
                };
                if mapped.0.reads_processed != summary.fragments {
                    anyhow::bail!("mapper did not count all admitted FASTQ fragments");
                }
                Ok(Some((mapped, summary, orientation)))
            })?
            .join()
            .map_err(|_| anyhow::anyhow!("quant mapping thread panicked"))?
    });
    sources.recheck_on_failure(mapped, fence)
}

pub(super) fn map_with_orientation<'a>(
    index: &kallistors::pseudoalign::BifrostIndex,
    first: &mut CheckedFastq<'a>,
    mut second: Option<&mut CheckedFastq<'a>>,
    (requested, unique): (QuantStrand, bool),
    mut options: PseudoalignOptions,
    threads: usize,
    fence: &Fence<'_>,
) -> Result<(Counts, Option<orientation::Evidence>)> {
    if requested == QuantStrand::Unstranded {
        return count_reads(
            index,
            kallistors::io::FastqReader::new(first),
            second.map(kallistors::io::FastqReader::new),
            options,
            threads,
            unique,
        )
        .map(|counts| (counts, None))
        .map_err(mapping_error);
    }
    let limit = orientation::PREFIX_BYTES_PER_MATE;
    let first_prefix = first.replay_prefix(limit)?;
    let second_prefix = second
        .as_deref_mut()
        .map(|reader| reader.replay_prefix(limit))
        .transpose()?;
    let mut evidence = orientation::infer(
        index,
        &first_prefix,
        second_prefix.as_deref(),
        options,
        fence,
    )?;
    let applied = if requested == QuantStrand::Auto {
        evidence.inferred.unwrap_or(QuantStrand::Unstranded)
    } else {
        requested
    };
    // `Strand::Forward` and `Strand::Reverse` of the engine select k-mers by
    // their direction in the graph, not reads by library orientation.
    options.strand_specific = orientation::engine_filter(applied);
    if options.strand_specific.is_some() && !evidence.position_annotations {
        anyhow::bail!("the reference index has no strand annotations; prepare the reference again");
    }
    evidence.applied = applied;
    let first = kallistors::io::FastqReader::new(Cursor::new(first_prefix).chain(first));
    let second = second.map(|reader| {
        kallistors::io::FastqReader::new(
            Cursor::new(second_prefix.unwrap_or_default()).chain(reader),
        )
    });
    let counts =
        count_reads(index, first, second, options, threads, unique).map_err(mapping_error)?;
    Ok((counts, Some(evidence)))
}

pub(super) fn count_reads<
    R: kallistors::io::ReadSource + kallistors::io::PackedSeqBatchSource + Send,
>(
    index: &kallistors::pseudoalign::BifrostIndex,
    mut first: R,
    second: Option<R>,
    options: PseudoalignOptions,
    threads: usize,
    unique: bool,
) -> kallistors::Result<Counts> {
    use kallistors::pseudoalign as engine;
    let strand = Strand::Unstranded;
    match (second, unique) {
        (Some(mut second), true) => engine::pseudoalign_paired_bifrost_oriented_threaded(
            index,
            &mut first,
            &mut second,
            options,
            threads,
        )
        .map(|(counts, orientations)| (counts, Some(orientations))),
        (None, true) => engine::pseudoalign_single_end_bifrost_oriented_threaded(
            index, &mut first, options, threads,
        )
        .map(|(counts, orientations)| (counts, Some(orientations))),
        (Some(mut second), false) => engine::pseudoalign_paired_bifrost_with_options_threaded(
            index,
            &mut first,
            &mut second,
            strand,
            options,
            threads,
        )
        .map(|counts| (counts, None)),
        (None, false) => engine::pseudoalign_single_end_bifrost_with_options_threaded(
            index, &mut first, strand, None, options, threads,
        )
        .map(|counts| (counts, None)),
    }
}

impl QuantIndexGroup {
    /// Capture read identities and inspect the index layout under a fixed-buffer claim.
    pub(super) fn plan_run(
        &self,
        run: &RunRecord,
        witnesses: &[ManifestArtifact],
        config: &ProjectConfig,
        admission: &ExecutionResources,
        fence: &Fence<'_>,
    ) -> Result<RunPlan> {
        config.quant.validate()?;
        let cache_allocation = allocate_cache(config)?;
        let fastq_limits = crate::fastq::FastqLimits::try_from(&config.quant)?;
        let trimmed = witnesses.iter().any(ManifestArtifact::is_trimmed_fastq);
        let fastqs = witnesses.iter().filter(|file| {
            if trimmed {
                file.is_trimmed_fastq()
            } else {
                file.is_raw_fastq()
            }
        });
        let paths = fastqs.clone().map(|file| Path::new(&file.path));
        let scanning =
            self.acquire_scan(admission, crate::fastq::capture_request(paths)?, fence)?;
        let index_plan = self.plan_index(config, admission, fence)?;
        let inputs = FastqInputs::from_witnesses(
            run.library_layout,
            fastq_limits,
            fastqs.cloned().collect(),
            fence,
        )?;
        drop(scanning);
        Ok(RunPlan {
            cache_allocation,
            inputs,
            index_plan,
            assumed_pairs: pairing::AssumedPairs::of(run),
            live: false,
        })
    }

    fn plan_index(
        &self,
        config: &ProjectConfig,
        admission: &ExecutionResources,
        fence: &Fence<'_>,
    ) -> Result<QuantIndexPlan> {
        let mut plan = self.preflight(fence)?;
        plan.bootstraps = config.quant.bootstraps;
        plan.keep_bootstraps = config.quant.keep_bootstraps;
        if config.quant.strand == QuantStrand::Auto && !plan.positional {
            anyhow::bail!(
                "automatic library orientation requires a quant index group configured for strandedness sampling"
            );
        }
        plan.check_memory_limit(admission.limits().memory_bytes, config.quant.threads)?;
        Ok(plan)
    }

    /// Map reads while they are trimmed. `output` is where the run will be written.
    pub(crate) fn map_live(
        &self,
        run: &RunRecord,
        reads: direct::Arriving,
        config: &ProjectConfig,
        admission: &ExecutionResources,
        output: &Path,
        fence: &Fence<'_>,
    ) -> Result<Mapped> {
        config.quant.validate()?;
        let plan = RunPlan {
            cache_allocation: allocate_cache(config)?,
            index_plan: self.plan_index(config, admission, fence)?,
            inputs: FastqInputs::live(
                reads.readers,
                crate::fastq::FastqLimits::try_from(&config.quant)?,
                reads.fragments,
                reads.text_bytes,
            )?,
            assumed_pairs: pairing::AssumedPairs::of(run),
            live: true,
        };
        Ok(Mapped {
            run: self.map_run(&plan, config, admission, output, fence)?,
            cache_allocation: plan.cache_allocation,
            one_thread: reads.one_thread,
        })
    }

    pub(super) fn map_run(
        &self,
        plan: &RunPlan,
        config: &ProjectConfig,
        admission: &ExecutionResources,
        out_dir: &std::path::Path,
        fence: &Fence<'_>,
    ) -> Result<MappedRun> {
        let limits = admission.limits();
        let threads = plan.cache_allocation.workers() as u64;
        let live_memory = self.stream_memory_hint(admission, threads)?;
        let (estimate, bounds, cache) = resources::QuantResources::for_stream(
            &plan.index_plan,
            &plan.inputs,
            plan.cache_allocation,
            limits,
            live_memory,
        )?;
        let map = |estimate: resources::QuantResources, bounds| {
            let mut request = estimate.run_request(out_dir);
            if plan.live {
                // The job that decodes and trims has claimed the threads.
                request.cpu_threads = 0;
            }
            let index = self.acquire(&estimate, request, admission, fence)?;
            streaming::map(
                index,
                plan,
                (estimate, bounds, cache),
                config,
                admission,
                fence,
            )
        };
        let bounds = match map(estimate, bounds)? {
            ControlFlow::Continue(mapped) => return Ok(mapped),
            ControlFlow::Break(_) if plan.live => {
                return Err(Condition::ResourceRefused
                    .with_message("mapping needs more memory for the reads as they arrive"));
            }
            ControlFlow::Break(observed) => observed,
        };
        // Acquire the observed prefix before reopening the same witnessed inputs.
        let estimate = resources::QuantResources::streaming_estimate(
            &plan.index_plan,
            &plan.inputs,
            config.quant.threads,
            cache.total_bytes() as u64,
            bounds,
        )?;
        match map(estimate, bounds)? {
            ControlFlow::Continue(mapped) => Ok(mapped),
            ControlFlow::Break(_) => plan.inputs.recheck_on_failure(
                Err(Condition::ResourceRefused.with_message(
                    "quantification could not grow its FASTQ reservation after restarting",
                )),
                fence,
            ),
        }
    }
}

fn allocate_cache(config: &ProjectConfig) -> Result<kallistors::pseudoalign::MatchCacheAllocation> {
    match_cache(config)?
        .allocation(config.quant.threads)
        .map_err(|error| anyhow::anyhow!("invalid quant match cache allocation: {error}"))
}

impl MappedRun {
    /// Counts from memory take up threads again for the estimates.
    pub(super) fn claim_threads(
        &mut self,
        threads: usize,
        admission: &ExecutionResources,
        fence: &Fence<'_>,
    ) -> Result<()> {
        let mut request = self.index.reservation.snapshot().requested.clone();
        request.cpu_threads = threads as u64;
        let mut waiting = rnaa_storage::resources::CapacityWait::new(admission.timeout());
        while let Some(reason) = self.index.reservation.try_resize(request.clone())? {
            fence.poll()?;
            index_group::wait(&mut waiting, Some(reason))?;
        }
        Ok(())
    }
}
