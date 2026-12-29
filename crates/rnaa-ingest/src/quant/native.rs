//! Native quantification, bounded input preflight and ownership checkpoints.
use super::*;
use crate::fastq::{
    CheckedFastq, DecodeBudget, FastqInputs, FastqSummary, ScratchRelease, ShapeAdmission,
    StreamingBounds,
};
use index_group::RunLease;
use kallistors::classes::Fragments;
use kallistors::pseudoalign::{EcCounts, OrientationCounts, PseudoalignOptions, Strand};
use rnaa_runtime::metrics::{self, Counter};
use rnaa_storage::{
    Fence,
    config::{QuantStrand, ReadSummaryDetail},
    error::{Condition, condition, tag},
    resources::{ExecutionResources, ReservationSnapshot},
    util::{HashingWriter, publish_file},
};
use std::{
    io::{BufWriter, Cursor, Read, Write},
    ops::ControlFlow,
};

mod outputs;
mod streaming;
use outputs::{Auxiliary, QuantOutput, write_abundance, write_run_info};

#[derive(serde::Serialize)]
struct QuantParameters<'a> {
    engine: &'static str,
    engine_version: &'static str,
    algorithm_version: u32,
    payload_format: &'static str,
    preprocess_requested: bool,
    strand: QuantStrand,
    #[serde(skip_serializing_if = "Option::is_none")]
    library_orientation: Option<orientation::Evidence>,
    #[serde(skip_serializing_if = "Option::is_none")]
    unique_counts: Option<unique::Summary>,
    #[serde(skip_serializing_if = "Option::is_none")]
    library: Option<UsedLibrary>,
    threads: usize,
    match_cache: MatchCacheParameters,
    layout: &'static str,
    single_fragment_length: Option<f64>,
    single_fragment_sd: Option<f64>,
    index: String,
    index_sha256: &'a str,
    index_execution: &'a QuantIndexStats,
    resource_execution: QuantExecution,
    fastq_execution: FastqSummary,
    reference_manifest: String,
    // Retain preprocessing provenance when only the trimmed reads remain.
    input_lineage: Vec<ManifestArtifact>,
}

/// How the reads were used, if not as two files or one of a declared layout.
#[derive(serde::Serialize)]
struct UsedLibrary {
    #[serde(skip_serializing_if = "Option::is_none")]
    declared_layout: Option<&'static str>,
    layout_used: &'static str,
    #[serde(flatten)]
    taken_from_reads: Option<crate::joined::Facts>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pairing_check: Option<pairing::PairingCheck>,
}

impl UsedLibrary {
    fn new(run: &RunRecord, pairing_check: Option<pairing::PairingCheck>) -> Option<Self> {
        let change = run.layout_change();
        (change.is_some() || pairing_check.is_some()).then(|| Self {
            declared_layout: change.map(|change| change.evidence.declared_layout.as_str()),
            layout_used: run.library_layout.as_str(),
            taken_from_reads: change.map(Into::into),
            pairing_check,
        })
    }
}

#[derive(serde::Serialize)]
struct MatchCacheParameters {
    scope: &'static str,
    requested_bytes: usize,
    allocated_bytes: u64,
    mapping_workers: usize,
}

#[derive(serde::Serialize)]
struct QuantExecution {
    estimate: resources::QuantResources,
    reservations: Vec<ReservationSnapshot>,
}

impl QuantIndexGroup {
    /// Quantify one run against this group's authenticated index.
    pub fn quantify(
        &self,
        run: &RunRecord,
        index_path: &Path,
        destination: QuantDestination<'_>,
        config: &ProjectConfig,
        admission: &ExecutionResources,
        fence: &Fence<'_>,
    ) -> Result<ProducedQuant> {
        let measurement = rnaa_runtime::metrics::Measurement::start();
        if index_path != self.index_path() {
            return Err(Condition::InputChanged.with_message(
                "quant worker group's frozen reference index changed; retry with the current reference",
            ));
        }
        let mut effective = config.clone();
        let cpu_limit = usize::try_from(admission.limits().cpu_threads).unwrap_or(usize::MAX);
        effective.quant.threads = config.quant.threads.clamp(1, cpu_limit);
        let plan = self.plan_run(run, &destination.inputs, &effective, admission, fence)?;
        let config = &effective;
        let artifacts = QuantArtifacts::for_run(destination.paths, &run.run_accession);
        let out_dir = &artifacts.out_dir;
        let started_at = now_rfc3339();
        let start_time = unix_seconds();
        let MappedRun {
            index,
            estimate,
            counts,
            orientations,
            fastq_execution,
            library_orientation,
            pairing_check,
        } = self.map_run(&plan, config, admission, out_dir, fence)?;
        if let Some(evidence) = &library_orientation {
            evidence.warn_if_conflicting(&run.run_accession, config.quant.strand);
        }
        let paired = fastq_execution.paired;
        let genes = match destination.reference_binding {
            Some(reference)
                if orientations.is_some()
                    || config.quant.read_summary != ReadSummaryDetail::None =>
            {
                Some(self.genes(&index, &reference.mapping, fence)?)
            }
            None if orientations.is_some() => {
                anyhow::bail!("unique fragments need a prepared reference")
            }
            _ => None,
        };
        let unique = genes
            .as_deref()
            .zip(orientations.as_ref())
            .map(|(genes, orientations)| genes.count(&counts, orientations));
        let classes = genes
            .as_deref()
            .and_then(|genes| read_summary::Classes::of(&counts, genes, config.quant.read_summary));
        let settings = bootstraps::Settings::of(&config.quant);
        let seed = settings
            .as_ref()
            .map(|settings| settings.seed_for(&run.run_accession));
        let strand = library_orientation
            .as_ref()
            .and_then(|evidence| orientation::engine_filter(evidence.applied));
        let (result, observed, mut input, options) =
            em(&index, counts, paired, settings.is_some(), config)?;
        let reads = classes
            .zip(genes.as_deref())
            .map(|(classes, genes)| classes.finish(&result, genes));
        fence.poll()?;
        fs::create_dir_all(out_dir)
            .with_context(|| format!("failed to create {}", out_dir.display()))?;
        let writer = QuantOutput {
            generation: destination.generation,
            fence,
            // HFS+ cannot qualify a freshly written file for the digest cache.
            hash_on_write: rnaa_storage::filesystem::type_name(out_dir).as_deref() == Some("hfs"),
        };
        let unique_table = unique
            .as_ref()
            .map(|unique| {
                writer.write("UNIQUE_COUNTS.TSV", &artifacts.unique_counts, |output| {
                    unique.write(output, fence)
                })
            })
            .transpose()?;
        let unique = unique.map(|unique| unique.summary);
        let call = format!("rnaa quant {}", run.run_accession);
        let mut optional: Vec<_> = unique_table.into_iter().collect();
        if config.quant.keep_classes {
            let mapped = classes::Mapped::new(input, orientations);
            let info = classes::Info {
                run: &run.run_accession,
                processed: observed.processed,
                strand,
                fragments: match (paired, &observed.fragment_length_hist) {
                    (true, lengths) => Fragments::Observed(lengths.clone().unwrap_or_default()),
                    (false, _) => Fragments::Given {
                        mean: config.quant.single_fragment_length,
                        sd: config.quant.single_fragment_sd,
                    },
                },
                config: &config.quant,
                start_time: &start_time,
            };
            optional.push(writer.write("CLASSES.KEC", &artifacts.classes, |output| {
                mapped.write(output, out_dir, &index, info)
            })?);
            input = mapped.into_input();
        }
        if let (Some(settings), Some(seed)) = (&settings, seed) {
            let source = bootstraps::Source {
                input: &input,
                effective_lengths: &result.eff_lengths,
                options: options.quant,
                seed,
            };
            let threads = options.threads;
            let samples = settings
                .kept
                .then(|| source.all(settings.samples, threads))
                .transpose()?;
            let summary = match &samples {
                Some(samples) => source.summary_of(samples)?,
                None => source.summary(settings.samples, threads, fence)?,
            };
            let path = &artifacts.bootstrap_summary;
            optional.push(writer.write("BOOTSTRAP_SUMMARY.H5", path, |output| {
                summary.write(output, fence)
            })?);
            if let Some(samples) = &samples {
                let version = format!("kallistors {}", rnaa_storage::engines::KALLISTORS);
                let names: Vec<_> = index.transcript_names.iter().map(String::as_str).collect();
                let values = bootstraps::Kallisto {
                    names: &names,
                    lengths: &index.transcript_lengths,
                    counts: &result.est_counts,
                    effective_lengths: &result.eff_lengths,
                    processed: observed.processed,
                    fragment_lengths: observed.fragment_length_hist.as_deref(),
                    index_version: index.index_version,
                    version: &version,
                    call: &call,
                    start_time: &start_time,
                };
                optional.push(
                    writer.write("BOOTSTRAPS.H5", &artifacts.bootstraps, |output| {
                        bootstraps::write_kallisto(output, out_dir, values, samples, threads)
                    })?,
                );
            }
        }
        drop((input, options));
        let abundance = write_abundance(&artifacts.abundance_h5, &index, &result, &writer)?;
        let stats = write_run_info(
            &artifacts.run_info_json,
            &index,
            &result,
            &observed,
            Auxiliary {
                start_time,
                call,
                bootstraps: settings.as_ref().map(|settings| settings.samples).zip(seed),
                paired,
                maximum: estimate.output_bytes,
                unique: unique.clone(),
                reads,
            },
            config,
            &writer,
        )?;

        self.verify(fence)?;
        let index_execution = self.stats();
        let manifest_limit = estimate.output_bytes;
        let envelope = StageManifest::completed("quant", run.run_accession.clone(), started_at);
        let mut input_lineage = plan.inputs.into_inputs();
        input_lineage.extend(destination.preprocessing_inputs);
        let mut manifest = StageManifest {
            parameters: serde_json::to_value(QuantParameters {
                engine: "kallistors",
                engine_version: rnaa_storage::engines::KALLISTORS,
                algorithm_version: super::QUANT_ALGORITHM_VERSION,
                payload_format: rnaa_formats::quant_h5::FORMAT,
                preprocess_requested: config.quant.preprocess,
                strand: config.quant.strand,
                library_orientation,
                unique_counts: unique,
                library: UsedLibrary::new(run, pairing_check),
                threads: config.quant.threads,
                match_cache: MatchCacheParameters {
                    scope: "per_run_across_mapping_threads",
                    requested_bytes: plan.cache_allocation.requested_bytes(),
                    allocated_bytes: estimate.match_cache_bytes,
                    mapping_workers: plan.cache_allocation.workers(),
                },
                layout: if paired { "paired" } else { "single" },
                single_fragment_length: (!paired).then_some(config.quant.single_fragment_length),
                single_fragment_sd: (!paired).then_some(config.quant.single_fragment_sd),
                index: index_path.display().to_string(),
                index_sha256: &index_execution.index_sha256,
                index_execution: &index_execution,
                resource_execution: QuantExecution {
                    estimate,
                    reservations: index.snapshots(),
                },
                fastq_execution,
                reference_manifest: destination.reference_manifest.display().to_string(),
                input_lineage,
            })?,
            tool_versions: tool_versions(),
            input_artifacts: destination.inputs,
            output_artifacts: [abundance, stats].into_iter().chain(optional).collect(),
            notes: vec!["Quantification performed in-process by kallistors. RNAA quant HDF5 schema 1 stores exact counts, TPM and lengths; execution observations remain in run_info.json and this manifest. Transcript TSV/CSV is an export projection.".to_string()],
            ..envelope
        };
        manifest.set_execution_metrics(&measurement)?;
        bind_quant_request(&mut manifest, destination.request, fence)?;
        ProducedQuant::write(
            artifacts,
            manifest,
            destination.reference_binding,
            manifest_limit,
            fence,
        )
    }

    /// Capture read identities and inspect the index layout under a fixed-buffer claim.
    fn plan_run(
        &self,
        run: &RunRecord,
        witnesses: &[ManifestArtifact],
        config: &ProjectConfig,
        admission: &ExecutionResources,
        fence: &Fence<'_>,
    ) -> Result<RunPlan> {
        config.quant.validate()?;
        let cache_allocation = match_cache(config)?
            .allocation(config.quant.threads)
            .map_err(|error| anyhow::anyhow!("invalid quant match cache allocation: {error}"))?;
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
        let mut index_plan = self.preflight(fence)?;
        index_plan.bootstraps = config.quant.bootstraps;
        index_plan.keep_bootstraps = config.quant.keep_bootstraps;
        if config.quant.strand == QuantStrand::Auto && !index_plan.positional {
            anyhow::bail!(
                "automatic library orientation requires a quant index group configured for strandedness sampling"
            );
        }
        index_plan.check_memory_limit(admission.limits().memory_bytes, config.quant.threads)?;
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
        })
    }

    fn map_run(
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
            let index = self.acquire(&estimate, estimate.run_request(out_dir), admission, fence)?;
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

fn match_cache(config: &ProjectConfig) -> Result<kallistors::pseudoalign::MatchCacheSize> {
    kallistors::pseudoalign::MatchCacheSize::from_bytes(config.quant.match_cache_bytes()?)
        .map_err(|error| anyhow::anyhow!("invalid quant match cache: {error}"))
}

/// Pseudoalign the input lanes on a scoped mapping thread.
fn pseudoalign(
    index: &kallistors::pseudoalign::BifrostIndex,
    sources: &FastqInputs,
    bounds: StreamingBounds,
    config: &ProjectConfig,
    match_cache: kallistors::pseudoalign::MatchCacheSize,
    (admit_shape, release): (Option<&ShapeAdmission<'_>>, Option<&ScratchRelease<'_>>),
    fence: &Fence<'_>,
) -> Result<Option<(Mapped, FastqSummary, Option<orientation::Evidence>)>> {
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

/// Class counts of a run, with those of both orientations if requested.
type Mapped = (EcCounts, Option<OrientationCounts>);

fn map_with_orientation<'a>(
    index: &kallistors::pseudoalign::BifrostIndex,
    first: &mut CheckedFastq<'a>,
    mut second: Option<&mut CheckedFastq<'a>>,
    (requested, unique): (QuantStrand, bool),
    mut options: PseudoalignOptions,
    threads: usize,
    fence: &Fence<'_>,
) -> Result<(Mapped, Option<orientation::Evidence>)> {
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

fn mapping_error(error: kallistors::Error) -> anyhow::Error {
    let message = anyhow::anyhow!("kallistors pseudoalignment failed: {error}");
    match condition(&error.into()) {
        Some(condition) => tag(message, condition),
        None => message,
    }
}

#[cfg(test)]
mod input_tests;
#[cfg(test)]
mod tests;

fn count_reads<R: kallistors::io::ReadSource + kallistors::io::PackedSeqBatchSource + Send>(
    index: &kallistors::pseudoalign::BifrostIndex,
    mut first: R,
    second: Option<R>,
    options: PseudoalignOptions,
    threads: usize,
    unique: bool,
) -> kallistors::Result<Mapped> {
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

/// Fragment length mean and standard deviation for effective lengths.
fn fragment_model(
    paired: bool,
    fragment_length_stats: Option<&kallistors::pseudoalign::FragmentLengthStats>,
    config: &ProjectConfig,
) -> (f64, f64) {
    if paired {
        // kallistors estimates paired effective lengths from the observed fragment histogram.
        let mean = fragment_length_stats
            .and_then(|stats| stats.mean())
            .unwrap_or(200.0);
        let sd = fragment_length_stats
            .and_then(|stats| stats.sd())
            .unwrap_or(20.0);
        (mean, sd)
    } else {
        // Preserve kallisto's conservative single-end defaults used by RNAA's previous stage.
        (
            config.quant.single_fragment_length,
            config.quant.single_fragment_sd,
        )
    }
}

/// Mapping observations: read counts and the fragment and bias evidence.
struct Observed {
    processed: u64,
    aligned: u64,
    unique: u64,
    bias: Option<kallistors::bias::BiasCounts>,
    fragment_length_hist: Option<Vec<u32>>,
}

/// What drawing samples needs beside the classes.
struct EmOptions {
    quant: kallistors::quant::QuantOptions,
    threads: usize,
    _idle: Option<rnaa_runtime::spare::Loan>,
}

/// Estimate abundances from the equivalence-class counts.
fn em(
    index: &kallistors::pseudoalign::BifrostIndex,
    mapped: kallistors::pseudoalign::EcCounts,
    paired: bool,
    bootstraps: bool,
    config: &ProjectConfig,
) -> Result<(
    kallistors::quant::QuantResult,
    Observed,
    kallistors::quant::EcCountsInput,
    EmOptions,
)> {
    let unique = kallistors::pseudoalign::unique_pseudoaligned_reads(&mapped);
    let kallistors::pseudoalign::EcCounts {
        ec_list,
        counts,
        reads_processed,
        reads_aligned,
        bias,
        fragment_length_hist,
        fragment_length_stats,
        ..
    } = mapped;
    let ec_input = kallistors::quant::EcCountsInput {
        ec_list: kallistors::ec::EcList { classes: ec_list },
        counts,
    };
    let (mean_fragment_length, fragment_length_sd) =
        fragment_model(paired, fragment_length_stats.as_ref(), config);
    let quant_options = kallistors::quant::QuantOptions {
        mean_fragment_length,
        fragment_length_sd,
        ..kallistors::quant::QuantOptions::default()
    };
    let threads = config.quant.threads.max(1);
    // One thread alone sums in another order than several.
    let alone = match paired {
        true if config.quant.fragment_length_threads > 0 => config.quant.sampling_threads() == 1,
        _ => threads == 1,
    };
    let idle = (!alone || bootstraps)
        .then(|| rnaa_runtime::spare::borrow(16_usize.saturating_sub(threads)));
    let more = threads + idle.as_ref().map_or(0, |idle| idle.0);
    let phase = rnaa_runtime::metrics::phase("quant.em");
    let result = kallistors::quant::em_quantify_grouped(
        &ec_input,
        &index.transcript_lengths,
        fragment_length_hist.as_deref(),
        quant_options,
        if alone { 1 } else { more.max(2) },
    )
    .map_err(|err| anyhow::anyhow!("kallistors quantification failed: {err}"))?;
    drop(phase);
    let observed = Observed {
        processed: reads_processed,
        aligned: reads_aligned,
        unique,
        bias,
        fragment_length_hist,
    };
    let options = EmOptions {
        quant: quant_options,
        threads: more,
        _idle: idle,
    };
    Ok((result, observed, ec_input, options))
}

/// Settings and estimates for one run, fixed before its claim is acquired.
struct RunPlan {
    cache_allocation: kallistors::pseudoalign::MatchCacheAllocation,
    inputs: FastqInputs,
    index_plan: QuantIndexPlan,
    /// Mates that are paired although the run was not declared or stored so.
    assumed_pairs: Option<pairing::AssumedPairs>,
}

struct MappedRun {
    index: RunLease,
    estimate: resources::QuantResources,
    counts: EcCounts,
    orientations: Option<OrientationCounts>,
    fastq_execution: FastqSummary,
    library_orientation: Option<orientation::Evidence>,
    pairing_check: Option<pairing::PairingCheck>,
}

fn tool_versions() -> BTreeMap<String, String> {
    BTreeMap::from([
        (
            "kallistors".to_string(),
            rnaa_storage::engines::KALLISTORS.to_string(),
        ),
        ("rnaa".to_string(), env!("CARGO_PKG_VERSION").to_string()),
    ])
}

fn unix_seconds() -> String {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap_or_default()
        .as_secs()
        .to_string()
}
