//! Native quantification, bounded input preflight and ownership checkpoints.
mod mapping;
use mapping::*;
mod estimate;
use super::*;
use crate::fastq::{
    CheckedFastq, DecodeBudget, FastqInputs, FastqSummary, ScratchRelease, ShapeAdmission,
    StreamingBounds,
};
pub use estimate::ASSUMED_FRAGMENTS;
use estimate::*;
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
        let direct = destination.extraction.and_then(|extraction| {
            let root = &destination.paths.root;
            direct::take(root, &run.run_accession, extraction, self, config)
        });
        let in_memory = direct.is_some();
        let mut one_thread = effective.quant.threads == 1;
        if let Some(mapped) = &direct {
            one_thread = mapped.one_thread;
            // The memory was reserved for this number.
            effective.quant.threads = effective.quant.threads.min(mapped.run.estimate.threads);
        }
        let config = &effective;
        let artifacts = QuantArtifacts::for_run(destination.paths, &run.run_accession);
        let out_dir = &artifacts.out_dir;
        let started_at = now_rfc3339();
        let start_time = unix_seconds();
        let (mapped, cache_allocation, mut input_lineage) = match direct {
            Some(direct) => {
                let trimmed = destination.inputs.iter();
                let trimmed = trimmed.filter(|input| input.is_trimmed_fastq()).cloned();
                let trimmed = trimmed.collect();
                let Mapped {
                    mut run,
                    cache_allocation,
                    ..
                } = direct;
                run.claim_threads(config.quant.threads, admission, fence)?;
                (run, cache_allocation, trimmed)
            }
            None => {
                let plan = self.plan_run(run, &destination.inputs, config, admission, fence)?;
                let mapped = self.map_run(&plan, config, admission, out_dir, fence)?;
                (mapped, plan.cache_allocation, plan.inputs.into_inputs())
            }
        };
        let MappedRun {
            index,
            estimate,
            counts,
            orientations,
            fastq_execution,
            library_orientation,
            pairing_check,
        } = mapped;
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
        let (result, observed, mut input, options) = em(
            &index,
            counts,
            paired,
            settings.is_some(),
            one_thread,
            config,
        )?;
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
                fragments: match (paired, observed.fragment_lengths()) {
                    (true, Some(lengths)) => Fragments::Observed(lengths.to_vec()),
                    (true, None) => Fragments::Given {
                        mean: options.quant.mean_fragment_length,
                        sd: options.quant.fragment_length_sd,
                    },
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
                    requested_bytes: cache_allocation.requested_bytes(),
                    allocated_bytes: estimate.match_cache_bytes,
                    mapping_workers: cache_allocation.workers(),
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
        bind_quant_request(&mut manifest, destination.request, in_memory, fence)?;
        ProducedQuant::write(
            artifacts,
            manifest,
            destination.reference_binding,
            manifest_limit,
            fence,
        )
    }
}

fn match_cache(config: &ProjectConfig) -> Result<kallistors::pseudoalign::MatchCacheSize> {
    kallistors::pseudoalign::MatchCacheSize::from_bytes(config.quant.match_cache_bytes()?)
        .map_err(|error| anyhow::anyhow!("invalid quant match cache: {error}"))
}

/// Class counts of a run, with those of both orientations if requested.
type Counts = (EcCounts, Option<OrientationCounts>);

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

/// Settings and estimates for one run, fixed before its claim is acquired.
struct RunPlan {
    cache_allocation: kallistors::pseudoalign::MatchCacheAllocation,
    inputs: FastqInputs,
    index_plan: QuantIndexPlan,
    /// Mates that are paired although the run was not declared or stored so.
    assumed_pairs: Option<pairing::AssumedPairs>,
    /// The reads come from memory.
    live: bool,
}

/// A mapped run with its part of the index and its memory.
pub(crate) struct Mapped {
    run: MappedRun,
    cache_allocation: kallistors::pseudoalign::MatchCacheAllocation,
    /// Whether the command counts with one thread, which decides the order of the sums.
    one_thread: bool,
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
