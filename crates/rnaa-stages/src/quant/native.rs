//! Native quantification, bounded input preflight and ownership checkpoints.
use super::*;

impl Quantifier for QuantIndexGroup {
    fn quantify(
        &self,
        run: &RunRecord,
        fastqs: &[VerifiedFile],
        reference: &ReferenceBundle,
        paths: &ProjectPaths,
        config: &ProjectConfig,
    ) -> Result<QuantArtifacts> {
        self.quantify_checked(run, fastqs, reference, paths, config, &|| Ok(()))
    }
}

impl QuantIndexGroup {
    pub fn quantify_checked(
        &self,
        run: &RunRecord,
        fastqs: &[VerifiedFile],
        reference: &ReferenceBundle,
        paths: &ProjectPaths,
        config: &ProjectConfig,
        check: &impl Fn() -> Result<()>,
    ) -> Result<QuantArtifacts> {
        self.quantify_with_resources(
            RunReads { run, fastqs },
            reference,
            paths,
            config,
            None,
            check,
        )
    }

    pub fn quantify_with_resources(
        &self,
        reads: RunReads<'_>,
        reference: &ReferenceBundle,
        paths: &ProjectPaths,
        config: &ProjectConfig,
        admission: Option<&rnaa_core::resources::ExecutionResources>,
        check: &impl Fn() -> Result<()>,
    ) -> Result<QuantArtifacts> {
        let RunReads { run, fastqs } = reads;
        let mut effective = config.clone();
        if let Some(context) = admission {
            effective.quant.threads = effective
                .quant
                .threads
                .max(1)
                .min(usize::try_from(context.limits().cpu_threads).unwrap_or(usize::MAX));
        }
        let config = &effective;
        let RunPlan {
            match_cache,
            cache_allocation,
            plan,
            estimate,
        } = self.plan_run(run, fastqs, reference, config, admission, check)?;
        let staging_parent = std::env::temp_dir();
        let out_dir = paths.quant_run_dir(&run.run_accession, &config.quant.engine);
        if out_dir.join("abundance.tsv").exists() {
            anyhow::bail!(
                "native HDF5 quantification requires a fresh output directory; preserve the existing TSV generation as history"
            );
        }
        let index = self.acquire(
            reference,
            &estimate,
            estimate.run_request(&staging_parent, &out_dir),
            admission,
            check,
        )?;
        check()?;
        let prepared = plan.prepare_in(&staging_parent, check)?;
        let read2 = prepared.read2.as_ref();
        fs::create_dir_all(&out_dir)
            .with_context(|| format!("failed to create {}", out_dir.display()))?;

        let started_at = now_rfc3339();
        let start_time = unix_seconds();
        check()?;

        let mapped = pseudoalign(&index, &prepared, config, match_cache)?;
        let (result, observed) = em(&index, mapped, read2.is_some(), config, check)?;
        check()?;
        let abundance_h5 = out_dir.join("abundance.h5");
        let run_info_json = out_dir.join("run_info.json");
        let manifest_path = out_dir.join("rnaa_quant_manifest.json");
        let call = format!("rnaa quant {}", run.run_accession);
        write_abundance(&abundance_h5, &index, &result, check)?;
        write_run_info(
            &run_info_json,
            &index,
            &result,
            &observed,
            Auxiliary {
                start_time,
                call,
                paired: read2.is_some(),
            },
            config,
        )?;

        let upstream_inputs = upstream_inputs(&prepared, paths, run, config);
        self.verify(reference)?;
        plan.verify_sources(check)?;
        let index_execution = self.stats();
        let manifest = StageManifest {
            schema_version: 1,
            stage: "quant".to_string(),
            id: run.run_accession.clone(),
            started_at,
            finished_at: now_rfc3339(),
            parameters: json!({
                "engine": "kallistors",
                "engine_version": crate::engines::KALLISTORS,
                "algorithm_version": 3,
                "payload_format": rnaa_formats::quant_h5::FORMAT,
                "preprocess_requested": config.quant.preprocess,
                "strand": config.quant.strand,
                "threads": config.quant.threads.max(1),
                "match_cache": {
                    "scope": "per_run_across_mapping_threads",
                    "requested_bytes": cache_allocation.requested_bytes(),
                    "allocated_bytes": cache_allocation.total_bytes(),
                    "mapping_workers": cache_allocation.workers(),
                },
                "layout": if read2.is_some() { "paired" } else { "single" },
                "single_fragment_length": if read2.is_none() { Some(config.quant.single_fragment_length) } else { None },
                "single_fragment_sd": if read2.is_none() { Some(config.quant.single_fragment_sd) } else { None },
                "index": reference.kallisto_index_path.display().to_string(),
                "index_sha256": index_execution.index_sha256,
                "index_execution": index_execution,
                "resource_execution": {"estimate":estimate,"reservations":index.snapshots()},
                "fastq_execution": prepared.summary,
                "reference_manifest": reference.manifest_path.display().to_string()
            }),
            tool_versions: tool_versions(),
            input_artifacts: plan.inputs().iter().cloned().chain(upstream_inputs).collect(),
            output_artifacts: output_witnesses(&[&abundance_h5, &run_info_json])?,
            notes: vec!["Quantification performed in-process by kallistors. RNAA quant HDF5 schema 1 stores exact counts, TPM and lengths; execution observations remain in run_info.json and this manifest. Transcript TSV/CSV is an export projection.".to_string()],
        };
        write_json_pretty(&manifest_path, &manifest)?;

        Ok(QuantArtifacts {
            run_accession: run.run_accession.clone(),
            out_dir,
            abundance_h5,
            run_info_json,
            manifest_path,
        })
    }

    /// Validate settings, inspect the reads and index, and estimate resources
    /// under a short scan claim.
    fn plan_run(
        &self,
        run: &RunRecord,
        fastqs: &[VerifiedFile],
        reference: &ReferenceBundle,
        config: &ProjectConfig,
        admission: Option<&rnaa_core::resources::ExecutionResources>,
        check: &impl Fn() -> Result<()>,
    ) -> Result<RunPlan> {
        config.quant.validate()?;
        let match_cache =
            kallistors::pseudoalign::MatchCacheSize::from_bytes(config.quant.match_cache_bytes()?)
                .map_err(|error| anyhow::anyhow!("invalid quant match cache: {error}"))?;
        let cache_allocation = match_cache
            .allocation(config.quant.threads)
            .map_err(|error| anyhow::anyhow!("invalid quant match cache allocation: {error}"))?;
        let fastq_limits = crate::fastq::FastqLimits::try_from(&config.quant)?;
        let scanning =
            self.acquire_scan(admission, resources::scan_request(fastq_limits)?, check)?;
        let index_plan = self.preflight(reference, check)?;
        index_plan.check_memory_limit(
            config.resources.limits()?.memory_bytes,
            config.quant.threads,
        )?;
        let plan =
            crate::fastq::FastqPlan::inspect(run.library_layout, fastqs, fastq_limits, check)?;
        let estimate = resources::QuantResources::estimate(
            &index_plan,
            &plan,
            config.quant.threads,
            cache_allocation.total_bytes() as u64,
        )
        .map_err(rnaa_core::resources::ResourceAdmissionError::new)?;
        drop(scanning);
        Ok(RunPlan {
            match_cache,
            cache_allocation,
            plan,
            estimate,
        })
    }
}

/// Pseudoalign the prepared reads on a scoped mapping thread.
fn pseudoalign(
    index: &kallistors::pseudoalign::BifrostIndex,
    prepared: &crate::fastq::PreparedFastqs,
    config: &ProjectConfig,
    match_cache: kallistors::pseudoalign::MatchCacheSize,
) -> Result<kallistors::pseudoalign::EcCounts> {
    let strand = match config.quant.strand {
        rnaa_core::config::QuantStrand::Unstranded => kallistors::pseudoalign::Strand::Unstranded,
        rnaa_core::config::QuantStrand::Forward => kallistors::pseudoalign::Strand::Forward,
        rnaa_core::config::QuantStrand::Reverse => kallistors::pseudoalign::Strand::Reverse,
    };
    let options = kallistors::pseudoalign::PseudoalignOptions {
        match_cache_size: match_cache,
        ..Default::default()
    };
    let threads = config.quant.threads.max(1);
    std::thread::scope(|scope| -> Result<_> {
        std::thread::Builder::new()
            .spawn_scoped(scope, || -> Result<_> {
                let _phase = rnaa_runtime::metrics::phase("quant.pseudoalign");
                let mut reader1 = input::open(&prepared.read1, &prepared.summary, 0)?;
                let ec_counts = if let Some(read2) = prepared.read2.as_ref() {
                    let mut reader2 = input::open(read2, &prepared.summary, 1)?;
                    kallistors::pseudoalign::pseudoalign_paired_bifrost_with_options_threaded(
                        index,
                        &mut reader1,
                        &mut reader2,
                        strand,
                        options,
                        threads,
                    )
                } else {
                    kallistors::pseudoalign::pseudoalign_single_end_bifrost_with_options_threaded(
                        index,
                        &mut reader1,
                        strand,
                        None,
                        options,
                        threads,
                    )
                };
                ec_counts.map_err(|err| anyhow::anyhow!("kallistors pseudoalignment failed: {err}"))
            })?
            .join()
            .map_err(|_| anyhow::anyhow!("quant mapping thread panicked"))?
    })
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

/// How the run was called, recorded beside (not inside) the payload.
struct Auxiliary {
    start_time: String,
    call: String,
    paired: bool,
}

/// Estimate abundances from the equivalence-class counts.
fn em(
    index: &kallistors::pseudoalign::BifrostIndex,
    mapped: kallistors::pseudoalign::EcCounts,
    paired: bool,
    config: &ProjectConfig,
    check: &impl Fn() -> Result<()>,
) -> Result<(kallistors::quant::QuantResult, Observed)> {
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
    check()?;
    let quant_options = kallistors::quant::QuantOptions {
        mean_fragment_length,
        fragment_length_sd,
        ..kallistors::quant::QuantOptions::default()
    };
    let _phase = rnaa_runtime::metrics::phase("quant.em");
    let result = kallistors::quant::em_quantify_with_fragment_histogram_threaded(
        &ec_input,
        &index.transcript_lengths,
        None,
        bias.as_ref(),
        fragment_length_hist.as_deref(),
        quant_options,
        config.quant.threads.max(1),
    )
    .map_err(|err| anyhow::anyhow!("kallistors quantification failed: {err}"))?;
    let observed = Observed {
        processed: reads_processed,
        aligned: reads_aligned,
        unique,
        bias,
        fragment_length_hist,
    };
    Ok((result, observed))
}

/// Publish the abundance payload: exact counts, TPM and lengths.
fn write_abundance(
    path: &std::path::Path,
    index: &kallistors::pseudoalign::BifrostIndex,
    result: &kallistors::quant::QuantResult,
    check: &impl Fn() -> Result<()>,
) -> Result<()> {
    let target_names = index
        .transcript_names
        .iter()
        .map(String::as_str)
        .collect::<Vec<_>>();
    rnaa_core::util::publish_file(path, |staged| {
        rnaa_formats::quant_h5::write(
            fs::File::create(staged)?,
            rnaa_formats::quant_h5::QuantValues {
                ids: &target_names,
                lengths: &index.transcript_lengths,
                effective_lengths: &result.eff_lengths,
                counts: &result.est_counts,
                tpm: &result.tpm,
            },
            check,
        )
    })
}

fn write_run_info(
    run_info_json: &std::path::Path,
    index: &kallistors::pseudoalign::BifrostIndex,
    result: &kallistors::quant::QuantResult,
    observed: &Observed,
    auxiliary: Auxiliary,
    config: &ProjectConfig,
) -> Result<()> {
    let Observed {
        processed: reads_processed,
        aligned: reads_aligned,
        unique,
        ref bias,
        ref fragment_length_hist,
    } = *observed;
    let Auxiliary {
        start_time,
        call,
        paired,
    } = auxiliary;
    kallistors::quant::RunInfo {
        n_targets: index.transcript_names.len(),
        n_bootstraps: 0,
        n_processed: reads_processed,
        n_pseudoaligned: reads_aligned,
        n_unique: unique,
        p_pseudoaligned: if reads_processed == 0 {
            0.0
        } else {
            reads_aligned as f64 * 100.0 / reads_processed as f64
        },
        p_unique: if reads_processed == 0 {
            0.0
        } else {
            unique as f64 * 100.0 / reads_processed as f64
        },
        kallisto_version: format!("kallistors {}", crate::engines::KALLISTORS),
        index_version: index.index_version,
        kmer_length: index.k as u32,
        start_time,
        call,
    }
    .write_json(run_info_json)
    .map_err(|err| anyhow::anyhow!("failed to write kallistors run info: {err}"))?;
    // Preserve auxiliary observations from the former kallisto HDF5 without
    // letting call/time or fragment/bias diagnostics change a downstream
    // matrix identity when the exact imported abundance values are equal.
    let mut info: serde_json::Value = serde_json::from_slice(&fs::read(run_info_json)?)?;
    info["rnaa_quant"] = json!({
        "payload_format": rnaa_formats::quant_h5::FORMAT,
        "fragment_length_hist": fragment_length_hist,
        "bias_observed": bias.as_ref().map(|value| &value.counts),
        "bias_normalized": result.post_bias,
        "single_fragment_length": if !paired { Some(config.quant.single_fragment_length) } else { None },
        "single_fragment_sd": if !paired { Some(config.quant.single_fragment_sd) } else { None },
    });
    write_json_pretty(run_info_json, &info)
}

/// For trimmed reads, the original inputs recorded by preprocessing.
fn upstream_inputs(
    prepared: &crate::fastq::PreparedFastqs,
    paths: &ProjectPaths,
    run: &RunRecord,
    config: &ProjectConfig,
) -> Vec<ManifestArtifact> {
    if matches!(
        prepared.read1_kind,
        rnaa_core::ArtifactKind::FastqTrimmedR1 | rnaa_core::ArtifactKind::FastqTrimmedSingle
    ) {
        fs::read(
            paths
                .preprocess_run_dir(&run.run_accession, &config.quant.engine)
                .join("rnaa_preprocess_manifest.json"),
        )
        .ok()
        .and_then(|raw| serde_json::from_slice::<StageManifest>(&raw).ok())
        .map(|manifest| manifest.input_artifacts)
        .unwrap_or_default()
    } else {
        Vec::new()
    }
}

/// Settings and estimates for one run, fixed before its claim is acquired.
struct RunPlan {
    match_cache: kallistors::pseudoalign::MatchCacheSize,
    cache_allocation: kallistors::pseudoalign::MatchCacheAllocation,
    plan: crate::fastq::FastqPlan,
    estimate: resources::QuantResources,
}

fn tool_versions() -> BTreeMap<String, String> {
    BTreeMap::from([
        (
            "kallistors".to_string(),
            crate::engines::KALLISTORS.to_string(),
        ),
        ("rnaa".to_string(), env!("CARGO_PKG_VERSION").to_string()),
    ])
}

/// Witnesses of the payload and run information, kinds named by file.
fn output_witnesses(paths: &[&std::path::PathBuf]) -> Result<Vec<ManifestArtifact>> {
    paths
        .iter()
        .map(|path| {
            Ok(ManifestArtifact {
                kind: path
                    .file_name()
                    .unwrap_or_default()
                    .to_string_lossy()
                    .to_ascii_uppercase(),
                path: path.display().to_string(),
                checksum_type: "sha256".to_string(),
                checksum: compute_sha256(path)?,
                bytes: file_size(path).unwrap_or_default(),
            })
        })
        .collect()
}

fn unix_seconds() -> String {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap_or_default()
        .as_secs()
        .to_string()
}
