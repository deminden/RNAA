//! The abundance and run statistics files of a run.
use super::*;

/// How the run was called, recorded beside (not inside) the payload.
pub(super) struct Auxiliary {
    pub start_time: String,
    pub call: String,
    /// Number of bootstrap samples and the seed of this run.
    pub bootstraps: Option<(u32, u64)>,
    pub paired: bool,
    pub maximum: u64,
    pub unique: Option<unique::Summary>,
    pub reads: Option<read_summary::ReadSummary>,
}

/// Publish the abundance payload: exact counts, TPM and lengths.
pub(super) fn write_abundance(
    path: &std::path::Path,
    index: &kallistors::pseudoalign::BifrostIndex,
    result: &kallistors::quant::QuantResult,
    writer: &QuantOutput<'_>,
) -> Result<ManifestArtifact> {
    let target_names = index
        .transcript_names
        .iter()
        .map(String::as_str)
        .collect::<Vec<_>>();
    writer.write("ABUNDANCE.H5", path, |output| {
        rnaa_formats::quant_h5::write(
            output,
            rnaa_formats::quant_h5::QuantValues {
                ids: &target_names,
                lengths: &index.transcript_lengths,
                effective_lengths: &result.eff_lengths,
                counts: &result.est_counts,
                tpm: &result.tpm,
            },
            writer.fence,
        )
    })
}

/// Draw the bootstrap samples, and publish their spread and, if they are kept, all of them.
pub(super) fn write_bootstraps(
    (settings, source, threads): (&bootstraps::Settings, bootstraps::Source<'_>, usize),
    (index, result, observed): (
        &kallistors::pseudoalign::BifrostIndex,
        &kallistors::quant::QuantResult,
        &Observed,
    ),
    (call, start_time): (&str, &str),
    artifacts: &QuantArtifacts,
    writer: &QuantOutput<'_>,
) -> Result<Vec<ManifestArtifact>> {
    let samples = settings
        .kept
        .then(|| source.all(settings.samples, threads))
        .transpose()?;
    let summary = match &samples {
        Some(samples) => source.summary_of(samples)?,
        None => source.summary(settings.samples, threads, writer.fence)?,
    };
    let path = &artifacts.bootstrap_summary;
    let mut written = vec![writer.write("BOOTSTRAP_SUMMARY.H5", path, |output| {
        summary.write(output, writer.fence)
    })?];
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
            call,
            start_time,
        };
        written.push(
            writer.write("BOOTSTRAPS.H5", &artifacts.bootstraps, |output| {
                bootstraps::write_kallisto(output, &artifacts.out_dir, values, samples, threads)
            })?,
        );
    }
    Ok(written)
}

pub(super) fn write_run_info(
    run_info_json: &std::path::Path,
    index: &kallistors::pseudoalign::BifrostIndex,
    result: &kallistors::quant::QuantResult,
    observed: &Observed,
    auxiliary: Auxiliary,
    config: &ProjectConfig,
    writer: &QuantOutput<'_>,
) -> Result<ManifestArtifact> {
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
        bootstraps,
        paired,
        maximum,
        unique: unique_counts,
        reads,
    } = auxiliary;
    writer.fence.poll()?;
    // Preserve the one-decimal percentages of the engine's JSON output.
    let percent = |count: u64| {
        let value = if reads_processed == 0 {
            0.0
        } else {
            count as f64 * 100.0 / reads_processed as f64
        };
        format!("{value:.1}").parse::<f64>()
    };
    let mut info = json!({
        "n_targets": index.transcript_names.len(),
        "n_bootstraps": bootstraps.map_or(0, |(samples, _)| samples),
        "n_processed": reads_processed,
        "n_pseudoaligned": reads_aligned,
        "n_unique": unique,
        "p_pseudoaligned": percent(reads_aligned)?,
        "p_unique": percent(unique)?,
        "kallisto_version": format!("kallistors {}", rnaa_storage::engines::KALLISTORS),
        "index_version": index.index_version,
        "k-mer length": index.k as u32,
        "start_time": start_time,
        "call": call,
        "rnaa_quant": {
            "payload_format": rnaa_formats::quant_h5::FORMAT,
            "fragment_length_hist": fragment_length_hist,
            "bias_observed": bias.as_ref().map(|value| &value.counts),
            "bias_normalized": result.post_bias,
            "single_fragment_length": (!paired).then_some(config.quant.single_fragment_length),
            "single_fragment_sd": (!paired).then_some(config.quant.single_fragment_sd),
        },
    });
    if let (true, Some(lengths)) = (paired, fragment_length_hist) {
        let samples: u64 = lengths.iter().map(|&count| u64::from(count)).sum();
        info["rnaa_quant"]["fragment_length_samples"] = samples.into();
        info["rnaa_quant"]["fragment_length_threads"] = config.quant.sampling_threads().into();
    }
    if paired && observed.fragment_lengths().is_none() {
        let (mean, sd) = estimate::fragment_model(true, None, config);
        info["rnaa_quant"]["assumed_fragment_length"] = json!({"mean": mean, "sd": sd});
    }
    if let Some((_, seed)) = bootstraps {
        // Numbers of this size lose digits in programs that read them as floats.
        info["rnaa_quant"]["bootstrap_seed"] = seed.to_string().into();
    }
    if let Some(unique_counts) = unique_counts {
        info["rnaa_quant"]["unique_counts"] = serde_json::to_value(unique_counts)?;
    }
    if let Some(reads) = reads {
        info["rnaa_quant"]["reads"] = serde_json::to_value(reads)?;
    }
    writer.write("RUN_INFO.JSON", run_info_json, |output| {
        rnaa_runtime::json::encode_checked(
            BufWriter::with_capacity(64 * 1024, output),
            &info,
            Some(maximum),
            rnaa_runtime::json::Layout::Pretty,
            writer.fence,
        )?;
        Ok(())
    })
}

pub(super) struct QuantOutput<'a> {
    pub generation: &'a Generation,
    pub fence: &'a Fence<'a>,
    pub hash_on_write: bool,
}

impl QuantOutput<'_> {
    pub fn write(
        &self,
        kind: &str,
        path: &Path,
        encode: impl FnOnce(&mut dyn Write) -> Result<()>,
    ) -> Result<ManifestArtifact> {
        let digest = publish_file(
            path,
            |staged| {
                let file = staged.as_file_mut();
                if self.hash_on_write {
                    let mut output = HashingWriter::new(file);
                    encode(&mut output)?;
                    Ok(Some(output.finish().1))
                } else {
                    encode(file)?;
                    Ok(None)
                }
            },
            self.fence,
        )?;
        self.generation.protect_payload_files([path], self.fence)?;
        if let Some(digest) = digest {
            metrics::add(Counter::Sha256Bytes, digest.bytes);
            metrics::add_digest_bytes(path, digest.bytes);
            Ok(ManifestArtifact::from_digest(kind, path, digest))
        } else {
            ManifestArtifact::snapshot_checked(kind, path, self.fence)
        }
    }
}
