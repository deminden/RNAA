//! Whether an analysis can also test transcripts.
use rnaa_stages::deseq2::isoforms::memory_bytes;
use rnaa_storage::{ProjectConfig, ProjectPaths, QuantArtifacts, RunRecord};

/// Decide from the settings and the files of the runs, and say why not.
pub(super) fn possible(
    paths: &ProjectPaths,
    config: &ProjectConfig,
    runs: &[RunRecord],
    lrt: bool,
) -> anyhow::Result<bool> {
    if !config.deseq2.isoforms {
        return Ok(false);
    }
    let left_out = |reason: String| {
        eprintln!("note: isoforms are not tested: {reason}");
        tracing::warn!(%reason, "isoforms are not tested");
        Ok(false)
    };
    if lrt {
        return left_out(
            "their tests are Wald tests, and deseq2.reduced_design asks for a likelihood ratio"
                .into(),
        );
    }
    let sizes: Vec<u64> = runs
        .iter()
        .filter_map(|run| {
            let summary = QuantArtifacts::for_run(paths, &run.run_accession).bootstrap_summary;
            Some(std::fs::metadata(summary).ok()?.len())
        })
        .collect();
    let Some(&size) = sizes.first() else {
        return left_out(
            "no run has bootstrap samples. RNAA 0.13 and later make them with the counts; see docs/guide.md#genes-and-isoforms"
                .into(),
        );
    };
    // The file has two numbers for each transcript.
    let transcripts = size / 16;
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
    if sizes.len() < runs.len() {
        eprintln!(
            "note: {} of {} runs have bootstrap samples; the uncertainty of the isoform counts is taken from them",
            sizes.len(),
            runs.len()
        );
    }
    Ok(true)
}
