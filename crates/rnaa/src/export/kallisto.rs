//! Bootstrap samples for exported runs in the file format of kallisto.
use crate::analysis::isoforms;
use anyhow::{Context, Result};
use rnaa_ingest::quant::{Kallisto, classes::RunClasses, write_kallisto};
use rnaa_storage::{Fence, ManifestArtifact, QuantArtifacts};
use std::{
    fs,
    path::{Path, PathBuf},
};

/// Write `bootstraps.h5` into each directory of a run that has only its classes.
pub(crate) fn run(directories: &[PathBuf], samples: u32) -> Result<()> {
    anyhow::ensure!(
        (1..=1000).contains(&samples),
        "--bootstraps must be from 1 to 1000"
    );
    let mut written = 0;
    for directory in directories {
        let runs = if directory.join(QuantArtifacts::ABUNDANCE_H5).exists() {
            vec![directory.clone()]
        } else {
            let entries = fs::read_dir(directory)
                .with_context(|| format!("cannot open {}", directory.display()))?;
            let mut runs = entries
                .map(|entry| Ok(entry?.path()))
                .collect::<Result<Vec<_>>>()?;
            runs.retain(|run| run.join(QuantArtifacts::CLASSES).exists());
            runs.sort();
            runs
        };
        if runs.is_empty() {
            anyhow::bail!(
                "{} has no run with {} from `rnaa export --per-run` or a queue",
                directory.display(),
                QuantArtifacts::CLASSES
            );
        }
        for run in runs {
            let target = run.join(QuantArtifacts::BOOTSTRAPS);
            if target.exists() {
                eprintln!("note: {} exists and is kept", target.display());
                continue;
            }
            draw(&run, &target, samples)
                .with_context(|| format!("no bootstraps for {}", run.display()))?;
            written += 1;
        }
    }
    println!("written\t{written}");
    Ok(())
}

fn draw(run: &Path, target: &Path, samples: u32) -> Result<()> {
    let fence = &Fence::never();
    let read = |name: &str| -> Result<serde_json::Value> {
        Ok(serde_json::from_slice(&fs::read(run.join(name))?)?)
    };
    let info = read(QuantArtifacts::RUN_INFO)?;
    let description = read(super::per_run::DESCRIPTION)?;
    let accession = description["run_accession"].as_str().unwrap_or_default();
    let abundance = run.join(QuantArtifacts::ABUNDANCE_H5);
    let abundance = ManifestArtifact::snapshot_checked("ABUNDANCE.H5", &abundance, fence)?;
    let mut counts = Vec::new();
    rnaa_stages::abundance::visit(&abundance, fence, |row| {
        counts.push(row.est_counts);
        Ok(())
    })?;
    let (transcripts, effective_lengths) = isoforms::transcripts(&abundance, &info, fence)?;
    let (names, lengths) = (transcripts.names.clone(), transcripts.lengths.clone());
    let classes = RunClasses::read(&run.join(QuantArtifacts::CLASSES), accession, transcripts)?;
    let seed = classes.seed.context("the classes name no seed")?;
    let threads = rnaa_runtime::usage::available_threads();
    let samples = classes.draw((samples, seed), &effective_lengths, threads)?;
    let text = |name: &str| info[name].as_str().unwrap_or_default();
    let histogram: Option<Vec<u32>> =
        serde_json::from_value(info["rnaa_quant"]["fragment_length_hist"].clone())?;
    let names: Vec<_> = names.iter().map(String::as_str).collect();
    let mut staged = tempfile::Builder::new()
        .prefix(".rnaa-")
        .permissions(like_others())
        .tempfile_in(run)?;
    let values = Kallisto {
        names: &names,
        lengths: &lengths,
        counts: &counts,
        effective_lengths: &effective_lengths,
        processed: info["n_processed"].as_u64().unwrap_or_default(),
        fragment_lengths: histogram.as_deref(),
        index_version: info["index_version"].as_u64().unwrap_or_default(),
        version: text("kallisto_version"),
        call: text("call"),
        start_time: text("start_time"),
    };
    write_kallisto(staged.as_file_mut(), run, values, &samples, threads)?;
    staged.persist(target)?;
    Ok(())
}

/// The umask of the user still applies.
pub(super) fn like_others() -> fs::Permissions {
    use std::os::unix::fs::PermissionsExt;
    fs::Permissions::from_mode(0o666)
}
