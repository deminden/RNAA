//! Bootstrap samples for exported runs in the file format of kallisto.
use super::drawn::{Drawn, publish};
use anyhow::{Context, Result};
use rnaa_ingest::quant::write_kallisto;
use rnaa_storage::{Fence, QuantArtifacts};
use std::{
    fs,
    path::{Path, PathBuf},
};

pub(crate) fn check_number(samples: u32) -> Result<()> {
    anyhow::ensure!(
        (1..=1000).contains(&samples),
        "--bootstraps must be from 1 to 1000"
    );
    Ok(())
}

/// The runs in directories from `rnaa export --per-run` or a queue. Each can be a single
/// run, or have a directory for each of its runs.
pub(super) fn runs_in(directories: &[PathBuf]) -> Result<Vec<QuantArtifacts>> {
    let mut all = Vec::new();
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
            let text = fs::read(run.join(super::per_run::DESCRIPTION))
                .with_context(|| format!("{} is not from RNAA", run.display()))?;
            let description: serde_json::Value = serde_json::from_slice(&text)?;
            let accession = description["run_accession"].as_str().unwrap_or_default();
            all.push(QuantArtifacts::in_directory(accession, run));
        }
    }
    Ok(all)
}

/// The index that an exported run was counted with.
pub(super) fn index_of(run: &QuantArtifacts) -> Option<String> {
    let text = fs::read(run.out_dir.join(super::per_run::DESCRIPTION)).ok()?;
    let description: serde_json::Value = serde_json::from_slice(&text).ok()?;
    Some(description["reference_index_sha256"].as_str()?.to_owned())
}

/// Write `bootstraps.h5` into each directory of a run that has only its classes.
pub(crate) fn run(directories: &[PathBuf], samples: u32) -> Result<()> {
    check_number(samples)?;
    let mut written = 0;
    for run in runs_in(directories)? {
        if run.bootstraps.exists() {
            eprintln!("note: {} exists and is kept", run.bootstraps.display());
            continue;
        }
        draw(&run, samples)
            .with_context(|| format!("no bootstraps for {}", run.out_dir.display()))?;
        written += 1;
    }
    println!("written\t{written}");
    Ok(())
}

fn draw(run: &QuantArtifacts, samples: u32) -> Result<()> {
    let threads = rnaa_runtime::usage::available_threads();
    let drawn = Drawn::new(run, samples, None, threads, &Fence::never())?;
    publish(&run.bootstraps, |staged: &Path| {
        let mut output = fs::File::options().write(true).open(staged)?;
        drawn.with_table(|table| {
            write_kallisto(&mut output, &run.out_dir, table, &drawn.samples, threads)
        })
    })
}
