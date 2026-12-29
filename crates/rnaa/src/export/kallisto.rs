//! The bootstrap samples of exported runs in the file format of kallisto.
use anyhow::{Context, Result};
use rnaa_formats::draws_h5::Draws;
use rnaa_ingest::quant::{Kallisto, write_kallisto};
use rnaa_storage::{Fence, ManifestArtifact, QuantArtifacts};
use std::{
    fs::{self, File},
    path::{Path, PathBuf},
};

/// Write `bootstraps.h5` into each directory of a run that has only the compact samples.
pub(crate) fn run(directories: &[PathBuf]) -> Result<()> {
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
            runs.retain(|run| run.join(QuantArtifacts::BOOTSTRAP_DRAWS).exists());
            runs.sort();
            runs
        };
        if runs.is_empty() {
            anyhow::bail!(
                "{} has no run with bootstrap samples from `rnaa export --per-run` or a queue",
                directory.display()
            );
        }
        for run in runs {
            let target = run.join(QuantArtifacts::BOOTSTRAPS);
            if !target.exists() {
                convert(&run, &target)
                    .with_context(|| format!("cannot convert {}", run.display()))?;
                written += 1;
            }
        }
    }
    println!("written\t{written}");
    Ok(())
}

fn convert(run: &Path, target: &Path) -> Result<()> {
    let fence = &Fence::never();
    let samples = File::open(run.join(QuantArtifacts::BOOTSTRAP_DRAWS))?;
    let samples = Draws::read(samples, None, fence)?.samples();
    let abundance = run.join(QuantArtifacts::ABUNDANCE_H5);
    let abundance = ManifestArtifact::snapshot_checked("ABUNDANCE.H5", &abundance, fence)?;
    let (mut names, mut lengths) = (Vec::new(), Vec::new());
    let (mut effective_lengths, mut counts) = (Vec::new(), Vec::new());
    rnaa_stages::abundance::visit(&abundance, fence, |row| {
        names.push(row.target_id.to_owned());
        lengths.push(row.length as u32);
        effective_lengths.push(row.eff_length);
        counts.push(row.est_counts);
        Ok(())
    })?;
    if samples.iter().any(|sample| sample.len() != counts.len()) {
        anyhow::bail!("the bootstrap samples belong to another reference");
    }
    let info: serde_json::Value =
        serde_json::from_slice(&fs::read(run.join(QuantArtifacts::RUN_INFO))?)?;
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
    let threads = rnaa_runtime::usage::available_threads();
    write_kallisto(staged.as_file_mut(), run, values, &samples, threads)?;
    staged.persist(target)?;
    Ok(())
}

/// The umask of the user still applies.
fn like_others() -> fs::Permissions {
    use std::os::unix::fs::PermissionsExt;
    fs::Permissions::from_mode(0o666)
}
