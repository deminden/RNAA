//! Bring the counts of a queue into a project, to analyse them there.
use super::files::{Outcome, Queue, read_json};
use crate::ingest::sampling;
use anyhow::{Context, Result, bail};
use rnaa_ingest::quant::declare_external_quant_batch;
use rnaa_storage::{
    Database, Fence, ManifestArtifact, ProjectConfig, ProjectPaths, QuantArtifacts, RunState,
    error::Condition,
};
use std::{
    collections::HashMap,
    fs::{self, File},
    io::{BufWriter, Write},
    path::Path,
};

/// What the export of a run says about it.
#[derive(serde::Deserialize)]
struct Exported {
    rnaa_version: String,
    reference_index_sha256: String,
    files: Vec<ExportedFile>,
}

#[derive(serde::Deserialize)]
struct ExportedFile {
    name: String,
    bytes: u64,
    sha256: String,
}

impl Exported {
    /// The file as it was exported.
    fn verified(&self, directory: &Path, name: &str) -> Result<Option<ManifestArtifact>> {
        let Some(file) = self.files.iter().find(|file| file.name == name) else {
            return Ok(None);
        };
        let path = directory.join(name);
        let witness = ManifestArtifact::from_sha256(name, &path, file.sha256.clone(), file.bytes);
        if !witness.matches_file()? {
            bail!("{} changed after it was written", path.display());
        }
        Ok(Some(witness))
    }
}

/// Lay the counts of one run beside those that the project made itself.
fn import(source: &Path, exported: &Exported, target: &Path, fence: &Fence<'_>) -> Result<()> {
    fs::create_dir_all(target)?;
    let abundance = exported
        .verified(source, QuantArtifacts::ABUNDANCE_H5)?
        .with_context(|| format!("{} has no abundance table", source.display()))?;
    let mut table = BufWriter::new(File::create(
        target.join(QuantArtifacts::EXTERNAL_ABUNDANCE),
    )?);
    rnaa_stages::abundance::export_hdf5(&abundance, &mut table, b'\t', fence)?;
    table.flush()?;
    for name in [
        QuantArtifacts::BOOTSTRAP_SUMMARY,
        QuantArtifacts::CLASSES,
        QuantArtifacts::RUN_INFO,
        QuantArtifacts::UNIQUE_COUNTS,
        QuantArtifacts::EXTERNAL_TRIMMING,
    ] {
        if let Some(file) = exported.verified(source, name)? {
            file.copy_into(&mut File::create(target.join(name))?, fence)?;
        }
    }
    Ok(())
}

/// How a paired-end run was mapped, by its manifest.
fn sampling_threads(source: &Path) -> Result<Option<usize>> {
    let path = source.join("manifests/quant.json");
    if !path.exists() {
        return Ok(None);
    }
    let manifest: serde_json::Value = read_json(&path)?;
    Ok(sampling::recorded(
        &manifest["parameters"]["request"]["parameters"],
    ))
}

pub(super) fn run(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    directory: &Path,
) -> Result<()> {
    let (queue, description) = Queue::open(directory)?;
    let selection = db
        .selected_reference()?
        .context("this project has no prepared reference; run `rnaa refs prepare` first")?;
    let index = &selection.index.checksum;
    if description.reference_index_sha256 != *index {
        bail!("the queue was counted with another reference than this project has");
    }
    let runs: HashMap<_, _> = db
        .list_active_runs_for_progress()?
        .into_iter()
        .map(|run| (run.run_accession.clone(), run))
        .collect();
    let snapshot = queue.snapshot()?;
    let fence = &Fence::never();
    let wanted = config.quant.sampling_threads();
    let (mut collected, mut present, mut foreign, mut open) = (0, 0, 0, 0);
    for unit in queue.units()? {
        let Some(run) = runs.get(&unit.run) else {
            foreign += 1;
            continue;
        };
        if snapshot.of(&unit.run).outcome() != Some(Outcome::Done) {
            open += 1;
            continue;
        }
        if run.state == RunState::QuantDone {
            present += 1;
            continue;
        }
        let source = queue.directory("runs").join(&unit.run);
        let exported: Exported = read_json(&source.join("rnaa_run.json"))?;
        if exported.reference_index_sha256 != *index {
            bail!("{} was counted with another reference", unit.run);
        }
        if !config.quant.mix_fragment_length_threads
            && let Some(threads) = sampling_threads(&source)?
            && threads != wanted
        {
            return Err(Condition::InvalidConfiguration.with_message(format_args!(
                "{} was counted with {threads} mapping threads, and paired-end runs of this project use {wanted}, so that their counts differ slightly. \
                 Set quant.fragment_length_threads = {threads} in rnaa.toml if the project has no others, or quant.mix_fragment_length_threads = true to accept both",
                unit.run
            )));
        }
        let target = paths.quant_run_dir(&unit.run);
        import(&source, &exported, &target, fence)
            .with_context(|| format!("cannot collect {}", unit.run))?;
        let provenance = format!(
            "counted by RNAA {} in the queue {}; its manifests are in {}",
            exported.rnaa_version,
            directory.display(),
            source.join("manifests").display()
        );
        declare_external_quant_batch(
            [(unit.run.as_str(), &target)],
            selection.index.path(),
            &provenance,
        )?;
        db.set_run_state(&unit.run, RunState::QuantDone, None)?;
        crate::ingest::fragments::note(db, &unit.run, &target.join(QuantArtifacts::RUN_INFO))?;
        crate::quality::refresh(db, config, &unit.run, fence)?;
        collected += 1;
    }
    println!("collected\t{collected}\nalready_counted\t{present}\nnot_finished\t{open}");
    if foreign > 0 {
        println!("not_in_project\t{foreign}");
    }
    Ok(())
}
