//! Create an RNAA project over a local dataset, without network access.
//!
//! Registration uses the same library calls as RNAA's own integration tests:
//! reads are recorded as verified raw FASTQ artifacts, and abundance-only
//! datasets are declared as external quantification.

use crate::synth::{Dataset, write_samplesheet};
use anyhow::{Context, Result, bail};
use rnaa_storage::model::ArtifactRecord;
use rnaa_storage::state::RunState;
use rnaa_storage::{
    Database, LibraryLayout, ManifestArtifact, ProjectConfig, ProjectPaths, RunRecord,
};
use std::collections::BTreeMap;
use std::fs;
use std::path::Path;
use std::process::Command;

#[derive(Clone, Debug, clap::Args)]
pub struct SetupOptions {
    /// CPU threads for the private resource pool; 0 detects the host.
    #[arg(long, default_value_t = 0)]
    pub cpu_threads: u64,
    /// Memory for the private resource pool in MiB; 0 detects the host.
    #[arg(long, default_value_t = 0)]
    pub memory_mb: u64,
    /// Disk headroom override for a temporary fixture, in MiB.
    #[arg(long)]
    pub disk_headroom_mb: Option<u64>,
    /// Enable fasterp preprocessing before quantification.
    #[arg(long)]
    pub preprocess: bool,
}

pub fn rnaa(binary: &Path, root: &Path, args: &[&str]) -> Result<String> {
    let output = Command::new(binary)
        .arg("--root")
        .arg(root)
        .args(args)
        .output()
        .with_context(|| format!("failed to run {}", binary.display()))?;
    if !output.status.success() {
        bail!(
            "rnaa {args:?} failed: {}\n{}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        );
    }
    Ok(String::from_utf8_lossy(&output.stdout).into_owned())
}

fn link_or_copy(source: &Path, target: &Path) -> Result<()> {
    if let Some(parent) = target.parent() {
        fs::create_dir_all(parent)?;
    }
    if fs::hard_link(source, target).is_err() {
        fs::copy(source, target).with_context(|| format!("failed to copy {}", source.display()))?;
    }
    Ok(())
}

/// Initialise `root` and register every run of `dataset`. The reference is
/// prepared too, because abundance-only datasets need it to be declared.
pub fn setup(binary: &Path, dataset: &Dataset, root: &Path, options: &SetupOptions) -> Result<()> {
    rnaa(binary, root, &["init"])?;
    let paths = ProjectPaths::new(root);
    let db = Database::open(root)?;
    let mut config = ProjectConfig::load(&paths.config_path)?;
    config.resources.pool_root = root.join("resources").display().to_string();
    config.resources.cpu_threads = options.cpu_threads;
    config.resources.memory_mb = options.memory_mb;
    if let Some(headroom) = options.disk_headroom_mb {
        config.resources.disk_headroom_mb = headroom;
    }
    config.refs.custom_cdna = dataset.cdna().display().to_string();
    config.refs.custom_gtf = dataset.gtf().display().to_string();
    config.deseq2.design = "~ batch + condition".into();
    config.corr.model = "~ batch + condition".into();
    config.quant.preprocess = options.preprocess;
    config.save(&paths.config_path)?;
    db.set_project_config(&config)?;

    let design = dataset.samplesheet()?;
    let mut declared = Vec::new();
    let mut runs = Vec::with_capacity(design.len());
    let mut artifacts = Vec::new();
    for (index, (run, condition, batch)) in design.iter().enumerate() {
        let reads = dataset.reads(run);
        let quant = dataset.quant(run);
        let (layout, state) = match (&reads, &quant) {
            (Some(reads), _) if reads.len() == 2 => (LibraryLayout::Paired, RunState::Verified),
            (Some(_), _) => (LibraryLayout::Single, RunState::Verified),
            (None, Some(_)) => (LibraryLayout::Single, RunState::QuantDone),
            (None, None) => bail!("dataset has neither reads nor abundances for {run}"),
        };
        runs.push(RunRecord {
            sample_accession: Some(format!("BIO{index:04}")),
            metadata: BTreeMap::from([
                ("condition".into(), condition.clone()),
                ("batch".into(), batch.clone()),
            ]),
            ..RunRecord::new(db.project_id(), "rnaa-bench", run.clone(), layout, state)
        });
        if let Some(reads) = reads {
            for (source, &kind) in reads.iter().zip(layout.raw_fastq_roles()) {
                let target = paths
                    .raw_run_dir(run)
                    .join(source.file_name().context("read file name")?);
                link_or_copy(source, &target)?;
                let input = ManifestArtifact::snapshot(kind.as_str(), &target)?;
                artifacts.push(ArtifactRecord::local(
                    db.project_id(),
                    Some(run),
                    kind,
                    input,
                ));
            }
        }
        if let Some(source) = quant {
            let target = paths.quant_run_dir(run);
            link_or_copy(&source.join("abundance.tsv"), &target.join("abundance.tsv"))?;
            declared.push((run.clone(), target));
        }
    }
    db.atomic(|db| {
        db.upsert_runs(&runs)?;
        db.record_artifacts(&artifacts)
    })?;
    write_samplesheet(&paths.samplesheet_path(), &design)?;
    rnaa(binary, root, &["refs", "prepare"])?;
    if !declared.is_empty() {
        let reference = db
            .selected_reference()?
            .context("reference was not selected")?;
        rnaa_ingest::quant::declare_external_quant_batch(
            declared
                .iter()
                .map(|(run, directory)| (run.as_str(), directory.as_path())),
            Path::new(&reference.index.path),
            "rnaa-bench deterministic synthetic abundances",
        )?;
    }
    Ok(())
}
