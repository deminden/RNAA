//! Create an RNAA project over a generated dataset, without network access.
//!
//! Registration uses the same library calls as RNAA's own integration tests:
//! reads are recorded as verified raw FASTQ artifacts, and abundance-only
//! datasets are declared as external quantification.

use crate::synth::Dataset;
use anyhow::{Context, Result, bail};
use rnaa_core::model::{ArtifactKind, ArtifactRecord};
use rnaa_core::state::RunState;
use rnaa_core::traits::ReferenceManager;
use rnaa_core::util::now_rfc3339;
use rnaa_core::{
    Database, LibraryLayout, ManifestArtifact, ProjectConfig, ProjectPaths, RunRecord,
};
use std::collections::BTreeMap;
use std::fs;
use std::path::Path;
use std::process::Command;

#[derive(Clone, Debug)]
pub struct SetupOptions {
    /// CPU threads for the private resource pool; 0 detects the host.
    pub cpu_threads: u64,
    /// Memory for the private resource pool in MiB; 0 detects the host.
    pub memory_mb: u64,
    /// Enable fasterp preprocessing before quantification.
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
    config.refs.custom_cdna = dataset.cdna().display().to_string();
    config.refs.custom_gtf = dataset.gtf().display().to_string();
    config.deseq2.design = "~ batch + condition".into();
    config.corr.model = "~ batch + condition".into();
    config.quant.preprocess = options.preprocess;
    config.save(&paths.config_path)?;
    db.set_project_config(&config)?;

    let design = dataset.samplesheet()?;
    let mut sheet = String::from("run_accession\tcondition\tbatch\n");
    let mut declared = Vec::new();
    for (index, (run, condition, batch)) in design.iter().enumerate() {
        sheet.push_str(&format!("{run}\t{condition}\t{batch}\n"));
        let reads = dataset.reads(run);
        let quant = dataset.quant(run);
        let (layout, state) = match (&reads, &quant) {
            (Some(_), _) => (LibraryLayout::Paired, RunState::Verified),
            (None, Some(_)) => (LibraryLayout::Single, RunState::QuantDone),
            (None, None) => bail!("dataset has neither reads nor abundances for {run}"),
        };
        db.upsert_run(&RunRecord {
            project_id: db.project_id().into(),
            study_accession: "rnaa-bench".into(),
            source_study_accession: None,
            run_accession: run.clone(),
            sample_accession: Some(format!("BIO{index:04}")),
            experiment_accession: None,
            library_layout: layout,
            instrument_platform: None,
            instrument_model: None,
            remote_files: vec![],
            metadata: BTreeMap::from([
                ("condition".into(), condition.clone()),
                ("batch".into(), batch.clone()),
            ]),
            state,
            last_error: None,
            updated_at: now_rfc3339(),
        })?;
        if let Some(reads) = reads {
            for (mate, source) in reads.iter().enumerate() {
                let target = paths
                    .raw_run_dir(run)
                    .join(source.file_name().context("read file name")?);
                link_or_copy(source, &target)?;
                let (kind, label) = if mate == 0 {
                    (ArtifactKind::FastqR1, "FASTQ_R1")
                } else {
                    (ArtifactKind::FastqR2, "FASTQ_R2")
                };
                let input = ManifestArtifact::snapshot(label, &target)?;
                db.record_artifact(&ArtifactRecord {
                    project_id: db.project_id().into(),
                    run_accession: Some(run.clone()),
                    kind,
                    path: input.path,
                    blob_id: None,
                    shared_path: None,
                    checksum_type: input.checksum_type,
                    checksum: input.checksum,
                    bytes: input.bytes,
                    created_at: now_rfc3339(),
                })?;
            }
        }
        if let Some(source) = quant {
            let target = paths.quant_run_dir(run, "kallistors");
            for name in ["abundance.tsv", "abundance.h5"] {
                link_or_copy(&source.join(name), &target.join(name))?;
            }
            fs::write(
                target.join("run_info.json"),
                serde_json::to_vec(&serde_json::json!({"rnaa_bench": true}))?,
            )?;
            declared.push((run.clone(), target));
        }
    }
    fs::write(paths.samplesheet_path(), sheet)?;
    rnaa(binary, root, &["refs", "prepare"])?;
    if !declared.is_empty() {
        let reference = rnaa_stages::refs::EnsemblReferenceManager::new()?
            .ensure_reference(&paths, &db, &config)?;
        for (run, directory) in declared {
            rnaa_stages::quant::declare_external_quant(
                &run,
                &directory,
                &reference,
                "rnaa-bench deterministic synthetic abundances",
            )?;
        }
    }
    Ok(())
}
