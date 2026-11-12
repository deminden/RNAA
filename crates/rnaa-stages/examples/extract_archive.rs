//! Standalone xsra adapter qualification, separate from owned RNAA workflow routing.
use anyhow::{Context, Result, bail};
use rnaa_core::{
    LibraryLayout, ManifestArtifact, ProjectPaths, RunRecord, RunState,
    resources::{ExecutionResources, ReservationOwner, ResourceConfig, ResourceRequest},
    traits::Extractor,
};
use rnaa_stages::extract::{XsraExtractor, XsraOptions};
use std::{fs, path::PathBuf};
#[path = "extract_archive/owned.rs"]
mod owned;
fn main() -> Result<()> {
    if let Some(result) = rnaa_core::subprocess::dispatch_guardian() {
        return result;
    }
    let args = std::env::args_os().skip(1).collect::<Vec<_>>();
    if args.len() != 4 && !(args.len() == 5 && args[4] == "--owned") {
        bail!("usage: extract_archive XSRA LOCAL_ARCHIVE OUTPUT_ROOT single|paired [--owned]");
    }
    let root = PathBuf::from(&args[2]);
    fs::create_dir_all(&root)?;
    let root = fs::canonicalize(root)?;
    let paths = ProjectPaths::new(&root);
    let config = ResourceConfig {
        pool_root: root.join("pool").display().to_string(),
        cpu_threads: 3,
        memory_mb: 1024,
        disk_headroom_mb: 0,
        wait_seconds: 30,
    };
    let resources = ExecutionResources::open(
        &config,
        ReservationOwner {
            project_root: root.clone(),
            attempt_id: "adapter-qualification".into(),
            stage: "extract".into(),
            run_accession: Some("RUN1".into()),
        },
    )?;
    let guard = resources.reserve(
        "input-witness",
        ResourceRequest {
            cpu_threads: 1,
            memory_bytes: 64 * 1024 * 1024,
            ..Default::default()
        },
        &|| Ok(()),
    )?;
    let archive = ManifestArtifact::snapshot_checked(
        "SRA",
        &fs::canonicalize(PathBuf::from(&args[1]))?,
        || Ok(()),
    )?;
    drop(guard);
    let layout = match args[3].to_str().context("layout is not UTF-8")? {
        "single" => LibraryLayout::Single,
        "paired" => LibraryLayout::Paired,
        _ => bail!("unsupported layout"),
    };
    let run = RunRecord {
        project_id: "qualification".into(),
        study_accession: "qualification".into(),
        source_study_accession: None,
        run_accession: "RUN1".into(),
        sample_accession: None,
        experiment_accession: None,
        library_layout: layout,
        instrument_platform: None,
        instrument_model: None,
        remote_files: vec![],
        metadata: Default::default(),
        state: RunState::Verified,
        last_error: None,
        updated_at: "qualification".into(),
    };
    let options = XsraOptions {
        executable: fs::canonicalize(PathBuf::from(&args[0]))?,
        max_output_bytes: 1024 * 1024 * 1024,
        ..Default::default()
    };
    if args.len() == 5 {
        return owned::qualify(&paths, run, &archive, &options);
    }
    let outputs = XsraExtractor::new(&archive, &options, &resources, &|| Ok(()))
        .ensure_fastq(&run, &paths)?;
    println!("{}", serde_json::to_string_pretty(&outputs)?);
    Ok(())
}
