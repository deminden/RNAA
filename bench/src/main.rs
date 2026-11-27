//! `rnaa-bench`: generate benchmark datasets and set up projects over them.
use anyhow::{Context, Result};
use clap::{Parser, Subcommand};
use rnaa_bench::{setup, synth};
use rnaa_ingest::preprocess::{request_from_inputs, run_preprocessing};
use rnaa_storage::{
    ArtifactKind, Database, ManifestArtifact, ProjectConfig, ProjectPaths, RunState, VerifiedFile,
    generations::{Generation, OutputGroup},
    jobs::{JobLease, JobOutcome, JobStage},
    resources::{ExecutionResources, ReservationOwner},
};
use std::path::{Path, PathBuf};

mod analysis;
mod archive;
mod export_fixture;
mod quant_index;
mod reader_fixture;

#[path = "../../crates/rnaa-ingest/tests/support/run_attempt.rs"]
mod run_attempt;
#[path = "../../crates/rnaa-ingest/tests/support/run.rs"]
mod test_support;

#[derive(Parser)]
#[command(about = "Deterministic RNAA benchmark datasets")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Run an isolated analysis calibration probe.
    #[command(subcommand)]
    Analysis(analysis::Probe),
    /// Qualify owned archive extraction and its source checks.
    #[command(subcommand)]
    Archive(archive::Probe),
    /// Compare independent and shared quantification indexes.
    #[command(subcommand)]
    QuantIndex(quant_index::Probe),
    /// Write small native matrices and their AnnData projections.
    ReaderFixture { directory: PathBuf },
    /// Paired-end reads, transcriptome and annotation (the "micro" set).
    Reads {
        directory: PathBuf,
        #[arg(long, default_value_t = synth::MicroSpec::default().genes)]
        genes: usize,
        #[arg(long, default_value_t = synth::MicroSpec::default().samples)]
        samples: usize,
        #[arg(long, default_value_t = synth::ReadsSpec::default().fragments)]
        fragments: u64,
        #[arg(long, default_value_t = synth::MicroSpec::default().seed)]
        seed: u64,
    },
    /// Quantification files for an analysis-only cohort (the "matrix" set).
    Matrix {
        directory: PathBuf,
        #[command(flatten)]
        spec: synth::MatrixSpec,
    },
    /// Create a sealed native expression matrix in a fresh benchmark project.
    ExportMatrix {
        project: PathBuf,
        #[arg(long)]
        genes: usize,
        #[arg(long)]
        samples: usize,
    },
    /// Create a sealed native edge table in a fresh benchmark project.
    ExportEdges {
        project: PathBuf,
        rows: u64,
        #[arg(long, default_value = "1")]
        generations: std::num::NonZeroUsize,
    },
    /// Initialise a project over a generated dataset and prepare its reference.
    Setup {
        binary: PathBuf,
        dataset: PathBuf,
        project: PathBuf,
        #[command(flatten)]
        options: setup::SetupOptions,
    },
    /// Measure preprocessing for one verified run without quantifying it.
    Preprocess {
        project: PathBuf,
        run: String,
        #[arg(long)]
        threads: std::num::NonZeroUsize,
    },
}

fn main() -> Result<()> {
    if let Some(result) = rnaa_storage::subprocess::dispatch_guardian() {
        return result;
    }
    match Cli::parse().command {
        Command::Analysis(probe) => probe.run()?,
        Command::Archive(probe) => probe.run()?,
        Command::QuantIndex(probe) => probe.run()?,
        Command::ReaderFixture { directory } => reader_fixture::write(&directory)?,
        Command::Reads {
            directory,
            genes,
            samples,
            fragments,
            seed,
        } => {
            let spec = synth::MicroSpec {
                genes,
                samples,
                reads: synth::ReadsSpec {
                    fragments,
                    ..synth::ReadsSpec::default()
                },
                seed,
            };
            print(synth::generate_micro(&directory, spec)?);
        }
        Command::Matrix { directory, spec } => print(synth::generate_matrix(&directory, spec)?),
        Command::ExportMatrix {
            project,
            genes,
            samples,
        } => export_fixture::matrix(&project, genes, samples)?,
        Command::ExportEdges {
            project,
            rows,
            generations,
        } => export_fixture::edges(&project, rows, generations)?,
        Command::Setup {
            binary,
            dataset,
            project,
            options,
        } => setup::setup(&binary, &synth::Dataset::new(dataset), &project, &options)?,
        Command::Preprocess {
            project,
            run,
            threads,
        } => preprocess(&project, &run, threads.get())?,
    }
    Ok(())
}

fn preprocess(project: &Path, run: &str, threads: usize) -> Result<()> {
    let paths = ProjectPaths::new(project);
    let db = Database::open(project)?;
    let run = db
        .get_run(run)?
        .context("benchmark run is not registered")?;
    let mut config = ProjectConfig::load(&paths.config_path)?;
    config.quant.preprocess_threads = threads;
    let inputs = db
        .list_artifacts_for_run(Some(&run.run_accession))?
        .iter()
        .filter(|record| ArtifactKind::RAW_FASTQS.contains(&record.kind))
        .map(|record| VerifiedFile::from_record(record, "benchmark_dataset"))
        .collect::<Vec<_>>();
    let mut lease = JobLease::try_acquire(
        &db,
        JobStage::Preprocess,
        Some(&run.run_accession),
        &[RunState::Verified],
    )?
    .context("benchmark requires an idle verified run")?;
    let owned = lease.database();
    let witnesses: Vec<_> = inputs.iter().map(ManifestArtifact::from).collect();
    owned.set_job_request(&request_from_inputs(&run, &witnesses, &config)?.digest()?)?;
    let generation = Generation::begin(&owned, OutputGroup::Preprocess)?;
    let admission = ExecutionResources::open(
        &config.resources,
        ReservationOwner::new(
            paths.root.canonicalize()?,
            "preprocess",
            lease.attempt_id(),
            Some(&run.run_accession),
        ),
    )?;
    let output = run_preprocessing(
        &run,
        &inputs,
        &witnesses,
        &generation,
        &config,
        (&admission, 0),
        &owned.job_fence(),
    );
    // Keep the probe's report available without publishing a scientific result.
    drop(generation);
    owned.set_run_state(&run.run_accession, run.state, run.last_error.as_deref())?;
    let output = lease.finish_result(output, |_| JobOutcome::Succeeded)?;
    println!("{}", output.report.path);
    Ok(())
}

fn print(entries: Vec<(String, String)>) {
    for (name, digest) in entries {
        println!("{digest}  {name}");
    }
}
