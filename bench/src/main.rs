//! `rnaa-bench`: generate benchmark datasets and set up projects over them.
use anyhow::Result;
use clap::{Parser, Subcommand};
use rnaa_bench::{setup, synth};
use std::path::PathBuf;

#[derive(Parser)]
#[command(about = "Deterministic RNAA benchmark datasets")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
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
        #[arg(long, default_value_t = synth::MatrixSpec::default().samples)]
        samples: usize,
        #[arg(long, default_value_t = synth::MatrixSpec::default().transcripts)]
        transcripts: usize,
        #[arg(long, default_value_t = synth::MatrixSpec::default().seed)]
        seed: u64,
    },
    /// Initialise a project over a generated dataset and prepare its reference.
    Setup {
        binary: PathBuf,
        dataset: PathBuf,
        project: PathBuf,
        #[arg(long, default_value_t = 0)]
        cpu_threads: u64,
        #[arg(long, default_value_t = 0)]
        memory_mb: u64,
        #[arg(long)]
        preprocess: bool,
    },
}

fn main() -> Result<()> {
    match Cli::parse().command {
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
        Command::Matrix {
            directory,
            samples,
            transcripts,
            seed,
        } => {
            let spec = synth::MatrixSpec {
                samples,
                transcripts,
                seed,
            };
            print(synth::generate_matrix(&directory, spec)?);
        }
        Command::Setup {
            binary,
            dataset,
            project,
            cpu_threads,
            memory_mb,
            preprocess,
        } => setup::setup(
            &binary,
            &synth::Dataset::new(dataset),
            &project,
            &setup::SetupOptions {
                cpu_threads,
                memory_mb,
                preprocess,
            },
        )?,
    }
    Ok(())
}

fn print(entries: Vec<(String, String)>) {
    for (name, digest) in entries {
        println!("{digest}  {name}");
    }
}
