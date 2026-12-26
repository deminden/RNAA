//! Owned xsra adapter qualification with a seeded download generation.
use anyhow::{Context, Result, bail};
use clap::{Subcommand, ValueEnum};
use rnaa_ingest::extract::XsraOptions;
use rnaa_storage::{
    Fence, LibraryLayout, ManifestArtifact, ProjectPaths, RunRecord, RunState,
    resources::{ExecutionResources, ReservationOwner, ResourceConfig, ResourceRequest},
};
use std::{
    fs,
    num::NonZeroUsize,
    path::{Path, PathBuf},
};
#[path = "../../crates/rnaa-ingest/tests/support/archive.rs"]
mod archive_fixture;
mod owned;

#[derive(Clone, Copy, ValueEnum)]
pub(super) enum Layout {
    Single,
    Paired,
}

#[derive(Subcommand)]
pub(super) enum Probe {
    /// Run owned extraction, or seed its retained history.
    Extract {
        xsra: PathBuf,
        archive: PathBuf,
        project: PathBuf,
        layout: Layout,
        #[arg(long)]
        seed_history: Option<NonZeroUsize>,
        /// Fetch the reference sequences of an aligned archive.
        #[arg(long)]
        remote_references: bool,
    },
    /// Verify the selected extraction and report its read files.
    Observe { project: PathBuf },
}

impl Probe {
    pub fn run(self) -> Result<()> {
        if let Ok(filter) = tracing_subscriber::EnvFilter::try_from_default_env() {
            tracing_subscriber::fmt()
                .with_env_filter(filter)
                .with_ansi(false)
                .with_writer(std::io::stderr)
                .init();
        }
        match self {
            Self::Extract {
                xsra,
                archive,
                project,
                layout,
                seed_history,
                remote_references,
            } => extract(
                &xsra,
                &archive,
                &project,
                layout,
                seed_history,
                remote_references,
            ),
            Self::Observe { project } => owned::observe_source(&ProjectPaths::new(&project)),
        }
    }
}

fn extract(
    xsra: &Path,
    archive: &Path,
    project: &Path,
    layout: Layout,
    history: Option<NonZeroUsize>,
    allow_remote_references: bool,
) -> Result<()> {
    fs::create_dir_all(project)?;
    let root = project.canonicalize()?;
    let paths = ProjectPaths::new(&root);
    let config = ResourceConfig {
        memory_mb: 1024,
        ..archive_fixture::resources(&root, 30)
    };
    let resources = ExecutionResources::open(
        &config,
        ReservationOwner::new(
            root.clone(),
            "extract",
            "adapter-qualification",
            Some("RUN1"),
        ),
    )?;
    let guard = resources.reserve(
        "input-witness",
        ResourceRequest::compute(1, 64 * 1024 * 1024),
        &rnaa_storage::Fence::never(),
    )?;
    let archive =
        ManifestArtifact::snapshot_checked("SRA", &archive.canonicalize()?, &Fence::never())?;
    drop(guard);
    let layout = match layout {
        Layout::Single => LibraryLayout::Single,
        Layout::Paired => LibraryLayout::Paired,
    };
    let run = RunRecord::new(
        "qualification",
        "qualification",
        "RUN1",
        layout,
        RunState::Verified,
    );
    let options = XsraOptions {
        executable: xsra.canonicalize()?,
        ..XsraOptions::from_config(&rnaa_storage::ExtractionConfig {
            fetch_references: allow_remote_references,
            ..Default::default()
        })?
    };
    owned::qualify(&paths, run, &archive, &options, history)
}
