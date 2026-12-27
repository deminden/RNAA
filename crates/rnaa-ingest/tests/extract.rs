//! Project-backed extraction of small archives.
use anyhow::{Context, Result, bail};
use rnaa_ingest::extract::ExtractOptions;
use rnaa_storage::{Fence, LibraryLayout, ManifestArtifact, ProjectPaths, RunRecord, RunState};
use rsra::fixture::{self, Read};
use std::{fs, time::Duration};

#[path = "support/archive.rs"]
mod archive_fixture;
#[path = "extract/owned.rs"]
mod owned;
#[path = "support/run.rs"]
mod test_support;

fn run(layout: LibraryLayout) -> RunRecord {
    test_support::run_record("project", "RUN1", layout, RunState::Verified)
}

fn single() -> Vec<u8> {
    fixture::archive(&[
        vec![Read::new("ACGT", "IIII")],
        vec![Read::new("TGCA", "JJJJ")],
    ])
}

/// Mates with technical reads around them.
fn paired() -> Vec<u8> {
    let mut barcode = Read::new("GATTACA", "IIIIIII");
    barcode.biological = false;
    let spot = |quality| {
        vec![
            barcode.clone(),
            Read::new("ACGT", quality),
            barcode.clone(),
            Read::new("TGCA", quality),
        ]
    };
    fixture::archive(&[spot("IIII"), spot("JJJJ")])
}
