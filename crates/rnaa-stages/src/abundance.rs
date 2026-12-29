//! Native HDF5 and explicitly declared external TSV abundance inputs.
use crate::matrix_io::is_hdf5;
use anyhow::{Context, Result};
use rnaa_formats::quant_h5::{QuantReader, QuantRow, visit_tsv};
use rnaa_storage::{Fence, ManifestArtifact, QuantArtifacts};
use std::{
    io::Write,
    path::{Path, PathBuf},
};

/// Select a run's abundance and the matching provenance document together.
pub fn run_paths(dir: &Path) -> (PathBuf, PathBuf) {
    let import = dir.join(QuantArtifacts::EXTERNAL_DECLARATION);
    if import.exists() {
        (dir.join(QuantArtifacts::EXTERNAL_ABUNDANCE), import)
    } else {
        (
            dir.join(QuantArtifacts::ABUNDANCE_H5),
            dir.join(QuantArtifacts::MANIFEST),
        )
    }
}

/// List the ordered request inputs for a run's abundance and provenance.
pub fn run_input_paths(dir: &Path, run: &str) -> [(String, PathBuf); 2] {
    let (abundance, provenance) = run_paths(dir);
    [
        (format!("ABUNDANCE:{run}"), abundance),
        (format!("QUANT_PROVENANCE:{run}"), provenance),
    ]
}

/// The unique fragment tables of these runs, as request inputs. Empty unless
/// every run has one that was counted with this transcript-to-gene table.
pub fn unique_inputs<'a>(
    runs: impl IntoIterator<Item = (&'a str, PathBuf)>,
    mapping_sha256: &str,
    fence: &Fence<'_>,
) -> Result<Vec<ManifestArtifact>> {
    #[derive(serde::Deserialize)]
    struct Parameters {
        unique_counts: Option<Counted>,
    }
    #[derive(serde::Deserialize)]
    struct Counted {
        mapping_sha256: String,
    }
    let mut inputs = Vec::new();
    let mut missing = 0;
    for (run, dir) in runs {
        fence.poll()?;
        let path = dir.join(QuantArtifacts::UNIQUE_COUNTS);
        let (_, provenance) = run_paths(&dir);
        let current = path.exists()
            && ManifestArtifact::snapshot_checked("MANIFEST", &provenance, fence)?
                .read_required_json::<rnaa_storage::StageManifest>(fence)?
                .decode_parameters::<Parameters>()?
                .unique_counts
                .is_some_and(|counted| counted.mapping_sha256 == mapping_sha256);
        if current {
            let role = format!("{UNIQUE_ROLE}{run}");
            inputs.push(ManifestArtifact::snapshot_checked(&role, &path, fence)?);
        } else {
            missing += 1;
        }
    }
    if missing > 0 {
        if !inputs.is_empty() {
            tracing::warn!(
                missing,
                "unique fragment matrices are left out: not all runs have current unique counts"
            );
        }
        inputs.clear();
    }
    Ok(inputs)
}

pub const UNIQUE_ROLE: &str = "UNIQUE:";

/// The bootstrap summaries of the runs that have one, as request inputs. Runs
/// counted by RNAA before 0.13, and imported ones, have none.
pub fn bootstrap_inputs<'a>(
    runs: impl IntoIterator<Item = (&'a str, PathBuf)>,
    fence: &Fence<'_>,
) -> Result<Vec<ManifestArtifact>> {
    let mut inputs = Vec::new();
    for (run, dir) in runs {
        fence.poll()?;
        let path = dir.join(QuantArtifacts::BOOTSTRAP_SUMMARY);
        if path.exists() {
            let role = format!("{BOOTSTRAP_ROLE}{run}");
            inputs.push(ManifestArtifact::snapshot_checked(&role, &path, fence)?);
        }
    }
    Ok(inputs)
}

pub const BOOTSTRAP_ROLE: &str = "BOOTSTRAPS:";

/// Upper bounds for transcript rows and decoded identifier bytes used in DE
/// admission. Inspect the original artifact without retaining decoder state.
pub fn bounds(input: &ManifestArtifact, fence: &Fence<'_>) -> Result<(u64, u64)> {
    if is_hdf5(Path::new(&input.path)) {
        let shape = open_hdf5(input, fence)?.shape();
        verify(input, fence)?;
        return Ok((shape.transcripts, shape.identifier_bytes));
    }
    let rows = input.text_row_bound(fence)?;
    verify(input, fence)?;
    Ok((rows, input.bytes))
}

pub fn verify(input: &ManifestArtifact, fence: &Fence<'_>) -> Result<()> {
    input.require_current(fence, "scientific abundance changed after admission")
}

fn open_hdf5(input: &ManifestArtifact, fence: &Fence<'_>) -> Result<QuantReader> {
    let (file, observed) = input.open_verified_file(fence)?;
    QuantReader::open(file, Some(&observed), fence)
}

pub(crate) fn visit(
    input: &ManifestArtifact,
    fence: &Fence<'_>,
    row: impl FnMut(QuantRow<'_>) -> Result<()>,
) -> Result<()> {
    let path = input.path();
    if is_hdf5(path) {
        open_hdf5(input, fence)?.visit(fence, row)
    } else {
        // Sequential text: authenticate exactly the bytes the parser consumes.
        visit_tsv(input.reader_checked(fence)?, fence, row)
            .with_context(|| format!("read abundance table {}", path.display()))?
            .finish()
    }
}

/// Generate an interchange table without adding it to a native count generation.
pub fn export_hdf5(
    input: &ManifestArtifact,
    output: impl Write,
    delimiter: u8,
    fence: &Fence<'_>,
) -> Result<u64> {
    let reader = open_hdf5(input, fence)?;
    reader.export(output, delimiter, fence)?;
    Ok(reader.shape().transcripts)
}

#[cfg(test)]
mod tests;
