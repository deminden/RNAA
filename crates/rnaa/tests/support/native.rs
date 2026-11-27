//! Successful native analysis from deterministic synthetic abundance inputs.
use rnaa_storage::{Database, ProjectConfig, ProjectPaths};
use std::fmt::Write as _;
use std::fs;
use std::{
    ops::Range,
    path::{Path, PathBuf},
};

pub use super::cli_fixture::write_gzip as gzip;
pub use super::commands::{command, success};

pub const WORKFLOW_COUNTS: &[u8] =
    include_bytes!("../../../../fixtures/native_workflow_counts.tsv");

pub fn workflow_counts_path() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures/native_workflow_counts.tsv")
}

/// Configure the project file for checks that compare a result to the user's
/// current settings, using the correlation request just exercised by the test.
pub fn configure_current_correlation(paths: &ProjectPaths, db: &Database) {
    let effective: ProjectConfig =
        serde_json::from_str(&db.project().unwrap().config_json).unwrap();
    let mut project = ProjectConfig::load(&paths.config_path).unwrap();
    project.corr = effective.corr;
    project.save(&paths.config_path).unwrap();
}

pub fn setup(root: &Path) -> (ProjectPaths, Database) {
    super::project::TestProject::new(root)
        .with_design("~ condition")
        .with_counts(WORKFLOW_COUNTS)
        .parts()
}

pub fn temporary_project() -> (tempfile::TempDir, ProjectPaths, Database) {
    let temp = tempfile::tempdir().unwrap();
    let (paths, db) = setup(temp.path());
    (temp, paths, db)
}

pub const CORR_TOPK_DEFAULT_GENES: &[&str] = &["corr", "--adjust", "none", "--out", "edges:topk=5"];

pub fn normalize_and_correlate(root: &Path) {
    success(root, &["normalize"]);
    success(root, CORR_TOPK_DEFAULT_GENES);
}

pub fn temporary_correlated_project() -> (tempfile::TempDir, ProjectPaths, Database) {
    let project = temporary_project();
    normalize_and_correlate(project.0.path());
    project
}

pub const TREATMENTS: [&str; 8] = ["A", "A", "A", "A", "B", "B", "B", "B"];
pub const AGES: [u32; 8] = [20, 22, 21, 23, 21, 23, 20, 22];
pub const CHANGED_AGES: [u32; 8] = [34, 20, 29, 22, 25, 31, 23, 28];

pub fn write_age_samplesheet(
    paths: &ProjectPaths,
    conditions: [&str; 8],
    ages: [u32; 8],
    note: Option<&str>,
) {
    let mut sheet = "run_accession\tcondition\tage".to_owned();
    if note.is_some() {
        sheet.push_str("\tnote");
    }
    sheet.push('\n');
    for (index, (condition, age)) in conditions.into_iter().zip(ages).enumerate() {
        write!(sheet, "RUN{}\t{condition}\t{age}", index + 1).unwrap();
        if let Some(note) = note {
            write!(sheet, "\t{note}").unwrap();
        }
        sheet.push('\n');
    }
    fs::write(paths.samplesheet_path(), sheet).unwrap();
}

pub fn write_gene_list(path: &Path, indices: Range<usize>) {
    fs::write(
        path,
        indices.map(|i| format!("G{i:04}\n")).collect::<String>(),
    )
    .unwrap();
}

pub fn synthetic_pathways(genes_per_set: usize) -> String {
    let ids = |start, end| {
        (start..end)
            .map(|i| format!("G{i:04}"))
            .collect::<Vec<_>>()
            .join("\t")
    };
    format!(
        "UP\tsynthetic\t{}\nDOWN\tsynthetic\t{}\n",
        ids(0, genes_per_set),
        ids(genes_per_set, genes_per_set * 2)
    )
}

pub fn copy_workflow_matrix(root: &Path) -> PathBuf {
    let matrix = root.join("matrix.tsv");
    fs::write(&matrix, WORKFLOW_COUNTS).unwrap();
    matrix
}

/// Publish a normalized correlation baseline and optionally export its input for
/// tests of admission against an explicit external matrix.
pub fn correlation_baseline(
    root: &Path,
    external_matrix: Option<&Path>,
) -> (
    ProjectPaths,
    Database,
    rnaa_storage::generations::GenerationHead,
) {
    use rnaa_storage::generations::OutputGroup;

    let (paths, db) = setup(root);
    success(root, &["normalize"]);
    success(
        root,
        &super::commands::corr_unadjusted("all", "edges:topk=5"),
    );
    let previous = super::catalog::project_head(&db, OutputGroup::Corr);
    if let Some(matrix) = external_matrix {
        super::tables::export_matrix(super::catalog::published_vst(&paths, &db), matrix).unwrap();
    }
    (paths, db, previous)
}
