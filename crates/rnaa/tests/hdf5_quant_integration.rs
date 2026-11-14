//! Real native counts through analysis, reuse and on-demand transcript export.
#[path = "support/commands.rs"]
mod commands;
#[path = "support/native_count_fixture.rs"]
mod native_fixture;
use commands::{command, success};
use native_fixture::setup;
use rnaa_core::generations::OutputGroup;
use std::{
    fs,
    path::{Path, PathBuf},
};

fn export(root: &Path, selection: &str, format: &str) -> PathBuf {
    let output = command(root, &["export", "--what", selection, "--format", format]);
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    PathBuf::from(
        String::from_utf8(output.stdout)
            .unwrap()
            .lines()
            .find_map(|line| line.strip_prefix("export\t"))
            .unwrap(),
    )
}

#[test]
fn native_hdf5_only_counts_support_de_correlation_strict_exports_and_reuse() {
    let root = tempfile::tempdir().unwrap();
    let (paths, db) = setup(root.path());
    success(root.path(), &["quant", "--fastq-retention", "none"]);
    let heads = db.generation_heads().unwrap();
    let quant = heads
        .iter()
        .filter(|head| head.output_group == OutputGroup::Quant)
        .collect::<Vec<_>>();
    assert_eq!(quant.len(), 8);
    assert!(
        db.quant_metadata_plan().unwrap().memory_bytes
            > db.analysis_metadata_plan().unwrap().memory_bytes
    );
    for head in &quant {
        let dir = head
            .paths(&paths)
            .unwrap()
            .quant_run_dir(&head.subject, "kallistors");
        assert!(dir.join("abundance.h5").is_file());
        assert!(!dir.join("abundance.tsv").exists());
        assert_eq!(db.generation_output_artifacts(head).unwrap().len(), 3);
    }
    let tsv = export(root.path(), "transcripts", "tsv");
    let csv = export(root.path(), "transcripts", "csv");
    for head in &quant {
        let relative = PathBuf::from("quant").join(&head.generation_id);
        let read = |path: PathBuf, delimiter| {
            csv::ReaderBuilder::new()
                .delimiter(delimiter)
                .from_path(path)
                .unwrap()
                .records()
                .map(|row| row.unwrap())
                .collect::<Vec<_>>()
        };
        let a = read(tsv.join(&relative).join("abundance.tsv"), b'\t');
        let b = read(csv.join(&relative).join("abundance.csv"), b',');
        assert_eq!(a, b);
        assert_eq!(a.len(), 100);
    }
    success(root.path(), &["normalize"]);
    success(
        root.path(),
        &["deseq2", "--contrast", "condition", "B", "A"],
    );
    success(root.path(), &["corr"]);
    success(root.path(), &["export", "--require-current"]);
    success(root.path(), &["survey", "--require-current"]);
    let de = db
        .generation_head(OutputGroup::De, db.project_id())
        .unwrap()
        .unwrap();
    let directory = de.paths(&paths).unwrap().de_project_dir(db.project_id());
    let tables = db
        .generation_output_artifacts(&de)
        .unwrap()
        .into_iter()
        .filter(|file| matches!(file.kind.as_str(), "DE_TABLE" | "SIZE_FACTORS"))
        .collect::<Vec<_>>();
    assert_eq!(
        tables.len(),
        2,
        "one canonical result table plus size factors"
    );
    assert!(tables.iter().all(rnaa_stages::analysis_tables::is_hdf5));
    assert!(!directory.join("de_condition_B_vs_A.tsv").exists());
    assert!(!directory.join("de_condition_B_vs_A_annotated.tsv").exists());
    assert!(!directory.join("size_factors.tsv").exists());
    for format in ["tsv", "csv"] {
        let exported = export(root.path(), "all", format);
        let delimiter = if format == "tsv" { b'\t' } else { b',' };
        for source in &tables {
            for annotated in [false, true] {
                if annotated && source.kind == "SIZE_FACTORS" {
                    continue;
                }
                let stem = Path::new(&source.path)
                    .file_stem()
                    .unwrap()
                    .to_str()
                    .unwrap();
                let suffix = if annotated { "_annotated" } else { "" };
                let file = exported.join("de").join(format!("{stem}{suffix}.{format}"));
                let mut expected = Vec::new();
                rnaa_stages::analysis_tables::export_hdf5(
                    source,
                    &mut expected,
                    delimiter,
                    annotated,
                    &|| Ok(()),
                )
                .unwrap();
                assert_eq!(fs::read(file).unwrap(), expected);
                assert!(source.matches_file().unwrap());
            }
        }
        let mut annotated = csv::ReaderBuilder::new()
            .delimiter(delimiter)
            .from_path(
                exported
                    .join("de")
                    .join(format!("de_condition_B_vs_A_annotated.{format}")),
            )
            .unwrap();
        let rows = annotated
            .records()
            .map(|row| row.unwrap())
            .collect::<Vec<_>>();
        assert_eq!(rows.len(), 100);
        assert!(
            rows.iter()
                .all(|row| row[1] == format!("Symbol{}", &row[0]))
        );
    }
    let finished = db.generation_heads().unwrap();
    success(root.path(), &["quant", "--fastq-retention", "none"]);
    success(
        root.path(),
        &["deseq2", "--contrast", "condition", "B", "A"],
    );
    success(root.path(), &["corr"]);
    assert_eq!(db.generation_heads().unwrap(), finished);
    for head in quant {
        assert!(db.verify_generation_head(head).unwrap());
        assert!(
            !head
                .paths(&paths)
                .unwrap()
                .quant_run_dir(&head.subject, "kallistors")
                .join("abundance.tsv")
                .exists()
        );
    }
}
