//! Real native counts through analysis, reuse and on-demand transcript export.
use crate::support::catalog::project_head;
use crate::support::commands;
use crate::support::native_count_fixture as native_fixture;
use crate::support::project::temporary_project;
use commands::{printed_directory, success};
use native_fixture::setup;
use rnaa_formats::table_h5::{TableKind, TableReader};
use rnaa_storage::{Fence, generations::OutputGroup};
use std::path::{Path, PathBuf};

fn export(root: &Path, selection: &str, format: &str) -> PathBuf {
    printed_directory(
        root,
        &["export", "--what", selection, "--format", format],
        "export",
    )
}

fn assert_table_projection(table: &TableReader, path: &Path, delimiter: u8, annotated: bool) {
    let kind = table.shape().kind;
    let mut expected_header = vec![match kind {
        TableKind::DeResults => "gene_id",
        TableKind::SizeFactors => "sample",
        TableKind::TranscriptResults => "transcript_id",
    }];
    if annotated {
        expected_header.extend(["gene_symbol", "gene_biotype"]);
    }
    expected_header.extend(kind.columns());
    expected_header.extend(table.estimability().map(|_| "estimability"));
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(delimiter)
        .from_path(path)
        .unwrap();
    assert_eq!(
        reader.headers().unwrap().iter().collect::<Vec<_>>(),
        expected_header
    );
    let mut records = reader.records();
    table
        .visit(&Fence::never(), |row| {
            let record = records.next().expect("missing projected row")?;
            assert_eq!(&record[0], row.id);
            if annotated {
                let (symbol, biotype) = row.annotations.expect("missing native annotations");
                assert_eq!(&record[1], symbol);
                assert_eq!(&record[2], biotype);
                assert_eq!(symbol, format!("Symbol{}", row.id));
            }
            let first_value = if annotated { 3 } else { 1 };
            let last = usize::from(table.estimability().is_some());
            assert_eq!(record.len(), first_value + row.values.len() + last);
            for (cell, expected) in record.iter().skip(first_value).zip(row.values) {
                match expected {
                    None => assert!(cell.is_empty()),
                    Some(value) if value.is_nan() => assert!(cell.parse::<f64>()?.is_nan()),
                    Some(value) => assert_eq!(cell.parse::<f64>()?.to_bits(), value.to_bits()),
                }
            }
            Ok(())
        })
        .unwrap();
    assert!(records.next().is_none(), "extra projected row");
}

#[test]
fn native_hdf5_only_counts_support_de_correlation_strict_exports_and_reuse() {
    let (root, paths, db) = temporary_project(setup);
    success(root.path(), &["quant", "--fastq-retention", "none"]);
    let heads = db.generation_heads().unwrap();
    let quant = heads
        .iter()
        .filter(|head| head.output_group == OutputGroup::Quant)
        .collect::<Vec<_>>();
    assert_eq!(quant.len(), 8);
    assert!(
        db.quant_metadata_plan().unwrap().memory_bytes
            > db.analysis_metadata_plan(false).unwrap().memory_bytes
    );
    for head in &quant {
        let dir = head.paths(&paths).unwrap().quant_run_dir(&head.subject);
        assert!(dir.join("abundance.h5").is_file());
        assert!(!dir.join("abundance.tsv").exists());
        assert_eq!(db.generation_output_artifacts(head).unwrap().len(), 4);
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
    let de = project_head(&db, OutputGroup::De);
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
    assert!(tables.iter().all(|file| matches!(
        rnaa_stages::analysis_tables::TableFormat::for_artifact(file),
        rnaa_stages::analysis_tables::TableFormat::Table(_)
    )));
    assert!(!directory.join("de_condition_B_vs_A.tsv").exists());
    assert!(!directory.join("de_condition_B_vs_A_annotated.tsv").exists());
    assert!(!directory.join("size_factors.tsv").exists());
    for format in ["tsv", "csv"] {
        let exported = export(root.path(), "all", format);
        let delimiter = if format == "tsv" { b'\t' } else { b',' };
        for source in &tables {
            let fence = &Fence::never();
            let (file, identity) = source.open_verified_file(fence).unwrap();
            let table = TableReader::open(file, Some(&identity), fence).unwrap();
            assert_eq!(
                table.shape().rows,
                if source.kind == "SIZE_FACTORS" {
                    8
                } else {
                    100
                }
            );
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
                assert_table_projection(&table, &file, delimiter, annotated);
                assert!(source.matches_file().unwrap());
            }
        }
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
                .quant_run_dir(&head.subject)
                .join("abundance.tsv")
                .exists()
        );
    }
}
