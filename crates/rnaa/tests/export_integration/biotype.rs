//! Biotype selection through native/custom inputs, reuse and strict export.
use super::*;
use crate::support::catalog::project_head;
use crate::support::catalog::published_paths;
use crate::support::commands::corr_unadjusted;
use rnaa_formats::matrix::fixture::MatrixData;
use rnaa_storage::generations::OutputGroup;

fn assert_subset(actual: &MatrixData, original: &MatrixData, stride: usize) {
    let expected = (0..original.row_ids.len())
        .filter(|index| index % stride == 0)
        .collect::<Vec<_>>();
    assert_eq!(actual.col_ids, original.col_ids);
    assert_eq!(
        actual.row_ids,
        expected
            .iter()
            .map(|&i| original.row_ids[i].clone())
            .collect::<Vec<_>>()
    );
    assert_eq!(actual.values.len(), expected.len());
    for (row, index) in actual.values.iter().zip(expected) {
        assert_eq!(
            row.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            original.values[index]
                .iter()
                .map(|v| v.to_bits())
                .collect::<Vec<_>>()
        );
    }
}

#[test]
fn biotype_selection_preserves_values_reuses_and_fences_reference_changes() {
    let (temp, paths, db) = crate::support::native::temporary_project();
    let root = temp.path();
    let config = ProjectConfig::load(&paths.config_path).unwrap();
    let mut gtf = String::new();
    std::io::Read::read_to_string(
        &mut flate2::read::MultiGzDecoder::new(fs::File::open(&config.refs.custom_gtf).unwrap()),
        &mut gtf,
    )
    .unwrap();
    let change_types = |stride: usize| {
        let text = gtf
            .lines()
            .enumerate()
            .map(|(index, line)| {
                let biotype = if index % stride == 0 {
                    "protein_coding"
                } else {
                    "lncRNA"
                };
                format!(
                    "{}\n",
                    line.replace(
                        "gene_type \"protein_coding\"",
                        &format!("gene_type \"{biotype}\"")
                    )
                )
            })
            .collect::<String>();
        support::native::gzip(Path::new(&config.refs.custom_gtf), &text);
        success(root, &["refs", "prepare"]);
    };
    change_types(2);
    success(root, &["normalize"]);
    let current = published_paths(&paths, &db);
    let normalized =
        support::tables::matrix(&current.de_project_dir(db.project_id()).join("vst.h5")).unwrap();
    let fixture = support::native::workflow_counts_path();
    let external = support::tables::matrix(&fixture).unwrap();
    let binary = root.join("external.h5");
    // Deliberately disagree with the reference: explicit reference annotations win.
    let metadata = vec![("", "lncRNA"); external.row_ids.len()];
    rnaa_formats::matrix::fixture::write_expression_hdf5(&binary, &external, Some(&metadata))
        .unwrap();

    for (input, original) in [
        (None, &normalized),
        (Some(&fixture), &external),
        (Some(&binary), &external),
    ] {
        let mut args = corr_unadjusted("biotype:protein_coding", "edges:topk=5").to_vec();
        if let Some(path) = input {
            args.extend(["--matrix", path.to_str().unwrap()]);
        }
        success(root, &args);
        let head = project_head(&db, OutputGroup::Corr);
        let current = published_paths(&paths, &db);
        let selected =
            support::tables::matrix(&current.corr_dir.join("selected_matrix.h5")).unwrap();
        assert_subset(&selected, original, 2);
        let adjusted =
            support::tables::matrix(&current.corr_dir.join("adjusted_matrix.h5")).unwrap();
        assert_subset(&adjusted, original, 2);
        support::native::configure_current_correlation(&paths, &db);
        let export = exported(
            root,
            &[
                "export",
                "--what",
                "correlation",
                "--format",
                "csv",
                "--require-current",
            ],
        );
        let mut reader = csv::Reader::from_path(export.join("corr/adjusted_matrix.csv")).unwrap();
        assert_eq!(
            reader.headers().unwrap().iter().skip(1).collect::<Vec<_>>(),
            original.col_ids
        );
        let records = reader.records().map(Result::unwrap).collect::<Vec<_>>();
        assert_eq!(records.len(), selected.row_ids.len());
        for (index, record) in records.iter().enumerate() {
            assert_eq!(&record[0], selected.row_ids[index]);
            assert_eq!(
                record
                    .iter()
                    .skip(1)
                    .map(|v| v.parse::<f64>().unwrap().to_bits())
                    .collect::<Vec<_>>(),
                selected.values[index]
                    .iter()
                    .map(|v| v.to_bits())
                    .collect::<Vec<_>>()
            );
        }
        success(root, &args);
        assert_eq!(project_head(&db, OutputGroup::Corr), head);
    }
    let head = project_head(&db, OutputGroup::Corr);
    let current = published_paths(&paths, &db);
    let selected_before = fs::read(current.corr_dir.join("selected_matrix.h5")).unwrap();
    let no_matches = command(
        root,
        &[
            "corr",
            "--matrix",
            binary.to_str().unwrap(),
            "--geneset",
            "biotype:unknown",
        ],
    );
    assert!(!no_matches.status.success());
    assert_eq!(project_head(&db, OutputGroup::Corr), head);
    assert_eq!(
        fs::read(current.corr_dir.join("selected_matrix.h5")).unwrap(),
        selected_before
    );
    // Restore the selected grammar, then change only the reference's biotypes.
    success(
        root,
        &[
            "corr",
            "--matrix",
            binary.to_str().unwrap(),
            "--geneset",
            "biotype:protein_coding",
        ],
    );
    change_types(3);
    crate::support::commands::failure(root, crate::support::commands::EXPORT_CURRENT_CORRELATION);
    assert_eq!(project_head(&db, OutputGroup::Corr), head);
    success(root, &["corr", "--matrix", binary.to_str().unwrap()]);
    let refreshed = published_paths(&paths, &db);
    assert_subset(
        &support::tables::matrix(&refreshed.corr_dir.join("selected_matrix.h5")).unwrap(),
        &external,
        3,
    );
    assert_ne!(project_head(&db, OutputGroup::Corr), head);
    assert!(exported(root, crate::support::commands::EXPORT_CURRENT_CORRELATION).is_dir());
}
