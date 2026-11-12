//! Biotype selection through native/custom inputs, reuse and strict export.
use super::*;
use rnaa_core::generations::OutputGroup;
use rnaa_formats::matrix::MatrixData;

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
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let (paths, db) = setup(root);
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
    let current = paths.with_generation_heads(&db).unwrap();
    let normalized =
        support::tables::matrix(&current.de_project_dir(db.project_id()).join("vst.h5")).unwrap();
    let fixture =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../fixtures/native_workflow_counts.tsv");
    let external = support::tables::matrix(&fixture).unwrap();
    let binary = root.join("external.h5");
    // Deliberately disagree with the reference: explicit reference annotations win.
    let metadata = vec![("", "lncRNA"); external.row_ids.len()];
    let plan = rnaa_formats::matrix_h5::MatrixPlan::new(
        external.row_ids.len() as u64,
        external.col_ids.len() as u64,
        rnaa_formats::matrix_h5::MatrixKind::Expression,
        true,
        rnaa_formats::matrix_h5::MatrixPlan::labels_size(
            &external.row_ids,
            &external.col_ids,
            Some(&metadata),
        )
        .unwrap(),
    )
    .unwrap();
    let mut writer =
        rnaa_formats::matrix_h5::MatrixWriter::create(&binary, plan, plan.output_bytes, &|| Ok(()))
            .unwrap();
    for row in &external.values {
        writer.push_f64(row, &|| Ok(())).unwrap();
    }
    writer
        .finish(
            &external.row_ids,
            &external.col_ids,
            Some(&metadata),
            &|| Ok(()),
        )
        .unwrap();

    for (input, original) in [
        (None, &normalized),
        (Some(&fixture), &external),
        (Some(&binary), &external),
    ] {
        let mut args = vec![
            "corr",
            "--adjust",
            "none",
            "--geneset",
            "biotype:protein_coding",
            "--out",
            "edges:topk=5",
        ];
        if let Some(path) = input {
            args.extend(["--matrix", path.to_str().unwrap()]);
        }
        success(root, &args);
        let head = db
            .generation_head(OutputGroup::Corr, db.project_id())
            .unwrap()
            .unwrap();
        let current = paths.with_generation_heads(&db).unwrap();
        let selected =
            support::tables::matrix(&current.corr_dir.join("selected_matrix.h5")).unwrap();
        assert_subset(&selected, original, 2);
        let adjusted =
            support::tables::matrix(&current.corr_dir.join("adjusted_matrix.h5")).unwrap();
        assert_subset(&adjusted, original, 2);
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
        assert_eq!(
            db.generation_head(OutputGroup::Corr, db.project_id())
                .unwrap()
                .unwrap(),
            head
        );
    }
    let head = db
        .generation_head(OutputGroup::Corr, db.project_id())
        .unwrap()
        .unwrap();
    let current = paths.with_generation_heads(&db).unwrap();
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
    assert_eq!(
        db.generation_head(OutputGroup::Corr, db.project_id())
            .unwrap()
            .unwrap(),
        head
    );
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
    assert!(
        !command(
            root,
            &["export", "--what", "correlation", "--require-current"]
        )
        .status
        .success()
    );
    assert_eq!(
        db.generation_head(OutputGroup::Corr, db.project_id())
            .unwrap()
            .unwrap(),
        head
    );
    success(root, &["corr", "--matrix", binary.to_str().unwrap()]);
    let refreshed = paths.with_generation_heads(&db).unwrap();
    assert_subset(
        &support::tables::matrix(&refreshed.corr_dir.join("selected_matrix.h5")).unwrap(),
        &external,
        3,
    );
    assert_ne!(
        db.generation_head(OutputGroup::Corr, db.project_id())
            .unwrap()
            .unwrap(),
        head
    );
    assert!(
        exported(
            root,
            &["export", "--what", "correlation", "--require-current"]
        )
        .is_dir()
    );
}
