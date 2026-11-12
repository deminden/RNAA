//! Biotype identity/order/parity, annotation provenance and failure publication.
use super::super::matrix_input::read_for_test;
use super::*;
use rnaa_core::ManifestArtifact;
use rnaa_formats::{
    matrix::{MatrixData, write_matrix_tsv},
    matrix_h5::{MatrixKind, MatrixPlan, MatrixWriter},
};
use std::{cell::Cell, fs, path::Path};
const ANNOTATION: &str = "gene_id\tgene_biotype\nG1.1\tlncRNA\nG1.9\tprotein_coding\nG2.2\tprotein_coding\nG3.1_PAR_Y\tlncRNA\nG3.5\tprotein_coding\n";

fn matrix() -> MatrixData {
    MatrixData {
        row_ids: ["G1.4|alias", "G2.1", "G3.2_PAR_Y", "G3.1"]
            .map(str::to_owned)
            .to_vec(),
        col_ids: vec!["S\t1".into(), "S2".into()],
        values: vec![vec![-0., 1e-300], vec![2., 3.], vec![4., 5.], vec![6., 7.]],
    }
}
fn native(path: &Path, values: &MatrixData) -> Result<()> {
    let annotations = [
        ("s1", "protein_coding"),
        ("s2", "lncRNA"),
        ("s3", "protein_coding"),
        ("s4", "lncRNA"),
    ];
    let plan = MatrixPlan::new(
        4,
        2,
        MatrixKind::Expression,
        true,
        MatrixPlan::labels_size(&values.row_ids, &values.col_ids, Some(&annotations))?,
    )?;
    let mut writer = MatrixWriter::create(path, plan, plan.output_bytes, &|| Ok(()))?;
    for row in &values.values {
        writer.push_f64(row, &|| Ok(()))?;
    }
    writer.finish(
        &values.row_ids,
        &values.col_ids,
        Some(&annotations),
        &|| Ok(()),
    )
}
fn input(root: &Path, binary: bool) -> Result<ManifestArtifact> {
    let path = root.join(if binary { "matrix.h5" } else { "matrix.tsv" });
    if binary {
        native(&path, &matrix())?;
    } else {
        write_matrix_tsv(&path, &matrix())?;
    }
    ManifestArtifact::snapshot("MATRIX", &path)
}
fn assert_rows(path: &Path, expected: &[usize]) -> Result<()> {
    let actual = read_for_test(path)?;
    let original = matrix();
    assert_eq!(
        actual.row_ids,
        expected
            .iter()
            .map(|&i| original.row_ids[i].clone())
            .collect::<Vec<_>>()
    );
    assert_eq!(actual.col_ids, original.col_ids);
    for (row, &index) in actual.values.iter().zip(expected) {
        assert_eq!(
            row.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            original.values[index]
                .iter()
                .map(|v| v.to_bits())
                .collect::<Vec<_>>()
        );
    }
    Ok(())
}
#[test]
fn witnessed_biotypes_match_native_and_text_with_normalized_first_ids_and_par_y() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("annotation.tsv");
    fs::write(&path, ANNOTATION)?;
    let annotation = ManifestArtifact::snapshot("ANNOTATION", &path)?;
    for binary in [false, true] {
        let source = input(root.path(), binary)?;
        let plan = preflight_gene_selection_annotated_checked(
            &source,
            Some(&annotation),
            "biotype:protein_coding",
            &|| Ok(()),
        )?
        .unwrap();
        assert!(
            plan.verify_input_witnesses(std::slice::from_ref(&source))
                .is_err()
        );
        plan.verify_input_witnesses(&[source, annotation.clone()])?;
        let output = root.path().join("selected.h5");
        select_genes_with_plan_checked(&plan, "biotype:protein_coding", &output, &|| Ok(()))?;
        assert_rows(&output, &[1, 3])?; // reference overrides contradictory embedded types
    }
    Ok(())
}
#[test]
fn native_embedded_biotypes_work_without_an_external_table() -> Result<()> {
    let root = tempfile::tempdir()?;
    let source = input(root.path(), true)?;
    let spec = "  biotype: protein_coding  ";
    let plan = preflight_gene_selection_source_checked(&source, spec, &|| Ok(()))?.unwrap();
    plan.verify_input_witnesses(std::slice::from_ref(&source))?;
    let output = root.path().join("selected.h5");
    select_genes_with_plan_checked(&plan, spec, &output, &|| Ok(()))?;
    assert_rows(&output, &[0, 2])?;
    assert!(preflight_gene_selection_source_checked(&source, "biotype:  ", &|| Ok(())).is_err());
    let source = input(root.path(), false)?;
    assert!(
        preflight_gene_selection_source_checked(&source, "biotype:protein_coding", &|| Ok(()))
            .unwrap_err()
            .to_string()
            .contains("annotation")
    );
    Ok(())
}
#[test]
fn changed_annotations_caps_and_late_cancellation_preserve_selected_output() -> Result<()> {
    for binary in [false, true] {
        for failure in ["changed", "late", "cancel", "cap"] {
            let root = tempfile::tempdir()?;
            let source = input(root.path(), binary)?;
            let path = root.path().join("annotation.tsv");
            fs::write(&path, ANNOTATION)?;
            let annotation = ManifestArtifact::snapshot("ANNOTATION", &path)?;
            let spec = "biotype:protein_coding";
            let mut plan = preflight_gene_selection_annotated_checked(
                &source,
                Some(&annotation),
                spec,
                &|| Ok(()),
            )?
            .unwrap();
            let directory = root.path().join("out");
            fs::create_dir(&directory)?;
            let output = directory.join("selected.h5");
            fs::write(&output, b"previous selected")?;
            let mutate = || {
                fs::write(
                    &path,
                    ANNOTATION.replacen("protein_coding", "xxxxxxxxxxxxxx", 1),
                )
            };
            if failure == "changed" {
                mutate()?;
            }
            if failure == "cap" {
                plan.output_bytes = 1;
            }
            let changed = Cell::new(false);
            let result = select_genes_with_plan_checked(&plan, spec, &output, &|| {
                if fs::read_dir(&directory)?.count() > 1 {
                    if failure == "cancel" {
                        bail!("cancelled during biotype publication");
                    }
                    if failure == "late" && !changed.replace(true) {
                        mutate()?;
                    }
                }
                Ok(())
            });
            assert!(result.is_err(), "binary={binary}, {failure}");
            if failure == "late" {
                assert!(changed.get(), "must mutate after annotation consumption");
            }
            assert_eq!(fs::read(&output)?, b"previous selected");
            assert_eq!(fs::read_dir(&directory)?.count(), 1);
        }
    }
    Ok(())
}
#[test]
fn malformed_annotations_missing_matches_and_alias_outputs_are_rejected() -> Result<()> {
    let root = tempfile::tempdir()?;
    let source = input(root.path(), false)?;
    let path = root.path().join("annotation.tsv");
    let output = root.path().join("selected.h5");
    fs::write(&output, b"previous")?;
    for text in [
        "gene_id\tother\nG1\tcoding\n",
        "gene_id\tgene_biotype\tgene_biotype\nG1\ta\tb\n",
        "gene_id\tgene_biotype\nG1\tprotein_coding\nG2\n",
        "gene_id\tgene_biotype\nG1\tProtein_Coding\nG2\tProtein_Coding\n",
    ] {
        fs::write(&path, text)?;
        let ann = ManifestArtifact::snapshot("ANNOTATION", &path)?;
        let result = preflight_gene_selection_annotated_checked(
            &source,
            Some(&ann),
            "biotype:protein_coding",
            &|| Ok(()),
        )
        .and_then(|plan| {
            select_genes_with_plan_checked(
                &plan.unwrap(),
                "biotype:protein_coding",
                &output,
                &|| Ok(()),
            )
        });
        assert!(
            result.is_err(),
            "must reject malformed or unmatched annotation"
        );
        assert_eq!(fs::read(&output)?, b"previous");
    }
    fs::write(&path, ANNOTATION)?;
    let ann = ManifestArtifact::snapshot("ANNOTATION", &path)?;
    let plan = preflight_gene_selection_annotated_checked(
        &source,
        Some(&ann),
        "biotype:protein_coding",
        &|| Ok(()),
    )?
    .unwrap();
    assert!(
        select_genes_with_plan_checked(&plan, "biotype:protein_coding", &path, &|| Ok(()))
            .unwrap_err()
            .to_string()
            .contains("cannot replace")
    );
    assert_eq!(fs::read_to_string(path)?, ANNOTATION);
    Ok(())
}

#[test]
fn single_gene_biotype_passthrough_requires_a_matching_annotation() -> Result<()> {
    for (binary, external) in [(false, true), (true, true), (true, false)] {
        let root = tempfile::tempdir()?;
        let matrix = MatrixData {
            row_ids: vec!["G1.4|alias".into()],
            col_ids: vec!["A".into(), "B".into()],
            values: vec![vec![1., 2.]],
        };
        let path = root
            .path()
            .join(if binary { "matrix.h5" } else { "matrix.tsv" });
        if binary {
            let metadata = [("symbol", "coding")];
            let plan = MatrixPlan::new(
                1,
                2,
                MatrixKind::Expression,
                true,
                MatrixPlan::labels_size(&matrix.row_ids, &matrix.col_ids, Some(&metadata))?,
            )?;
            let mut writer = MatrixWriter::create(&path, plan, plan.output_bytes, &|| Ok(()))?;
            writer.push_f64(&matrix.values[0], &|| Ok(()))?;
            writer.finish(
                &matrix.row_ids,
                &matrix.col_ids,
                Some(&metadata),
                &|| Ok(()),
            )?;
        } else {
            write_matrix_tsv(&path, &matrix)?;
        }
        let source = ManifestArtifact::snapshot("MATRIX", &path)?;
        let annotation = root.path().join("annotation.tsv");
        fs::write(&annotation, "gene_id\tgene_biotype\nG1.1\tcoding\n")?;
        let annotation = external
            .then(|| ManifestArtifact::snapshot("ANNOTATION", &annotation))
            .transpose()?;
        let output = root.path().join("selected.h5");
        fs::write(&output, b"previous")?;
        for biotype in ["coding", "other"] {
            let spec = format!("biotype:{biotype}");
            let plan = preflight_gene_selection_annotated_checked(
                &source,
                annotation.as_ref(),
                &spec,
                &|| Ok(()),
            )?
            .unwrap();
            let result = select_genes_with_plan_checked(&plan, &spec, &output, &|| Ok(()));
            if biotype == "coding" {
                assert_eq!(result?, PathBuf::from(&source.path));
            } else {
                assert!(
                    result.is_err(),
                    "an unmatched single gene must never pass through"
                );
            }
            assert_eq!(fs::read(&output)?, b"previous");
        }
    }
    Ok(())
}
