//! Run only against rnaa-formats from commit 92c3b6d (hdf5-pure 0.47.0).
//! Pass the output fixture directory as the first argument.
use rnaa_formats::{matrix_h5::*, quant_h5, table_h5};
use std::{fs::File, path::PathBuf};
fn main() {
    let root = PathBuf::from(std::env::args_os().nth(1).expect("fixture directory"));
    std::fs::create_dir_all(&root).unwrap();
    quant_h5::write(
        File::create(root.join("quant.h5")).unwrap(),
        quant_h5::QuantValues {
            ids: &["txα", "tx2", "tx0"],
            lengths: &[1000, 2000, 100],
            effective_lengths: &[800.1234567890123, 1800.0, 0.0],
            counts: &[2.5000000000000004, 1e-200, 0.0],
            tpm: &[999999.9999999999, 1e-190, 0.0],
        },
        &|| Ok(()),
    )
    .unwrap();
    table_h5::write(
        File::create(root.join("de-results.h5")).unwrap(),
        table_h5::TableValues {
            kind: table_h5::TableKind::DeResults,
            ids: &["g\t1", "gλ"],
            annotations: Some(&[("symbol\nline", "protein_coding"), ("", "lncRNA")]),
            value: &|row, col| match (row, col) {
                (0, 1) => Some(-0.0),
                (0, 4) | (1, 5) => None,
                (1, 2) => Some(f64::from_bits(0x7ff8000000001234)),
                _ => Some(1e-300),
            },
        },
        &|| Ok(()),
    )
    .unwrap();
    table_h5::write(
        File::create(root.join("size-factors.h5")).unwrap(),
        table_h5::TableValues {
            kind: table_h5::TableKind::SizeFactors,
            ids: &["sampleA", "sampleλ"],
            annotations: None,
            value: &|row, _| Some([1.0000000000000002, 0.8][row]),
        },
        &|| Ok(()),
    )
    .unwrap();
    let rows = vec!["g1".to_string(), "gλ".to_string()];
    let columns = vec![
        "sampleA".to_string(),
        "sampleB".to_string(),
        "sampleλ".to_string(),
    ];
    for (name, kind) in [
        ("expression.h5", MatrixKind::Expression),
        ("counts.h5", MatrixKind::Counts),
    ] {
        let plan = MatrixPlan::new(
            2,
            3,
            kind,
            false,
            MatrixPlan::labels_size(&rows, &columns, None).unwrap(),
        )
        .unwrap();
        let mut writer =
            MatrixWriter::create(&root.join(name), plan, plan.output_bytes, &|| Ok(())).unwrap();
        if kind == MatrixKind::Counts {
            writer
                .push_u32(&[0, 1, u32::MAX, 3, 4, 5], &|| Ok(()))
                .unwrap();
        } else {
            writer
                .push_f64(
                    &[-0.0, 1e-200, -123.45678901234567, 4.0, 5.5, -9.0],
                    &|| Ok(()),
                )
                .unwrap();
        }
        writer.finish(&rows, &columns, None, &|| Ok(())).unwrap();
    }
    table_h5::TableReader::from_frozen_file(File::open(root.join("de-results.h5")).unwrap())
        .unwrap()
        .export(
            File::create(root.join("de-results.tsv")).unwrap(),
            b'\t',
            true,
            &|| Ok(()),
        )
        .unwrap();
    table_h5::TableReader::from_frozen_file(File::open(root.join("size-factors.h5")).unwrap())
        .unwrap()
        .export(
            File::create(root.join("size-factors.csv")).unwrap(),
            b',',
            false,
            &|| Ok(()),
        )
        .unwrap();
}
