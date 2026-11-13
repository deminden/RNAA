use super::*;
use crate::hdf_source as source;
use anyhow::{Result, bail};
use std::{
    cell::Cell,
    io::{Read, Seek, SeekFrom},
};
use std::{fs::File, io::Write};

fn frozen(bytes: &[u8]) -> Result<File> {
    let mut file = tempfile::tempfile()?;
    file.write_all(bytes)?;
    file.seek(SeekFrom::Start(0))?;
    Ok(file)
}
fn results() -> Result<Vec<u8>> {
    let mut bytes = Vec::new();
    write(
        &mut bytes,
        TableValues {
            kind: TableKind::DeResults,
            ids: &["g\t1", "g2"],
            annotations: Some(&[("name\nline", "type\"1"), ("", "")]),
            value: &|row, column| match (row, column) {
                (0, 1) => Some(-0.0),
                (0, 4) => None,
                (1, 5) => None,
                (1, 2) => Some(f64::from_bits(0x7ff8000000001234)),
                _ => Some(1e-300),
            },
        },
        &|| Ok(()),
    )?;
    Ok(bytes)
}

#[test]
fn exact_bits_nulls_annotations_and_both_text_projections() -> Result<()> {
    let bytes = results()?;
    assert_eq!(bytes, results()?, "data-only output must be deterministic");
    let file = source::open(frozen(&bytes)?)?;
    assert_eq!(
        file.dataset("log2FoldChange")?.read_f64_rows(0, 1)?[0].to_bits(),
        (-0.0_f64).to_bits()
    );
    assert_eq!(
        file.dataset("lfcSE")?.read_f64_rows(1, 1)?[0].to_bits(),
        0x7ff8000000001234
    );
    assert_eq!(file.dataset("pvalue_valid")?.read_u8_rows(0, 2)?, [0, 1]);
    assert_eq!(file.dataset("pvalue")?.read_f64_rows(0, 1)?[0].to_bits(), 0);
    let reader = TableReader::from_frozen_file(frozen(&bytes)?)?;
    assert_eq!(
        reader.shape(),
        TableShape {
            kind: TableKind::DeResults,
            rows: 2,
            annotated: true
        }
    );
    let mut raw = Vec::new();
    reader.visit(&|| Ok(()), |row| {
        raw.push(row);
        Ok(())
    })?;
    assert_eq!(raw[0].id, "g\t1");
    assert_eq!(
        raw[0].annotations,
        Some(("name\nline".into(), "type\"1".into()))
    );
    assert_eq!(raw[0].values[1].unwrap().to_bits(), (-0.0_f64).to_bits());
    assert_eq!(raw[0].values[4], None);
    assert_eq!(raw[1].values[2].unwrap().to_bits(), 0x7ff8000000001234);
    assert_eq!(raw[1].values[5], None);
    for delimiter in *b"\t," {
        for annotated in [false, true] {
            let mut output = Vec::new();
            reader.export(&mut output, delimiter, annotated, &|| Ok(()))?;
            let mut csv = csv::ReaderBuilder::new()
                .delimiter(delimiter)
                .from_reader(output.as_slice());
            let header = csv.headers()?.clone();
            let rows = csv.records().collect::<std::result::Result<Vec<_>, _>>()?;
            assert_eq!(&rows[0][0], "g\t1");
            assert_eq!(
                &rows[0][header.iter().position(|c| c == "pvalue").unwrap()],
                ""
            );
            assert_eq!(
                &rows[1][header.iter().position(|c| c == "padj").unwrap()],
                ""
            );
            if annotated {
                assert_eq!(&rows[0][1], "name\nline");
                assert_eq!(&rows[0][2], "type\"1");
                assert_eq!(&rows[1][1], "");
            }
        }
    }
    Ok(())
}

#[test]
fn all_empty_annotation_bytes_are_legal_and_size_factor_schema_is_distinct() -> Result<()> {
    let mut bytes = Vec::new();
    write(
        &mut bytes,
        TableValues {
            kind: TableKind::DeResults,
            ids: &["g"],
            annotations: Some(&[("", "")]),
            value: &|_, _| Some(0.0),
        },
        &|| Ok(()),
    )?;
    let reader = TableReader::from_frozen_file(frozen(&bytes)?)?;
    reader.export(Vec::new(), b'\t', true, &|| Ok(()))?;
    bytes.clear();
    write(
        &mut bytes,
        TableValues {
            kind: TableKind::SizeFactors,
            ids: &["sample1"],
            annotations: None,
            value: &|_, _| Some(1.25),
        },
        &|| Ok(()),
    )?;
    let reader = TableReader::from_frozen_file(frozen(&bytes)?)?;
    let mut output = Vec::new();
    reader.export(&mut output, b'\t', false, &|| Ok(()))?;
    assert_eq!(output, b"sample\tsize_factor\nsample1\t1.25\n");
    assert!(reader.export(Vec::new(), b'\t', true, &|| Ok(())).is_err());
    Ok(())
}

#[test]
fn invalid_inputs_never_reach_the_output_stream() -> Result<()> {
    for (ids, kind, number) in [
        (vec!["g", "g"], TableKind::DeResults, Some(1.)),
        (vec![" "], TableKind::DeResults, Some(1.)),
        (vec!["g"], TableKind::DeResults, None),
        (vec!["s"], TableKind::SizeFactors, Some(0.)),
        (vec!["s"], TableKind::SizeFactors, Some(f64::INFINITY)),
    ] {
        let mut output = Vec::new();
        assert!(
            write(
                &mut output,
                TableValues {
                    kind,
                    ids: &ids,
                    annotations: None,
                    value: &|_, _| number
                },
                &|| Ok(())
            )
            .is_err()
        );
        assert!(output.is_empty());
    }
    Ok(())
}

#[test]
fn bad_mask_required_null_or_noncanonical_missing_value_is_rejected() -> Result<()> {
    let root = tempfile::tempdir()?;
    for (name, valid, number) in [
        ("pvalue", 2, 0.0),
        ("baseMean", 0, 0.0),
        ("pvalue", 0, -0.0),
    ] {
        let path = root.path().join("bad.h5");
        std::fs::write(&path, results()?)?;
        let file = hdf5_pure::File::open_rw(&path)?;
        file.dataset(name)?.write(&[number, 1.0])?;
        file.dataset(&format!("{name}_valid"))?
            .write(&[valid as u8, 1])?;
        file.commit()?;
        file.close()?;
        let reader = TableReader::from_frozen_file(File::open(path)?)?;
        assert!(reader.export(Vec::new(), b'\t', false, &|| Ok(())).is_err());
    }
    Ok(())
}

#[test]
fn malformed_shape_offsets_and_utf8_cannot_be_exported() -> Result<()> {
    let root = tempfile::tempdir()?;
    for failure in ["shape", "offsets", "utf8"] {
        let path = root.path().join("bad.h5");
        std::fs::write(&path, results()?)?;
        let file = hdf5_pure::File::open_rw(&path)?;
        match failure {
            "shape" => {
                file.root().delete("padj")?;
                file.commit()?;
                file.root().create_dataset("padj", |data| {
                    data.with_f64_data(&[1.0]);
                })?;
            }
            "offsets" => {
                file.dataset("ids_offsets")?.write(&[0_u64, 100, 5])?;
            }
            _ => {
                file.dataset("ids_bytes")?.write(&[255_u8, 0, 0, 0, 0])?;
            }
        }
        file.commit()?;
        file.close()?;
        let result = TableReader::from_frozen_file(File::open(path)?)
            .and_then(|r| r.export(Vec::new(), b'\t', false, &|| Ok(())));
        assert!(result.is_err(), "malformed {failure} was accepted");
    }
    Ok(())
}

#[test]
fn long_quoted_utf8_labels_cross_windows_and_cancellation_interrupts_them() -> Result<()> {
    let id = "λ\"\t\n".repeat(30_000);
    let mut bytes = Vec::new();
    write(
        &mut bytes,
        TableValues {
            kind: TableKind::SizeFactors,
            ids: &[&id],
            annotations: None,
            value: &|_, _| Some(1.0),
        },
        &|| Ok(()),
    )?;
    let reader = TableReader::from_frozen_file(frozen(&bytes)?)?;
    let mut output = Vec::new();
    reader.export(&mut output, b',', false, &|| Ok(()))?;
    let mut csv = csv::Reader::from_reader(output.as_slice());
    assert_eq!(csv.records().next().unwrap()?[0], id);
    let calls = Cell::new(0);
    let result = reader.export(Vec::new(), b',', false, &|| {
        calls.set(calls.get() + 1);
        if calls.get() == 4 {
            bail!("cancelled long table label");
        }
        Ok(())
    });
    assert!(format!("{:#}", result.unwrap_err()).contains("cancelled long table label"));
    let mut file = frozen(&bytes)?;
    let mut observed = Vec::new();
    file.read_to_end(&mut observed)?;
    assert_eq!(observed, bytes);
    Ok(())
}

#[test]
fn numerical_windows_preserve_order_and_missing_values_across_large_tables() -> Result<()> {
    let names = (0..25_003).map(|i| format!("g{i}")).collect::<Vec<_>>();
    let ids = names.iter().map(String::as_str).collect::<Vec<_>>();
    let mut bytes = Vec::new();
    write(
        &mut bytes,
        TableValues {
            kind: TableKind::DeResults,
            ids: &ids,
            annotations: None,
            value: &|row, column| {
                if column == 5 && row.is_multiple_of(17) {
                    None
                } else {
                    Some((row * 6 + column) as f64)
                }
            },
        },
        &|| Ok(()),
    )?;
    let reader = TableReader::from_frozen_file(frozen(&bytes)?)?;
    let mut output = Vec::new();
    reader.export(&mut output, b'\t', false, &|| Ok(()))?;
    let rows = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(output.as_slice())
        .records()
        .collect::<std::result::Result<Vec<_>, _>>()?;
    assert_eq!(rows.len(), names.len());
    for (i, row) in rows.iter().enumerate() {
        assert_eq!(row[0], names[i]);
        assert_eq!(&row[1], &(i * 6).to_string());
        assert_eq!(
            &row[6],
            &if i.is_multiple_of(17) {
                String::new()
            } else {
                (i * 6 + 5).to_string()
            }
        );
    }
    Ok(())
}
