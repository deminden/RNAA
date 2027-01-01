use super::*;
use crate::delimited::Tables;
use crate::hdf_source::{self as source, fixture_file as frozen};
use anyhow::Result;
use rnaa_runtime::{
    Fence,
    error::{Condition, condition},
};
use std::{fs::File, io::Write};
use std::{
    sync::atomic::{AtomicBool, AtomicUsize, Ordering::Relaxed},
    time::Duration,
};

fn encode(values: TableValues<'_>) -> Result<Vec<u8>> {
    let mut bytes = Vec::new();
    write(&mut bytes, values, &Fence::never())?;
    Ok(bytes)
}

fn results() -> Result<Vec<u8>> {
    encode(TableValues {
        kind: TableKind::DeResults,
        ids: &["g\t1", "g2"],
        annotations: Some(&[("name\nline", "type\"1"), ("", "")]),
        estimability: None,
        stagewise: false,
        value: &|row, column| match (row, column) {
            (0, 1) => Some(-0.0),
            (0, 4) | (1, 5) => None,
            (1, 2) => Some(f64::from_bits(0x7ff8000000001234)),
            _ => Some(1e-300),
        },
    })
}

fn open(bytes: &[u8]) -> Result<TableReader> {
    TableReader::open(frozen(bytes)?, None, &Fence::never())
}

fn export(reader: &TableReader, delimiter: u8, annotated: bool) -> Result<Vec<u8>> {
    let mut output = Vec::new();
    reader.export(
        Tables::single(&mut output, delimiter, annotated),
        &Fence::never(),
    )?;
    Ok(output)
}

#[test]
fn export_memory_covers_long_annotations_after_the_first_offset_window() -> Result<()> {
    let identifiers = (0..=WINDOW)
        .map(|row| format!("gene{row:04}"))
        .collect::<Vec<_>>();
    let ids = identifiers.iter().map(String::as_str).collect::<Vec<_>>();
    let long = "label\n".repeat(30_000);
    let mut annotations = vec![("small", "type"); ids.len()];
    *annotations.last_mut().unwrap() = (&long, "type");
    let bytes = encode(TableValues {
        kind: TableKind::DeResults,
        ids: &ids,
        annotations: Some(&annotations),
        estimability: None,
        stagewise: false,
        value: &|_, _| Some(1.0),
    })?;
    let file = frozen(&bytes)?;
    let observed = file.metadata()?;
    assert_eq!(
        TableReader::export_memory_bytes(file, &observed, &Fence::never())?,
        EXPORT_WORK_MEMORY + 2 * (long.len() + "gene0000".len() + "type".len()) as u64
    );
    Ok(())
}

#[test]
fn exact_bits_nulls_annotations_and_both_text_projections() -> Result<()> {
    let bytes = results()?;
    assert_eq!(bytes, results()?, "data-only output must be deterministic");
    let (file, _) = source::open(
        frozen(&bytes)?,
        None,
        source::ReadMode::Contiguous,
        &Fence::never(),
    )?;
    assert_eq!(
        file.dataset("log2FoldChange")?.read_rows::<f64>(0..1)?[0].to_bits(),
        (-0.0_f64).to_bits()
    );
    assert_eq!(
        file.dataset("lfcSE")?.read_rows::<f64>(1..1 + 1)?[0].to_bits(),
        0x7ff8000000001234
    );
    assert_eq!(file.dataset("pvalue_valid")?.read_rows::<u8>(0..2)?, [0, 1]);
    assert_eq!(
        file.dataset("pvalue")?.read_rows::<f64>(0..1)?[0].to_bits(),
        0
    );
    let reader = open(&bytes)?;
    assert_eq!(
        reader.shape(),
        TableShape {
            kind: TableKind::DeResults,
            rows: 2,
            annotated: true
        }
    );
    let mut raw = Vec::new();
    reader.visit(&Fence::never(), |row| {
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
        let (mut plain, mut annotated) = (Vec::new(), Vec::new());
        reader.export(
            Tables::both(&mut plain, &mut annotated, delimiter),
            &Fence::never(),
        )?;
        for (annotated, paired) in [(false, plain), (true, annotated)] {
            let output = export(&reader, delimiter, annotated)?;
            assert_eq!(paired, output);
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
    let results = open(&encode(TableValues {
        kind: TableKind::DeResults,
        ids: &["g"],
        annotations: Some(&[("", "")]),
        estimability: None,
        stagewise: false,
        value: &|_, _| Some(0.0),
    })?)?;
    export(&results, b'\t', true)?;
    let reader = open(&encode(TableValues {
        kind: TableKind::SizeFactors,
        ids: &["sample1"],
        annotations: None,
        estimability: None,
        stagewise: false,
        value: &|_, _| Some(1.25),
    })?)?;
    let output = export(&reader, b'\t', false)?;
    assert_eq!(output, b"sample\tsize_factor\nsample1\t1.25\n");
    assert!(
        reader
            .export(Tables::single(Vec::new(), b'\t', true), &Fence::never())
            .is_err()
    );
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
                    estimability: None,
                    stagewise: false,
                    value: &|_, _| number
                },
                &Fence::never()
            )
            .is_err()
        );
        assert!(output.is_empty());
    }
    Ok(())
}

#[test]
fn cancellation_during_encoding_preserves_the_error_and_stops_the_sink() -> Result<()> {
    struct CancelAfterWrite<'a> {
        bytes: usize,
        cancelled: &'a AtomicBool,
    }

    impl Write for CancelAfterWrite<'_> {
        fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
            let n = bytes.len().min(4096);
            self.bytes += n;
            self.cancelled.store(true, Relaxed);
            Ok(n)
        }

        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }

    let cancelled = AtomicBool::new(false);
    let mut output = CancelAfterWrite {
        bytes: 0,
        cancelled: &cancelled,
    };
    let probe = || {
        if cancelled.load(Relaxed) {
            return Err(std::io::Error::new(std::io::ErrorKind::Interrupted, "lease lost").into());
        }
        Ok(())
    };
    let id = "λ".repeat(65_536);
    let error = write(
        &mut output,
        TableValues {
            kind: TableKind::SizeFactors,
            ids: &[&id],
            annotations: None,
            estimability: None,
            stagewise: false,
            value: &|_, _| Some(1.0),
        },
        &Fence::with_interval(&probe, Duration::ZERO),
    )
    .unwrap_err();
    let original = error.downcast_ref::<std::io::Error>().unwrap();
    assert_eq!(original.kind(), std::io::ErrorKind::Interrupted);
    assert_eq!(original.to_string(), "lease lost");
    assert!((1..=4096).contains(&output.bytes));
    Ok(())
}

#[test]
fn bad_mask_required_null_or_noncanonical_missing_value_is_rejected() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("bad.h5");
    for (name, valid, number) in [
        ("pvalue", 2, 0.0),
        ("baseMean", 0, 0.0),
        ("pvalue", 0, -0.0),
    ] {
        std::fs::write(&path, results()?)?;
        let file = hdf5_pure::File::open_rw(&path)?;
        file.dataset(name)?.write(&[number, 1.0])?;
        file.dataset(&format!("{name}_valid"))?
            .write(&[valid as u8, 1])?;
        file.commit()?;
        file.close()?;
        let reader = TableReader::open(File::open(&path)?, None, &Fence::never())?;
        assert!(
            export(&reader, b'\t', false).is_err(),
            "{name} with mask {valid}"
        );
    }
    Ok(())
}

#[test]
fn malformed_shape_offsets_and_utf8_cannot_be_exported() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("bad.h5");
    for failure in ["shape", "first offset", "offsets", "last offset", "utf8"] {
        std::fs::write(&path, results()?)?;
        let file = hdf5_pure::File::open_rw(&path)?;
        match failure {
            "shape" => {
                file.root().delete("padj")?;
                file.commit()?;
                file.root().create_dataset("padj", |data| {
                    data.with_data::<f64>(&[1.0]);
                })?;
            }
            "first offset" | "offsets" | "last offset" => {
                let offsets = match failure {
                    "first offset" => [1_u64, 3, 5],
                    "last offset" => [0, 3, 4],
                    _ => [0, 100, 5],
                };
                file.dataset("ids_offsets")?.write(&offsets)?;
            }
            _ => {
                file.dataset("ids_bytes")?.write(&[255_u8, 0, 0, 0, 0])?;
            }
        }
        file.commit()?;
        file.close()?;
        let result = TableReader::open(File::open(&path)?, None, &Fence::never())
            .and_then(|reader| export(&reader, b'\t', false));
        assert!(result.is_err(), "malformed {failure} was accepted");
        if failure != "utf8" {
            let file = File::open(&path)?;
            let observed = file.metadata()?;
            assert!(
                TableReader::export_memory_bytes(file, &observed, &Fence::never()).is_err(),
                "projection accepted malformed {failure}"
            );
        }
    }
    Ok(())
}

#[test]
fn long_quoted_utf8_labels_cross_windows_and_cancellation_interrupts_them() -> Result<()> {
    let id = "λ\"\t\n".repeat(30_000);
    let reader = open(&encode(TableValues {
        kind: TableKind::SizeFactors,
        ids: &[&id],
        annotations: None,
        estimability: None,
        stagewise: false,
        value: &|_, _| Some(1.0),
    })?)?;
    let output = export(&reader, b',', false)?;
    let mut csv = csv::Reader::from_reader(output.as_slice());
    assert_eq!(csv.records().next().unwrap()?[0], id);
    let probes = AtomicUsize::new(0);
    let probe = || {
        // The first calls cover the numerical column, the row and the first
        // label window. Reject ownership before reading the second window.
        if probes.fetch_add(1, Relaxed) >= 3 {
            return Err(Condition::Cancelled.into());
        }
        Ok(())
    };
    let fence = &Fence::with_interval(&probe, Duration::ZERO);
    let error = reader
        .visit(fence, |_| panic!("cancelled row was delivered"))
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    Ok(())
}

#[test]
fn numerical_windows_preserve_order_and_missing_values_across_large_tables() -> Result<()> {
    let names = (0..25_003).map(|i| format!("g{i}")).collect::<Vec<_>>();
    let ids = names.iter().map(String::as_str).collect::<Vec<_>>();
    let reader = open(&encode(TableValues {
        kind: TableKind::DeResults,
        ids: &ids,
        annotations: None,
        estimability: None,
        stagewise: false,
        value: &|row, column| {
            if column == 5 && row.is_multiple_of(17) {
                None
            } else {
                Some((row * 6 + column) as f64)
            }
        },
    })?)?;
    let output = export(&reader, b'\t', false)?;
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
