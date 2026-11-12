use super::*;
use anyhow::{Result, bail};
use std::{cell::Cell, fs::File};

#[test]
fn biotype_bounds_precede_decoding_and_long_utf8_fields_are_interruptible() -> Result<()> {
    let root = tempfile::tempdir()?;
    let long = "λ🧬".repeat(30_000);
    let rows = vec!["g1".into(), "g2".into()];
    let columns = vec!["S".into()];
    let annotations = [("symbol", long.as_str()), ("", "")];
    for annotated in [false, true] {
        let path = root.path().join(format!("matrix-{annotated}.h5"));
        let metadata = annotated.then_some(annotations.as_slice());
        let plan = MatrixPlan::new(
            2,
            1,
            MatrixKind::Expression,
            annotated,
            MatrixPlan::labels_size(&rows, &columns, metadata)?,
        )?;
        let mut writer = MatrixWriter::create(&path, plan, plan.output_bytes, &|| Ok(()))?;
        writer.push_f64(&[1., 2.], &|| Ok(()))?;
        writer.finish(&rows, &columns, metadata, &|| Ok(()))?;
        let reader = MatrixReader::from_frozen_file(File::open(path)?, &|| Ok(()))?;
        if annotated {
            assert_eq!(reader.biotype_max_bytes(), Some(long.len() as u64));
            let windows = Cell::new(0);
            let error = reader
                .biotype(0, &|| {
                    windows.set(windows.get() + 1);
                    if windows.get() == 2 {
                        bail!("cancelled inside biotype field");
                    }
                    Ok(())
                })
                .unwrap_err();
            assert!(error.to_string().contains("cancelled inside biotype"));
            assert_eq!(windows.get(), 2);
            assert_eq!(reader.biotype(0, &|| Ok(()))?, long);
            assert_eq!(reader.biotype(1, &|| Ok(()))?, "");
            assert!(reader.biotype(2, &|| Ok(())).is_err());
        } else {
            assert_eq!(reader.biotype_max_bytes(), None);
            assert!(reader.biotype(0, &|| Ok(())).is_err());
        }
    }
    Ok(())
}

#[test]
fn wide_rows_cross_chunks_without_numeric_rounding_or_extra_matrix_copies() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("expression.h5");
    let rows = vec!["g\t1".into(), "g2".into(), "g3".into()];
    let columns = (0..10_003).map(|i| format!("S{i}")).collect::<Vec<_>>();
    let annotations = [("λ\nname", "type\""), ("", ""), ("", "")];
    let labels = MatrixPlan::labels_size(&rows, &columns, Some(&annotations))?;
    let plan = MatrixPlan::new(
        3,
        columns.len() as u64,
        MatrixKind::Expression,
        true,
        labels,
    )?;
    let mut writer = MatrixWriter::create(&path, plan, plan.output_bytes, &|| Ok(()))?;
    let value = |i: usize| match i % 5 {
        0 => -0.,
        1 => 1e-300,
        2 => f64::MAX,
        _ => i as f64,
    };
    for row in 0..3 {
        let values = (row * columns.len()..(row + 1) * columns.len())
            .map(value)
            .collect::<Vec<_>>();
        writer.push_f64(&values, &|| Ok(()))?;
    }
    writer.finish(&rows, &columns, Some(&annotations), &|| Ok(()))?;
    assert!(std::fs::metadata(&path)?.len() <= plan.output_bytes);
    let reader = MatrixReader::from_frozen_file(File::open(path)?, &|| Ok(()))?;
    assert_eq!(reader.columns(&|| Ok(()))?, columns);
    assert_eq!(reader.shape().row_id_bytes, 7);
    for row in 0..3 {
        assert_eq!(reader.row_id(row, &|| Ok(()))?, rows[row as usize]);
        let actual = reader.row_values(row, &|| Ok(()))?;
        for (i, number) in actual.iter().enumerate() {
            assert_eq!(
                number.to_bits(),
                value(row as usize * columns.len() + i).to_bits()
            );
        }
    }
    assert!(reader.read_cells(0, CELL_WINDOW + 1, &|| Ok(())).is_err());
    let mut bytes = Vec::new();
    reader.export(&mut bytes, b',', true, &|| Ok(()))?;
    let mut csv = csv::Reader::from_reader(bytes.as_slice());
    let row = csv.records().next().unwrap()?;
    assert_eq!(&row[0], "g\t1");
    assert_eq!(&row[1], "λ\nname");
    assert_eq!(&row[2], "type\"");
    Ok(())
}

#[test]
fn exact_count_integers_and_empty_annotation_arrays_survive_native_projection() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("counts.h5");
    let rows = vec!["g".into()];
    let columns = vec!["a".into(), "b".into()];
    let annotations = [("", "")];
    let plan = MatrixPlan::new(
        1,
        2,
        MatrixKind::Counts,
        true,
        MatrixPlan::labels_size(&rows, &columns, Some(&annotations))?,
    )?;
    let mut writer = MatrixWriter::create(&path, plan, plan.output_bytes, &|| Ok(()))?;
    writer.push_u32(&[0, u32::MAX], &|| Ok(()))?;
    writer.finish(&rows, &columns, Some(&annotations), &|| Ok(()))?;
    let reader = MatrixReader::from_frozen_file(File::open(path)?, &|| Ok(()))?;
    assert_eq!(reader.row_values(0, &|| Ok(()))?, [0., u32::MAX as f64]);
    let mut text = Vec::new();
    reader.export(&mut text, b'\t', false, &|| Ok(()))?;
    assert_eq!(text, b"gene_id\ta\tb\ng\t0\t4294967295\n");
    Ok(())
}

#[test]
fn insufficient_budget_partial_values_and_failed_writers_cannot_form_complete_matrices()
-> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("matrix.h5");
    let rows = vec!["g1".into(), "g2".into()];
    let columns = vec!["S".into()];
    let plan = MatrixPlan::new(
        2,
        1,
        MatrixKind::Expression,
        false,
        MatrixPlan::labels_size(&rows, &columns, None)?,
    )?;
    assert!(MatrixWriter::create(&path, plan, plan.output_bytes - 1, &|| Ok(())).is_err());
    assert!(!path.exists());
    let mut writer = MatrixWriter::create(&path, plan, plan.output_bytes, &|| Ok(()))?;
    writer.push_f64(&[1.], &|| Ok(()))?;
    assert!(writer.finish(&rows, &columns, None, &|| Ok(())).is_err());
    assert!(MatrixReader::from_frozen_file(File::open(&path)?, &|| Ok(())).is_err());
    let mut writer = MatrixWriter::create(&path, plan, plan.output_bytes, &|| Ok(()))?;
    assert!(writer.push_f64(&[1., 2.], &|| bail!("cancelled")).is_err());
    assert!(writer.finish(&rows, &columns, None, &|| Ok(())).is_err());
    assert!(MatrixReader::from_frozen_file(File::open(path)?, &|| Ok(())).is_err());
    Ok(())
}

#[test]
fn chunk_boundaries_remain_deterministic_across_different_producer_batch_sizes() -> Result<()> {
    let root = tempfile::tempdir()?;
    let rows = (0..25_003).map(|i| format!("g{i}")).collect::<Vec<_>>();
    let cols = vec!["S".into()];
    let plan = MatrixPlan::new(
        rows.len() as u64,
        1,
        MatrixKind::Expression,
        false,
        MatrixPlan::labels_size(&rows, &cols, None)?,
    )?;
    let values = (0..rows.len()).map(|i| i as f64).collect::<Vec<_>>();
    for (name, batch) in [("a.h5", 17), ("b.h5", 8192)] {
        let path = root.path().join(name);
        let mut writer = MatrixWriter::create(&path, plan, plan.output_bytes, &|| Ok(()))?;
        for part in values.chunks(batch) {
            writer.push_f64(part, &|| Ok(()))?;
        }
        writer.finish(&rows, &cols, None, &|| Ok(()))?;
    }
    assert_eq!(
        std::fs::read(root.path().join("a.h5"))?,
        std::fs::read(root.path().join("b.h5"))?
    );
    let reader = MatrixReader::from_frozen_file(File::open(root.path().join("a.h5"))?, &|| Ok(()))?;
    let calls = Cell::new(0);
    assert!(
        reader
            .read_cells(0, 8192, &|| {
                calls.set(calls.get() + 1);
                bail!("cancelled")
            })
            .is_err()
    );
    assert_eq!(calls.get(), 1);
    Ok(())
}

#[test]
fn dense_ieee_cells_preserve_undefined_values_and_require_identical_axes() -> Result<()> {
    use std::io::{Seek, SeekFrom, Write};
    let root = tempfile::tempdir()?;
    let path = root.path().join("dense.h5");
    let genes = vec!["a".into(), "b".into()];
    let plan = MatrixPlan::new(
        2,
        2,
        MatrixKind::DenseCorrelation,
        false,
        MatrixPlan::labels_size(&genes, &genes, None)?,
    )?;
    let values = [f64::from_bits(0x7ff8_0000_0000_1234), -0.0, 1e-300, 1.0];
    let mut writer = MatrixWriter::create(&path, plan, plan.output_bytes, &|| Ok(()))?;
    writer.push_f64(&values, &|| Ok(()))?;
    writer.finish(&genes, &genes, None, &|| Ok(()))?;
    let reader = MatrixReader::from_frozen_file(File::open(&path)?, &|| Ok(()))?;
    assert_eq!(
        reader
            .read_cells(0, 4, &|| Ok(()))?
            .iter()
            .map(|v| v.to_bits())
            .collect::<Vec<_>>(),
        values.iter().map(|v| v.to_bits()).collect::<Vec<_>>()
    );
    let mut text = Vec::new();
    reader.export(&mut text, b'\t', false, &|| Ok(()))?;
    assert!(text.starts_with(b"gene_id\ta\tb\na\tNaN\t-0\n"));
    drop(reader);
    let file = hdf5_pure::File::open(&path)?;
    let hdf5_pure::Layout::Contiguous {
        address: Some(address),
        ..
    } = file.dataset("columns_bytes")?.layout()?
    else {
        bail!("expected contiguous labels");
    };
    drop(file);
    let mut file = std::fs::OpenOptions::new().write(true).open(&path)?;
    file.seek(SeekFrom::Start(address))?;
    file.write_all(b"z")?;
    drop(file);
    assert!(
        MatrixReader::from_frozen_file(File::open(&path)?, &|| Ok(()))
            .err()
            .unwrap()
            .to_string()
            .contains("identical gene order")
    );
    Ok(())
}

#[test]
fn many_short_rows_share_fence_work_but_long_labels_still_cancel_in_windows() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("short-rows.h5");
    let rows: Vec<_> = (0..4096).map(|row| format!("g{row}")).collect();
    let columns = vec!["A".into(), "B".into()];
    let plan = MatrixPlan::new(
        rows.len() as u64,
        2,
        MatrixKind::Expression,
        false,
        MatrixPlan::labels_size(&rows, &columns, None)?,
    )?;
    let fences = Cell::new(0);
    let check = || {
        fences.set(fences.get() + 1);
        Ok(())
    };
    let mut writer = MatrixWriter::create(&path, plan, plan.output_bytes, &check)?;
    for row in 0..4096 {
        writer.push_f64(&[row as f64, -0.], &check)?;
    }
    writer.finish(&rows, &columns, None, &check)?;
    let reader = MatrixReader::from_frozen_file(File::open(path)?, &check)?;
    for row in 0..4096 {
        assert_eq!(reader.row_id(row, &check)?, rows[row as usize]);
        assert_eq!(reader.row_values(row, &check)?, [row as f64, -0.]);
    }
    assert!(
        fences.get() < 256,
        "short rows must not cause thousands of database fence queries: {}",
        fences.get()
    );
    let long_rows = vec!["x".repeat(1024 * 1024)];
    let plan = MatrixPlan::new(
        1,
        2,
        MatrixKind::Expression,
        false,
        MatrixPlan::labels_size(&long_rows, &columns, None)?,
    )?;
    let path = root.path().join("long-label.h5");
    let mut writer = MatrixWriter::create(&path, plan, plan.output_bytes, &|| Ok(()))?;
    writer.push_f64(&[1., 2.], &|| Ok(()))?;
    writer.finish(&long_rows, &columns, None, &|| Ok(()))?;
    let reader = MatrixReader::from_frozen_file(File::open(path)?, &|| Ok(()))?;
    let checks = Cell::new(0);
    assert!(
        reader
            .row_id(0, &|| {
                checks.set(checks.get() + 1);
                if checks.get() == 3 {
                    bail!("cancelled inside label windows");
                }
                Ok(())
            })
            .unwrap_err()
            .to_string()
            .contains("inside label windows")
    );
    assert_eq!(checks.get(), 3);
    Ok(())
}
