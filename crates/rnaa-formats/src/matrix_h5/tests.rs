use super::*;
use crate::delimited::Tables;
use anyhow::{Result, bail};
use rnaa_runtime::{
    Fence,
    error::{Condition, condition},
};
use std::{
    fs::File,
    io::Write as _,
    sync::atomic::{AtomicBool, AtomicUsize, Ordering::Relaxed},
    time::Duration,
};

#[test]
fn deflate_chunks_read_across_boundaries_and_recheck_cached_source() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("counts.h5");
    let ids = |axis, n| (0..n).map(|i| format!("{axis}{i}")).collect::<Vec<_>>();
    let (row_ids, column_ids) = (ids("rows", 128), ids("columns", 129));
    let plan = MatrixPlan::from_labels(MatrixKind::Counts, &row_ids, &column_ids, None)?;
    let cells = plan.cells();
    let values: Vec<_> = (0..cells).map(|cell| (cell % 17) as u32).collect();
    let fence = Fence::never();
    let mut writer = MatrixWriter::create(&path, plan, plan.output_bytes, &fence)?;
    writer.push_u32(&values, &fence)?;
    writer.finish(&row_ids, &column_ids, None, &fence)?;
    let data = hdf5_pure::File::open(&path)?.dataset("values")?;
    assert_eq!(data.filters()?, [hdf5_pure::FilterId::Deflate]);
    assert_eq!(data.read::<u32>()?, values);
    assert!(std::fs::metadata(&path)?.len() < cells * 4);
    let reader = MatrixReader::open(File::open(&path)?, None, &fence)?;
    assert_eq!(reader.shape().rows, plan.rows);
    let start = CELL_WINDOW - 3;
    assert_eq!(
        reader.read_cell_window(start, 6, &fence)?,
        values[start as usize..start as usize + 6]
            .iter()
            .copied()
            .map(f64::from)
            .collect::<Vec<_>>()
    );
    assert_eq!(
        reader.read_cell_window(cells - 1, 1, &fence)?,
        [f64::from(values[cells as usize - 1])]
    );
    std::fs::OpenOptions::new()
        .append(true)
        .open(&path)?
        .write_all(b"changed")?;
    assert!(reader.read_cell_window(cells - 1, 1, &fence).is_err());
    Ok(())
}

#[test]
fn compressible_dense_text_export_is_budgeted_from_cells_and_labels() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("dense.h5");
    let axes = (0..100)
        .map(|gene| format!("gene{gene}"))
        .collect::<Vec<_>>();
    let plan = MatrixPlan::from_labels(MatrixKind::DenseCorrelation, &axes, &axes, None)?;
    let fence = Fence::never();
    let mut writer = MatrixWriter::create(&path, plan, plan.output_bytes, &fence)?;
    for _ in &axes {
        writer.push_f64(&[-f64::from_bits(1); 100], &fence)?;
    }
    writer.finish(&axes, &axes, None, &fence)?;

    let file = File::open(&path)?;
    let metadata = file.metadata()?;
    let projection = MatrixProjection::from_verified_file(file, &metadata, false, &fence)?;
    let reader = MatrixReader::open(File::open(path)?, None, &fence)?;
    let mut output = Vec::new();
    reader.export(Tables::single(&mut output, b'\t', false), &fence)?;
    assert_eq!(projection.logical_bytes, 80_000);
    assert!(output.len() as u64 > metadata.len() * 64 + 64 * 1024);
    assert!(output.len() as u64 <= projection.output_bytes);
    Ok(())
}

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
        let plan = MatrixPlan::from_labels(MatrixKind::Expression, &rows, &columns, metadata)?;
        let mut writer = MatrixWriter::create(&path, plan, plan.output_bytes, &Fence::never())?;
        writer.push_f64(&[1., 2.], &Fence::never())?;
        writer.finish(&rows, &columns, metadata, &Fence::never())?;
        let reader = MatrixReader::open(File::open(path)?, None, &Fence::never())?;
        if annotated {
            assert_eq!(reader.biotype_max_bytes(), Some(long.len() as u64));
            let windows = AtomicUsize::new(0);
            let probe = || {
                if windows.fetch_add(1, Relaxed) >= 2 {
                    return Err(Condition::Cancelled.with_message("cancelled inside biotype field"));
                }
                Ok(())
            };
            let error = reader
                .biotype(0, &Fence::with_interval(&probe, Duration::ZERO))
                .unwrap_err();
            assert_eq!(condition(&error), Some(Condition::Cancelled));
            assert_eq!(reader.biotype(0, &Fence::never())?, long);
            assert_eq!(reader.biotype(1, &Fence::never())?, "");
            assert!(reader.biotype(2, &Fence::never()).is_err());
        } else {
            assert_eq!(reader.biotype_max_bytes(), None);
            assert!(reader.biotype(0, &Fence::never()).is_err());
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
    let plan =
        MatrixPlan::from_labels(MatrixKind::Expression, &rows, &columns, Some(&annotations))?;
    let mut writer = MatrixWriter::create(&path, plan, plan.output_bytes, &Fence::never())?;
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
        writer.push_f64(&values, &Fence::never())?;
    }
    writer.finish(&rows, &columns, Some(&annotations), &Fence::never())?;
    assert!(std::fs::metadata(&path)?.len() <= plan.output_bytes);
    let reader = MatrixReader::open(File::open(path)?, None, &Fence::never())?;
    assert_eq!(reader.columns(&Fence::never())?, columns);
    assert_eq!(reader.shape().row_id_bytes, 7);
    let mut flat = vec![-17.0];
    for row in 0..3 {
        assert_eq!(reader.row_id(row, &Fence::never())?, rows[row as usize]);
        reader.append_row_values(row, &mut flat, &Fence::never())?;
    }
    assert_eq!(flat[0], -17.0);
    assert_eq!(flat.len(), 1 + rows.len() * columns.len());
    for (i, number) in flat[1..].iter().enumerate() {
        assert_eq!(number.to_bits(), value(i).to_bits());
    }
    assert!(
        reader
            .read_cell_window(
                0,
                crate::hdf_source::MAX_RAW_READ as u64 / 8 + 1,
                &Fence::never()
            )
            .is_err()
    );
    let mut bytes = Vec::new();
    reader.export(Tables::single(&mut bytes, b',', true), &Fence::never())?;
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
    let plan = MatrixPlan::from_labels(MatrixKind::Counts, &rows, &columns, Some(&annotations))?;
    let mut writer = MatrixWriter::create(&path, plan, plan.output_bytes, &Fence::never())?;
    writer.push_u32(&[0, u32::MAX], &Fence::never())?;
    writer.finish(&rows, &columns, Some(&annotations), &Fence::never())?;
    let reader = MatrixReader::open(File::open(path)?, None, &Fence::never())?;
    assert_eq!(
        reader.row_values(0, &Fence::never())?,
        [0., u32::MAX as f64]
    );
    let mut text = Vec::new();
    reader.export(Tables::single(&mut text, b'\t', false), &Fence::never())?;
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
    let plan = MatrixPlan::from_labels(MatrixKind::Expression, &rows, &columns, None)?;
    assert!(MatrixWriter::create(&path, plan, plan.output_bytes - 1, &Fence::never()).is_err());
    assert!(!path.exists());
    let mut writer = MatrixWriter::create(&path, plan, plan.output_bytes, &Fence::never())?;
    writer.push_f64(&[1.], &Fence::never())?;
    assert!(
        writer
            .finish(&rows, &columns, None, &Fence::never())
            .is_err()
    );
    assert!(MatrixReader::open(File::open(&path)?, None, &Fence::never()).is_err());
    let fence = &Fence::never();
    let cancelled = &Fence::new(&|| bail!("cancelled"));
    for (values, active) in [([1., f64::NAN], fence), ([1., 2.], cancelled)] {
        let mut writer = MatrixWriter::create(&path, plan, plan.output_bytes, fence)?;
        assert!(writer.push_f64(&values, active).is_err());
        assert!(writer.finish(&rows, &columns, None, fence).is_err());
        assert!(MatrixReader::open(File::open(&path)?, None, fence).is_err());
    }
    Ok(())
}

#[test]
fn chunk_boundaries_remain_deterministic_across_different_producer_batch_sizes() -> Result<()> {
    let root = tempfile::tempdir()?;
    let rows = (0..25_003).map(|i| format!("g{i}")).collect::<Vec<_>>();
    let cols = vec!["S".into()];
    let plan = MatrixPlan::from_labels(MatrixKind::Expression, &rows, &cols, None)?;
    let values = (0..rows.len()).map(|i| i as f64).collect::<Vec<_>>();
    for (name, batch) in [("a.h5", 17), ("b.h5", 8192)] {
        let path = root.path().join(name);
        let mut writer = MatrixWriter::create(&path, plan, plan.output_bytes, &Fence::never())?;
        for part in values.chunks(batch) {
            writer.push_f64(part, &Fence::never())?;
        }
        writer.finish(&rows, &cols, None, &Fence::never())?;
    }
    assert_eq!(
        std::fs::read(root.path().join("a.h5"))?,
        std::fs::read(root.path().join("b.h5"))?
    );
    let reader = MatrixReader::open(File::open(root.path().join("a.h5"))?, None, &Fence::never())?;
    let error = reader
        .read_cell_window(0, 8192, &Fence::new(&|| Err(Condition::Cancelled.into())))
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    Ok(())
}

#[test]
fn dense_ieee_cells_preserve_undefined_values_and_require_identical_axes() -> Result<()> {
    use std::io::{Seek, SeekFrom, Write};
    let root = tempfile::tempdir()?;
    let path = root.path().join("dense.h5");
    let genes = vec!["a".into(), "b".into()];
    let plan = MatrixPlan::from_labels(MatrixKind::DenseCorrelation, &genes, &genes, None)?;
    let values = [f64::from_bits(0x7ff8_0000_0000_1234), -0.0, 1e-300, 1.0];
    let mut writer = MatrixWriter::create(&path, plan, plan.output_bytes, &Fence::never())?;
    writer.push_f64(&values, &Fence::never())?;
    writer.finish(&genes, &genes, None, &Fence::never())?;
    let reader = MatrixReader::open(File::open(&path)?, None, &Fence::never())?;
    assert_eq!(
        reader
            .read_cell_window(0, 4, &Fence::never())?
            .iter()
            .map(|v| v.to_bits())
            .collect::<Vec<_>>(),
        values.iter().map(|v| v.to_bits()).collect::<Vec<_>>()
    );
    let mut text = Vec::new();
    reader.export(Tables::single(&mut text, b'\t', false), &Fence::never())?;
    assert!(text.starts_with(b"gene_id\ta\tb\na\tNaN\t-0\n"));
    drop(reader);
    let file = hdf5_pure::File::open(&path)?;
    let hdf5_pure::Layout::Contiguous {
        storage: hdf5_pure::ContiguousStorage::Allocated(address),
        ..
    } = file.dataset("columns_bytes")?.layout()?
    else {
        bail!("expected contiguous labels");
    };
    drop(file);
    let mut file = std::fs::OpenOptions::new().write(true).open(&path)?;
    file.seek(SeekFrom::Start(address.get()))?;
    file.write_all(b"z")?;
    drop(file);
    let error = MatrixReader::open(File::open(&path)?, None, &Fence::never())
        .err()
        .unwrap();
    assert_eq!(condition(&error), Some(Condition::InvalidInput));
    Ok(())
}

#[test]
fn many_short_rows_share_fence_work_but_long_labels_still_cancel_in_windows() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("short-rows.h5");
    let rows: Vec<_> = (0..4096).map(|row| format!("g{row}")).collect();
    let columns = vec!["A".into(), "B".into()];
    let plan = MatrixPlan::from_labels(MatrixKind::Expression, &rows, &columns, None)?;
    let probes = AtomicUsize::new(0);
    let probe = || {
        probes.fetch_add(1, Relaxed);
        Ok(())
    };
    let fence = &Fence::with_interval(&probe, Duration::from_secs(3600));
    let mut writer = MatrixWriter::create(&path, plan, plan.output_bytes, fence)?;
    for row in 0..4096 {
        writer.push_f64(&[row as f64, -0.], fence)?;
    }
    writer.finish(&rows, &columns, None, fence)?;
    let reader = MatrixReader::open(File::open(path)?, None, fence)?;
    for row in 0..4096 {
        assert_eq!(reader.row_id(row, fence)?, rows[row as usize]);
        assert_eq!(reader.row_values(row, fence)?, [row as f64, -0.]);
    }
    assert!(
        probes.load(Relaxed) < 256,
        "short rows must not cause thousands of database fence queries: {}",
        probes.load(Relaxed)
    );
    let long_rows = vec!["x".repeat(1024 * 1024)];
    let plan = MatrixPlan::from_labels(MatrixKind::Expression, &long_rows, &columns, None)?;
    let path = root.path().join("long-label.h5");
    let mut writer = MatrixWriter::create(&path, plan, plan.output_bytes, &Fence::never())?;
    writer.push_f64(&[1., 2.], &Fence::never())?;
    writer.finish(&long_rows, &columns, None, &Fence::never())?;
    let reader = MatrixReader::open(File::open(path)?, None, &Fence::never())?;
    let checks = AtomicUsize::new(0);
    let probe = || {
        if checks.fetch_add(1, Relaxed) >= 2 {
            return Err(Condition::Cancelled.with_message("cancelled inside label windows"));
        }
        Ok(())
    };
    let error = reader
        .row_id(0, &Fence::with_interval(&probe, Duration::ZERO))
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    Ok(())
}

#[test]
fn finish_rechecks_even_with_a_fresh_successful_probe() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("cancelled.h5");
    let axes = vec!["A".to_owned()];
    let plan = MatrixPlan::from_labels(MatrixKind::Counts, &axes, &axes, None)?;
    let cancelled = AtomicBool::new(false);
    let probe = || {
        if cancelled.load(Relaxed) {
            return Err(Condition::Cancelled.with_message("matrix lease cancelled"));
        }
        Ok(())
    };
    let fence = &Fence::with_interval(&probe, Duration::from_secs(3600));
    let mut writer = MatrixWriter::create(&path, plan, plan.output_bytes, fence)?;
    writer.push_u32(&[1], fence)?;
    cancelled.store(true, Relaxed);
    let error = writer.finish(&axes, &axes, None, fence).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    Ok(())
}
