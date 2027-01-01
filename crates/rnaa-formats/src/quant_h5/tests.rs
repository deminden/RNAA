use super::*;
use crate::hdf_source::fixture_file as frozen;
use rnaa_runtime::error::{Condition, condition};

fn values<'a>(ids: &'a [&'a str]) -> QuantValues<'a> {
    QuantValues {
        ids,
        lengths: &[1000, 2000, 50],
        effective_lengths: &[800.1234567890123, 1800.0, 0.0],
        counts: &[2.5000000000000004, 1e-200, 0.0],
        tpm: &[999999.9999999999, 1e-190, 0.0],
    }
}

#[test]
fn deterministic_exact_values_and_text_projection() -> Result<()> {
    let ids = ["ENST1.1", "long_λ_identifier", "zero"];
    let mut first = Vec::new();
    let mut second = Vec::new();
    write(&mut first, values(&ids), &Fence::never())?;
    write(&mut second, values(&ids), &Fence::never())?;
    assert_eq!(
        first, second,
        "execution time and caller do not affect the payload"
    );
    let reader = QuantReader::open(frozen(&first)?, None, &Fence::never())?;
    assert_eq!(reader.shape().transcripts, 3);
    let columns = values(&ids);
    let row_bits = |row: QuantRow<'_>| {
        (
            row.target_id.to_owned(),
            [row.length, row.eff_length, row.est_counts, row.tpm].map(f64::to_bits),
        )
    };
    let mut rows = Vec::new();
    reader.visit(&Fence::never(), |row| {
        rows.push(row_bits(row));
        Ok(())
    })?;
    for (i, (id, bits)) in rows.iter().enumerate() {
        assert_eq!(id, ids[i]);
        assert_eq!(
            *bits,
            [
                f64::from(columns.lengths[i]),
                columns.effective_lengths[i],
                columns.counts[i],
                columns.tpm[i],
            ]
            .map(f64::to_bits)
        );
    }
    let mut output = Vec::new();
    reader.export(&mut output, b'\t', &Fence::never())?;
    let mut projected = Vec::new();
    visit_tsv(output.as_slice(), &Fence::never(), |row| {
        projected.push(row_bits(row));
        Ok(())
    })?;
    assert_eq!(rows, projected);
    assert!(
        reader
            .visit(&Fence::new(&|| bail!("cancelled")), |_| Ok(()))
            .is_err()
    );
    Ok(())
}

#[test]
fn verified_reader_rejects_changes_at_the_handoff_and_after_the_last_row() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("quant.h5");
    let fence = &Fence::never();
    let ids = ["a", "b", "c"];
    write(File::create(&path)?, values(&ids), fence)?;
    let file = File::open(&path)?;
    let observed = file.metadata()?;

    let mut updated = values(&ids);
    updated.counts = &[3.0, 0.0, 0.0];
    write(File::create(&path)?, updated, fence)?;
    File::open(&path)?.set_modified(std::time::UNIX_EPOCH)?;
    assert_eq!(observed.len(), file.metadata()?.len());
    let error = QuantReader::open(file, Some(&observed), fence)
        .err()
        .unwrap();
    assert_eq!(condition(&error), Some(Condition::InputChanged));

    let reader = QuantReader::open(File::open(&path)?, None, fence)?;
    let mut rows = 0;
    let error = reader
        .visit(fence, |row| {
            rows += 1;
            if rows == 1 {
                assert_eq!(row.est_counts, 3.0);
            }
            if rows == ids.len() {
                File::open(&path)?
                    .set_modified(std::time::UNIX_EPOCH + std::time::Duration::from_secs(1))?;
            }
            Ok(())
        })
        .unwrap_err();
    assert_eq!(rows, ids.len());
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    let error = reader
        .visit(fence, |_| panic!("changed HDF5 delivered a row"))
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    Ok(())
}

#[test]
fn identifiers_cross_row_windows_without_fixed_width_padding() -> Result<()> {
    let names = (0..2051)
        .map(|i| {
            let suffix_bytes = if (1024..1042).contains(&i) { 60_000 } else { 1 };
            format!("tx{i}_{}", "z".repeat(suffix_bytes))
        })
        .collect::<Vec<_>>();
    let ids = names.iter().map(String::as_str).collect::<Vec<_>>();
    let mut bytes = Vec::new();
    write(
        &mut bytes,
        QuantValues {
            ids: &ids,
            lengths: &vec![100; ids.len()],
            effective_lengths: &vec![75.0; ids.len()],
            counts: &vec![0.5; ids.len()],
            tpm: &vec![1.0; ids.len()],
        },
        &Fence::never(),
    )?;
    assert!(
        bytes.len() < 1_300_000,
        "long IDs must not pad every transcript"
    );
    let reader = QuantReader::open(frozen(&bytes)?, None, &Fence::never())?;
    let mut index = 0;
    reader.visit(&Fence::never(), |row| {
        assert_eq!(row.target_id, names[index]);
        index += 1;
        Ok(())
    })?;
    assert_eq!(index, ids.len());
    Ok(())
}

#[test]
fn historical_schema_and_malformed_shapes_are_rejected() -> Result<()> {
    let mut file = FileBuilder::new();
    file.create_dataset("est_counts").with_data::<f64>(&[1.0]);
    assert!(QuantReader::open(frozen(&file.finish()?)?, None, &Fence::never()).is_err());
    let mut bytes = Vec::new();
    write(&mut bytes, values(&["a", "b", "c"]), &Fence::never())?;
    assert!(QuantReader::open(frozen(&bytes[..bytes.len() / 2])?, None, &Fence::never()).is_err());
    let mut invalid = values(&["a", "b", "c"]);
    invalid.tpm = &[f64::NAN, 0.0, 0.0];
    assert!(write(Vec::new(), invalid, &Fence::never()).is_err());
    Ok(())
}

#[test]
fn both_schemas_of_identifiers_are_read_in_any_window() -> Result<()> {
    // More text than one compressed part holds.
    let names: Vec<_> = (0..9000)
        .map(|n| format!("{n}|{}", "x".repeat(n % 97)))
        .collect();
    let ids: Vec<_> = names.iter().map(String::as_str).collect();
    let ones = vec![1.0; ids.len()];
    let mut new = Vec::new();
    write(
        &mut new,
        QuantValues {
            ids: &ids,
            lengths: &vec![100; ids.len()],
            effective_lengths: &ones,
            counts: &ones,
            tpm: &ones,
        },
        &Fence::never(),
    )?;
    let mut old = FileBuilder::new();
    old.create_dataset("rnaa_schema").with_data::<u32>(&[1]);
    let packing = crate::hdf_output::Packing::None;
    let labels = ids.iter().copied().map(Ok);
    crate::hdf_output::add_strings(&mut old, "ids", packing, labels, &Fence::never())?;
    old.create_dataset("lengths")
        .with_data::<u32>(&vec![100; ids.len()]);
    for name in ["eff_lengths", "est_counts", "tpm"] {
        old.create_dataset(name).with_data::<f64>(&ones);
    }
    let old = old.finish()?;
    let text = names.concat().len();
    assert!(
        new.len() + text * 3 / 4 < old.len(),
        "{} {}",
        new.len(),
        old.len()
    );
    for bytes in [new, old] {
        let reader = QuantReader::open(frozen(&bytes)?, None, &Fence::never())?;
        assert_eq!(reader.shape().identifier_bytes, text as u64);
        let mut read = Vec::new();
        reader.visit(&Fence::never(), |row| {
            read.push(row.target_id.to_owned());
            Ok(())
        })?;
        assert_eq!(read, names);
    }
    Ok(())
}

#[test]
fn invalid_offsets_types_and_compressed_layouts_fail_closed() -> Result<()> {
    for invalid in ["offsets", "type", "compressed", "values", "schema", "shape"] {
        let mut file = FileBuilder::new();
        file.create_dataset("rnaa_schema")
            .with_data::<u32>(&[if invalid == "schema" { 3 } else { 1 }]);
        file.create_dataset("lengths").with_data::<u32>(&[10, 20]);
        file.create_dataset("ids_offsets")
            .with_data::<u64>(if invalid == "offsets" {
                &[0, 9, 2]
            } else {
                &[0, 1, 2]
            });
        file.create_dataset("ids_bytes").with_data::<u8>(b"ab");
        file.create_dataset("eff_lengths")
            .with_data::<f64>(&[5.0, 10.0]);
        let counts = file.create_dataset("est_counts");
        if invalid == "type" {
            counts.with_data::<f32>(&[1.0, 2.0]);
        } else {
            let values = [1.0, 2.0];
            counts.with_data::<f64>(&values[..if invalid == "shape" { 1 } else { 2 }]);
            if invalid == "compressed" {
                counts
                    .with_chunks(&[2])
                    .with_deflate(hdf5_pure::DeflateLevel::One);
            }
        }
        file.create_dataset("tpm")
            .with_data::<f64>(if invalid == "values" {
                &[f64::INFINITY, 1.0]
            } else {
                &[1.0, 1.0]
            });
        let opened = QuantReader::open(frozen(&file.finish()?)?, None, &Fence::never());
        if matches!(invalid, "type" | "compressed" | "schema" | "shape") {
            assert!(
                opened.is_err(),
                "{invalid} must fail before allocating values"
            );
        } else {
            assert!(
                opened?.visit(&Fence::never(), |_| Ok(())).is_err(),
                "{invalid}"
            );
        }
    }
    Ok(())
}
