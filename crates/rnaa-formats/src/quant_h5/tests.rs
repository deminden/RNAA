use super::*;
use std::io::{Seek, SeekFrom};

fn values<'a>(ids: &'a [&'a str]) -> QuantValues<'a> {
    QuantValues {
        ids,
        lengths: &[1000, 2000, 50],
        effective_lengths: &[800.1234567890123, 1800.0, 0.0],
        counts: &[2.5000000000000004, 1e-200, 0.0],
        tpm: &[999999.9999999999, 1e-190, 0.0],
    }
}
fn frozen(bytes: &[u8]) -> Result<File> {
    let mut file = tempfile::tempfile()?;
    file.write_all(bytes)?;
    file.seek(SeekFrom::Start(0))?;
    Ok(file)
}

#[test]
fn deterministic_exact_values_and_text_projection() -> Result<()> {
    let ids = ["ENST1.1", "long_λ_identifier", "zero"];
    let mut first = Vec::new();
    let mut second = Vec::new();
    write(&mut first, values(&ids), &|| Ok(()))?;
    write(&mut second, values(&ids), &|| Ok(()))?;
    assert_eq!(
        first, second,
        "execution time and caller do not affect the payload"
    );
    let reader = QuantReader::from_frozen_file(frozen(&first)?)?;
    assert_eq!(reader.shape().transcripts, 3);
    let mut rows = Vec::new();
    reader.visit(&|| Ok(()), |row| {
        rows.push(row);
        Ok(())
    })?;
    for (i, row) in rows.iter().enumerate() {
        assert_eq!(row.target_id, ids[i]);
        assert_eq!(row.est_counts.to_bits(), values(&ids).counts[i].to_bits());
        assert_eq!(row.tpm.to_bits(), values(&ids).tpm[i].to_bits());
        assert_eq!(
            row.eff_length.to_bits(),
            values(&ids).effective_lengths[i].to_bits()
        );
    }
    let mut output = Vec::new();
    reader.export(&mut output, b'\t', &|| Ok(()))?;
    let projected = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(output.as_slice())
        .deserialize::<QuantRow>()
        .collect::<std::result::Result<Vec<_>, _>>()?;
    assert_eq!(rows, projected);
    assert!(reader.visit(&|| bail!("cancelled"), |_| Ok(())).is_err());
    Ok(())
}

#[test]
fn identifiers_cross_row_windows_without_fixed_width_padding() -> Result<()> {
    let names = (0..2051)
        .map(|i| format!("tx{i}_{}", "z".repeat(if i == 1024 { 60000 } else { 1 })))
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
        &|| Ok(()),
    )?;
    assert!(
        bytes.len() < 300000,
        "one long ID must not pad every transcript"
    );
    let reader = QuantReader::from_frozen_file(frozen(&bytes)?)?;
    let mut index = 0;
    reader.visit(&|| Ok(()), |row| {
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
    file.create_dataset("est_counts").with_f64_data(&[1.0]);
    assert!(QuantReader::from_frozen_file(frozen(&file.finish()?)?).is_err());
    let mut bytes = Vec::new();
    write(&mut bytes, values(&["a", "b", "c"]), &|| Ok(()))?;
    assert!(QuantReader::from_frozen_file(frozen(&bytes[..bytes.len() / 2])?).is_err());
    let mut invalid = values(&["a", "b", "c"]);
    invalid.tpm = &[f64::NAN, 0.0, 0.0];
    assert!(write(Vec::new(), invalid, &|| Ok(())).is_err());
    Ok(())
}

#[test]
fn invalid_offsets_types_and_compressed_layouts_fail_closed() -> Result<()> {
    for invalid in ["offsets", "type", "compressed", "values", "schema", "shape"] {
        let mut file = FileBuilder::new();
        file.create_dataset("rnaa_schema")
            .with_u32_data(&[if invalid == "schema" { 2 } else { 1 }]);
        file.create_dataset("lengths").with_u32_data(&[10, 20]);
        file.create_dataset("ids_offsets")
            .with_u64_data(if invalid == "offsets" {
                &[0, 9, 2]
            } else {
                &[0, 1, 2]
            });
        file.create_dataset("ids_bytes").with_u8_data(b"ab");
        file.create_dataset("eff_lengths")
            .with_f64_data(&[5.0, 10.0]);
        if invalid == "type" {
            file.create_dataset("est_counts").with_f32_data(&[1.0, 2.0]);
        } else if invalid == "compressed" {
            file.create_dataset("est_counts")
                .with_f64_data(&[1.0, 2.0])
                .with_chunks(&[2])
                .with_deflate(hdf5_pure::DeflateLevel::One);
        } else if invalid == "shape" {
            file.create_dataset("est_counts").with_f64_data(&[1.0]);
        } else {
            file.create_dataset("est_counts").with_f64_data(&[1.0, 2.0]);
        }
        file.create_dataset("tpm")
            .with_f64_data(if invalid == "values" {
                &[f64::INFINITY, 1.0]
            } else {
                &[1.0, 1.0]
            });
        let opened = QuantReader::from_frozen_file(frozen(&file.finish()?)?);
        if matches!(invalid, "type" | "compressed" | "schema" | "shape") {
            assert!(
                opened.is_err(),
                "{invalid} must fail before allocating values"
            );
        } else {
            assert!(opened?.visit(&|| Ok(()), |_| Ok(())).is_err(), "{invalid}");
        }
    }
    Ok(())
}
