//! Count decoded TSV dimensions without retaining a field, record or identifier.
use anyhow::{Context, Result, bail};
use csv_core::{ReadFieldResult, ReaderBuilder};
use std::{
    fs::File,
    io::{BufRead, BufReader, Read},
    path::Path,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Shape {
    pub genes: usize,
    pub samples: usize,
    pub max_id: usize,
    pub id_bytes: u128,
    pub header_bytes: u128,
    pub max_record_bytes: u128,
}

pub(crate) fn inspect_shape(path: &Path) -> Result<Shape> {
    inspect_shape_reader(File::open(path)?, &|| Ok(()))
}

pub(crate) fn inspect_shape_reader(
    input: impl Read,
    check: &impl Fn() -> Result<()>,
) -> Result<Shape> {
    let shape = inspect_table_shape_reader(input, check)?;
    if shape.genes < 2 || shape.samples < 2 {
        bail!("correlation requires at least two genes and two samples");
    }
    Ok(shape)
}

/// Rows and columns may describe nonnumerical tables, including header-only ones.
pub(crate) fn inspect_table_shape_reader(
    input: impl Read,
    check: &impl Fn() -> Result<()>,
) -> Result<Shape> {
    let mut input = BufReader::with_capacity(64 * 1024, input);
    let mut parser = ReaderBuilder::new().delimiter(b'\t').build();
    let mut output = [0_u8; 8192];
    let mut shape = Shape {
        genes: 0,
        samples: 0,
        max_id: 0,
        id_bytes: 0,
        header_bytes: 0,
        max_record_bytes: 0,
    };
    let mut header_fields = None;
    let (mut fields, mut field_bytes, mut record_bytes, mut id_bytes) =
        (0_usize, 0_u128, 0_u128, 0_u128);
    let mut unchecked = 64 * 1024;
    loop {
        if unchecked >= 64 * 1024 {
            check()?;
            unchecked = 0;
        }
        let (result, consumed, written) = parser.read_field(input.fill_buf()?, &mut output);
        input.consume(consumed);
        unchecked += consumed;
        field_bytes = field_bytes
            .checked_add(written as u128)
            .context("TSV field size overflow")?;
        record_bytes = record_bytes
            .checked_add(written as u128)
            .context("TSV record size overflow")?;
        match result {
            ReadFieldResult::Field { record_end } => {
                if fields == 0 {
                    id_bytes = field_bytes;
                }
                field_bytes = 0;
                fields = fields.checked_add(1).context("TSV column count overflow")?;
                if !record_end {
                    continue;
                }
                if let Some(expected) = header_fields {
                    if fields != expected {
                        bail!("TSV row has {fields} fields but header has {expected}");
                    }
                    shape.genes = shape
                        .genes
                        .checked_add(1)
                        .context("TSV row count overflow")?;
                    shape.max_id = shape
                        .max_id
                        .max(id_bytes.try_into().context("TSV ID size overflow")?);
                    shape.id_bytes = shape
                        .id_bytes
                        .checked_add(id_bytes)
                        .context("TSV ID total overflow")?;
                } else {
                    header_fields = Some(fields);
                    shape.samples = fields.saturating_sub(1);
                    shape.header_bytes = record_bytes;
                }
                shape.max_record_bytes = shape.max_record_bytes.max(record_bytes);
                fields = 0;
                record_bytes = 0;
            }
            ReadFieldResult::End => break,
            ReadFieldResult::InputEmpty | ReadFieldResult::OutputFull => {}
        }
    }
    check()?;
    Ok(shape)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn short_fields_do_not_turn_shape_inspection_into_per_cell_polling() -> Result<()> {
        let mut input = format!(
            "gene\t{}\n",
            (0..512)
                .map(|i| format!("S{i}"))
                .collect::<Vec<_>>()
                .join("\t")
        );
        let values = "\t0".repeat(512);
        for gene in 0..256 {
            input.push_str(&format!("G{gene}{values}\n"));
        }
        let checks = std::cell::Cell::new(0);
        let shape = inspect_shape_reader(input.as_bytes(), &|| {
            checks.set(checks.get() + 1);
            Ok(())
        })?;
        assert_eq!((shape.genes, shape.samples), (256, 512));
        assert!(
            checks.get() < 16,
            "polled {} times for {} bytes",
            checks.get(),
            input.len()
        );
        Ok(())
    }
    #[test]
    fn fixed_buffer_scan_matches_csv_records_across_quotes_and_long_fields() -> Result<()> {
        for text in [
            "gene\tS1\tS2\nG1\t1\t2\nG2\t3\t4".to_owned(),
            "\u{feff}gene\t\"S\t1\"\tS2\r\n\"G\n1\"\t1\t2\r\n\"G\"\"2\"\t3\t4\r\n".to_owned(),
            format!(
                "gene\tS1\tS2\n\"{}\"\t1\t2\nG2\t3\t4\n",
                "a\"\"b\t\n".repeat(40_000)
            ),
            "\n\ngene\tS1\tS2\rG1\t1\t2\r\rG2\t3\t4\r".to_owned(),
        ] {
            let actual = inspect_shape_reader(text.as_bytes(), &|| Ok(()))?;
            let mut csv = csv::ReaderBuilder::new()
                .delimiter(b'\t')
                .from_reader(text.as_bytes());
            let header = csv.headers()?.clone();
            let records = csv.records().collect::<std::result::Result<Vec<_>, _>>()?;
            assert_eq!(actual.genes, records.len());
            assert_eq!(actual.samples, header.len() - 1);
            assert_eq!(actual.header_bytes, header.as_slice().len() as u128);
            assert_eq!(
                actual.max_id,
                records.iter().map(|r| r[0].len()).max().unwrap()
            );
            assert_eq!(
                actual.id_bytes,
                records.iter().map(|r| r[0].len() as u128).sum::<u128>()
            );
            assert_eq!(
                actual.max_record_bytes,
                records
                    .iter()
                    .map(|r| r.as_slice().len() as u128)
                    .chain([header.as_slice().len() as u128])
                    .max()
                    .unwrap()
            );
        }
        Ok(())
    }

    #[test]
    fn scan_can_cancel_inside_a_single_large_field() {
        let input = format!(
            "gene\tS1\tS2\n{}\t1\t2\nG2\t3\t4\n",
            "X".repeat(1024 * 1024)
        );
        let checks = std::cell::Cell::new(0);
        let error = inspect_shape_reader(input.as_bytes(), &|| {
            checks.set(checks.get() + 1);
            if checks.get() == 3 {
                bail!("cancelled within field");
            }
            Ok(())
        })
        .unwrap_err();
        assert!(error.to_string().contains("cancelled within field"));
    }
}
