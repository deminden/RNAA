//! Count decoded TSV dimensions without retaining a field, record or identifier.
use anyhow::{Context, Result, bail};
use csv_core::{ReadFieldResult, ReaderBuilder};
use std::{fs::File, io::Read, path::Path};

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

/// Incrementally inspect hashed chunks without retaining a decoded field.
pub(crate) struct ShapeInspector {
    parser: csv_core::Reader,
    shape: Shape,
    header_fields: Option<usize>,
    fields: usize,
    field_bytes: u128,
    record_bytes: u128,
    id_bytes: u128,
    header_only: bool,
    done: bool,
    prefix: [u8; 4],
    prefix_bytes: usize,
    started: bool,
}
impl ShapeInspector {
    pub(crate) fn table() -> Self {
        Self::new(false)
    }
    pub(crate) fn header() -> Self {
        Self::new(true)
    }
    fn new(header_only: bool) -> Self {
        Self {
            parser: ReaderBuilder::new().delimiter(b'\t').build(),
            shape: Shape {
                genes: 0,
                samples: 0,
                max_id: 0,
                id_bytes: 0,
                header_bytes: 0,
                max_record_bytes: 0,
            },
            header_fields: None,
            fields: 0,
            field_bytes: 0,
            record_bytes: 0,
            id_bytes: 0,
            header_only,
            done: false,
            prefix: [0; 4],
            prefix_bytes: 0,
            started: false,
        }
    }
    pub(crate) fn push(&mut self, mut buffer: &[u8]) -> Result<()> {
        if !self.started {
            let count = buffer.len().min(4 - self.prefix_bytes);
            self.prefix[self.prefix_bytes..self.prefix_bytes + count]
                .copy_from_slice(&buffer[..count]);
            self.prefix_bytes += count;
            buffer = &buffer[count..];
            if self.prefix_bytes < 4 {
                return Ok(());
            }
            self.started = true;
            let prefix = self.prefix;
            self.push_parsed(&prefix)?;
        }
        if !buffer.is_empty() {
            self.push_parsed(buffer)?;
        }
        Ok(())
    }
    fn push_parsed(&mut self, buffer: &[u8]) -> Result<()> {
        if self.done {
            return Ok(());
        }
        let mut offset = 0;
        let mut output = [0_u8; 8192];
        loop {
            let (result, consumed, written) =
                self.parser.read_field(&buffer[offset..], &mut output);
            offset += consumed;
            self.field_bytes = self
                .field_bytes
                .checked_add(written as u128)
                .context("TSV field size overflow")?;
            self.record_bytes = self
                .record_bytes
                .checked_add(written as u128)
                .context("TSV record size overflow")?;
            match result {
                ReadFieldResult::Field { record_end } => {
                    if self.fields == 0 {
                        self.id_bytes = self.field_bytes;
                    }
                    self.field_bytes = 0;
                    self.fields = self
                        .fields
                        .checked_add(1)
                        .context("TSV column count overflow")?;
                    if record_end {
                        if let Some(expected) = self.header_fields {
                            if self.fields != expected {
                                bail!(
                                    "TSV row has {} fields but header has {expected}",
                                    self.fields
                                );
                            }
                            self.shape.genes = self
                                .shape
                                .genes
                                .checked_add(1)
                                .context("TSV row count overflow")?;
                            self.shape.max_id = self
                                .shape
                                .max_id
                                .max(self.id_bytes.try_into().context("TSV ID size overflow")?);
                            self.shape.id_bytes = self
                                .shape
                                .id_bytes
                                .checked_add(self.id_bytes)
                                .context("TSV ID total overflow")?;
                        } else {
                            self.header_fields = Some(self.fields);
                            self.shape.samples = self.fields.saturating_sub(1);
                            self.shape.header_bytes = self.record_bytes;
                        }
                        self.shape.max_record_bytes =
                            self.shape.max_record_bytes.max(self.record_bytes);
                        self.fields = 0;
                        self.record_bytes = 0;
                        if self.header_only {
                            self.done = true;
                            return Ok(());
                        }
                    }
                }
                ReadFieldResult::End => {
                    self.done = true;
                    return Ok(());
                }
                ReadFieldResult::InputEmpty | ReadFieldResult::OutputFull => {}
            }
            if !buffer.is_empty() && offset == buffer.len() {
                return Ok(());
            }
        }
    }
    pub(crate) fn finish(mut self) -> Result<Shape> {
        if !self.started {
            self.started = true;
            let prefix = self.prefix;
            self.push_parsed(&prefix[..self.prefix_bytes])?;
        }
        self.push_parsed(&[])?;
        Ok(self.shape)
    }
}

/// Rows and columns may describe nonnumerical tables, including header-only ones.
pub(crate) fn inspect_table_shape_reader(
    mut input: impl Read,
    check: &impl Fn() -> Result<()>,
) -> Result<Shape> {
    let mut inspector = ShapeInspector::table();
    let mut buffer = [0_u8; 64 * 1024];
    loop {
        check()?;
        let count = input.read(&mut buffer)?;
        if count == 0 {
            break;
        }
        inspector.push(&buffer[..count])?;
    }
    check()?;
    inspector.finish()
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn incremental_inspection_matches_csv_across_single_byte_and_quoted_boundaries() -> Result<()> {
        let text = format!(
            "\u{feff}gene\t\"S\t1\"\tS2\r\n\"G\n1\"\t1\t2\r\n\"{}\"\t3\t4",
            "α\"\"\t\n".repeat(4000)
        );
        let mut csv = csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .from_reader(text.as_bytes());
        let header = csv.headers()?.clone();
        let records = csv.records().collect::<std::result::Result<Vec<_>, _>>()?;
        for chunk_bytes in [1, 2, 3, 7, 8192, 64 * 1024] {
            let mut table = ShapeInspector::table();
            let mut first = ShapeInspector::header();
            for chunk in text.as_bytes().chunks(chunk_bytes) {
                table.push(chunk)?;
                first.push(chunk)?;
            }
            let actual = table.finish()?;
            let first = first.finish()?;
            assert_eq!(
                actual.header_bytes,
                header.as_slice().len() as u128,
                "chunk={chunk_bytes}"
            );
            assert_eq!(
                first.header_bytes, actual.header_bytes,
                "chunk={chunk_bytes}"
            );
            assert_eq!(first.samples, header.len() - 1);
            assert_eq!(first.genes, 0);
            assert_eq!(actual.genes, records.len());
            assert_eq!(
                actual.id_bytes,
                records.iter().map(|row| row[0].len() as u128).sum::<u128>()
            );
        }
        Ok(())
    }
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
