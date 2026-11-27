//! Inspect or enforce decoded TSV dimensions using fixed buffers.
use anyhow::{Context, Result, bail};
use csv_core::{ReadRecordResult, ReaderBuilder};
use rnaa_storage::{Fence, ManifestArtifact, error::Condition};
use std::{io::Read, path::Path};

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq, serde::Serialize)]
pub(crate) struct Shape {
    pub genes: usize,
    pub samples: usize,
    pub max_id: usize,
    pub id_bytes: u128,
    pub header_bytes: u128,
    pub max_record_bytes: u128,
}

/// Incrementally inspect hashed chunks without retaining a decoded field.
pub(crate) struct ShapeInspector {
    parser: csv_core::Reader,
    shape: Shape,
    header_fields: Option<usize>,
    fields: usize,
    record_bytes: u128,
    id_bytes: u128,
    limits: Option<(Shape, &'static str)>,
    header_only: bool,
    pub(super) done: bool,
    prefix: [u8; 4],
    prefix_bytes: usize,
    pub(super) started: bool,
}
impl ShapeInspector {
    pub(crate) fn table() -> Self {
        Self::new(false)
    }
    pub(crate) fn header() -> Self {
        Self::new(true)
    }
    pub(super) fn bounded(shape: Shape, label: &'static str, header_only: bool) -> Self {
        let mut inspector = Self::new(header_only);
        inspector.limits = Some((shape, label));
        inspector
    }
    pub(super) fn selected_row(shape: Shape) -> Self {
        let mut inspector = Self::bounded(shape, "selected matrix", true);
        inspector.header_fields = Some(shape.samples + 1);
        inspector.started = true;
        // This is a data row, so a leading BOM belongs to the ID.
        inspector
            .parser
            .read_record(b"\n", &mut [0; 1], &mut [0; 1]);
        inspector
    }
    fn new(header_only: bool) -> Self {
        Self {
            parser: ReaderBuilder::new().delimiter(b'\t').build(),
            shape: Shape::default(),
            header_fields: None,
            fields: 0,
            record_bytes: 0,
            id_bytes: 0,
            limits: None,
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
    pub(super) fn push_parsed(&mut self, buffer: &[u8]) -> Result<usize> {
        if self.done {
            return Ok(0);
        }
        let mut offset = 0;
        let mut output = [0_u8; 8192];
        let mut ends = [0_usize; 128];
        loop {
            let (result, consumed, written, fields) =
                self.parser
                    .read_record(&buffer[offset..], &mut output, &mut ends);
            offset += consumed;
            self.record_bytes = self
                .record_bytes
                .checked_add(written as u128)
                .context("TSV record size overflow")?;
            if self.fields == 0 && self.header_fields.is_some() {
                // Field ends are relative to the whole record. Before the first
                // delimiter, every decoded byte belongs to the identifier.
                self.id_bytes = if fields == 0 {
                    self.record_bytes
                } else {
                    ends[0] as u128
                };
            }
            self.fields = self
                .fields
                .checked_add(fields)
                .context("TSV column count overflow")?;
            if let Some((limits, label)) = self.limits {
                self.check_bounds(limits, label, result == ReadRecordResult::Record)?;
            }
            match result {
                ReadRecordResult::Record => {
                    self.finish_record()?;
                    if self.header_only {
                        self.done = true;
                        return Ok(offset);
                    }
                }
                ReadRecordResult::End => {
                    self.done = true;
                    return Ok(offset);
                }
                ReadRecordResult::InputEmpty
                | ReadRecordResult::OutputFull
                | ReadRecordResult::OutputEndsFull => {}
            }
            if !buffer.is_empty() && offset == buffer.len() {
                return Ok(offset);
            }
        }
    }

    fn check_bounds(&self, limits: Shape, label: &str, complete: bool) -> Result<()> {
        let error = |part| {
            Condition::InputChanged
                .with_message(format!("{label} {part} exceeded its admitted shape"))
        };
        let data_row = self.header_fields.is_some();
        let record_limit = if data_row {
            limits.max_record_bytes
        } else {
            limits.header_bytes
        };
        if self.record_bytes > record_limit
            || self.id_bytes > limits.max_id as u128
            || self.id_bytes > limits.id_bytes - self.shape.id_bytes
        {
            return Err(error("record"));
        }
        if self.fields.saturating_sub(1) > limits.samples {
            return Err(error("columns"));
        }
        if complete && data_row && self.header_only && self.fields != limits.samples + 1 {
            return Err(Condition::InputChanged
                .with_message("selected matrix columns changed after admission"));
        }
        if complete && data_row && self.shape.genes >= limits.genes {
            return Err(error("rows"));
        }
        Ok(())
    }

    fn finish_record(&mut self) -> Result<()> {
        if let Some(expected) = self.header_fields {
            if self.limits.is_none() && self.fields != expected {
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
            self.shape.max_id = self.shape.max_id.max(self.id_bytes.try_into()?);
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
        self.shape.max_record_bytes = self.shape.max_record_bytes.max(self.record_bytes);
        self.fields = 0;
        self.record_bytes = 0;
        self.id_bytes = 0;
        Ok(())
    }

    pub(super) fn finish_input(&mut self) -> Result<()> {
        if !self.started {
            self.started = true;
            let prefix = self.prefix;
            self.push_parsed(&prefix[..self.prefix_bytes])?;
        }
        self.push_parsed(&[]).map(|_| ())
    }

    pub(crate) fn finish(mut self) -> Result<Shape> {
        self.finish_input()?;
        Ok(self.shape)
    }

    pub(crate) fn read_shape(mut self, mut input: impl Read, fence: &Fence<'_>) -> Result<Shape> {
        let mut buffer = [0_u8; 64 * 1024];
        while !self.done {
            fence.poll()?;
            let count = input.read(&mut buffer)?;
            if count == 0 {
                break;
            }
            self.push(&buffer[..count])?;
        }
        fence.poll()?;
        self.finish()
    }
}

/// Rows and columns may describe nonnumerical tables, including header-only ones.
pub(crate) fn capture_table_shape(
    kind: &str,
    path: &Path,
    expected_bytes: Option<u64>,
    fence: &Fence<'_>,
) -> Result<(ManifestArtifact, Shape)> {
    ManifestArtifact::snapshot_parsed_checked(kind, path, expected_bytes, fence, |reader| {
        inspect_table_shape_reader(reader, fence)
    })
}

pub(crate) fn inspect_table_shape_reader(input: impl Read, fence: &Fence<'_>) -> Result<Shape> {
    ShapeInspector::table().read_shape(input, fence)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rnaa_storage::error::{Condition, condition};
    use std::{
        sync::atomic::{AtomicUsize, Ordering},
        time::Duration,
    };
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
        let checks = AtomicUsize::new(0);
        let probe = || {
            checks.fetch_add(1, Ordering::Relaxed);
            Ok(())
        };
        let fence = Fence::with_interval(&probe, Duration::ZERO);
        let shape = inspect_table_shape_reader(input.as_bytes(), &fence)?;
        let checks = checks.load(Ordering::Relaxed);
        assert_eq!((shape.genes, shape.samples), (256, 512));
        assert!(
            checks < 16,
            "polled {} times for {} bytes",
            checks,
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
            format!(
                "gene{}\nG1{}\t\"{}\"\nG2{}",
                "\tS".repeat(129),
                "\t1".repeat(128),
                "A\n".repeat(8_192),
                "\t2".repeat(129),
            ),
            "\n\ngene\tS1\tS2\rG1\t1\t2\r\rG2\t3\t4\r".to_owned(),
        ] {
            let actual = inspect_table_shape_reader(text.as_bytes(), &Fence::never())?;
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
        struct ObservedRead<'a> {
            input: &'a [u8],
            bytes: &'a AtomicUsize,
        }
        impl Read for ObservedRead<'_> {
            fn read(&mut self, buffer: &mut [u8]) -> std::io::Result<usize> {
                let count = self.input.read(buffer)?;
                self.bytes.fetch_add(count, Ordering::Relaxed);
                Ok(count)
            }
        }
        let input = format!(
            "gene\tS1\tS2\n{}\t1\t2\nG2\t3\t4\n",
            "X".repeat(1024 * 1024)
        );
        let bytes = AtomicUsize::new(0);
        let probe = || {
            if bytes.load(Ordering::Relaxed) != 0 {
                return Err(Condition::Cancelled.with_message("cancelled within field"));
            }
            Ok(())
        };
        let fence = Fence::with_interval(&probe, Duration::ZERO);
        let reader = ObservedRead {
            input: input.as_bytes(),
            bytes: &bytes,
        };
        let error = inspect_table_shape_reader(reader, &fence).unwrap_err();
        assert_eq!(condition(&error), Some(Condition::Cancelled));
        assert!((1..=64 * 1024).contains(&bytes.load(Ordering::Relaxed)));
    }
}
