//! Enforce decoded record/ID/dimension promises before CSV can grow allocations.
use super::Shape;
use csv_core::{ReadFieldResult, Reader, ReaderBuilder};
use std::io::{self, Read};

pub(crate) struct BoundedMatrixReader<R> {
    inner: R,
    parser: Reader,
    shape: Shape,
    records: usize,
    fields: usize,
    record_bytes: u128,
    id_bytes: u128,
    total_ids: u128,
    label: &'static str,
    header_only: bool,
    prefix: [u8; 4],
    prefix_bytes: usize,
    started: bool,
}
impl<R> BoundedMatrixReader<R> {
    pub(crate) fn new(inner: R, shape: Shape) -> Self {
        Self {
            inner,
            shape,
            parser: ReaderBuilder::new().delimiter(b'\t').build(),
            records: 0,
            fields: 0,
            record_bytes: 0,
            id_bytes: 0,
            total_ids: 0,
            label: "module matrix",
            header_only: false,
            prefix: [0; 4],
            prefix_bytes: 0,
            started: false,
        }
    }
    pub(crate) fn for_numerical_matrix(inner: R, shape: Shape) -> Self {
        let mut reader = Self::new(inner, shape);
        reader.label = "numerical matrix";
        reader
    }
    pub(crate) fn for_table(inner: R, shape: Shape) -> Self {
        let mut reader = Self::new(inner, shape);
        reader.label = "correlation annotation input";
        reader
    }
    pub(crate) fn for_selection(inner: R, shape: Shape) -> Self {
        let mut reader = Self::new(inner, shape);
        reader.label = "gene selection input";
        reader
    }
    pub(crate) fn for_model_metadata(inner: R, shape: Shape) -> Self {
        let mut reader = Self::new(inner, shape);
        reader.label = "correlation model metadata";
        reader
    }
    pub(crate) fn for_model_header(inner: R, shape: Shape) -> Self {
        let mut reader = Self::new(inner, shape);
        reader.label = "correlation model header";
        reader.header_only = true;
        reader
    }
    pub(crate) fn into_inner(self) -> R {
        self.inner
    }
    fn inspect(&mut self, mut buffer: &[u8]) -> io::Result<()> {
        let eof = buffer.is_empty();
        if !self.started {
            let count = buffer.len().min(4 - self.prefix_bytes);
            self.prefix[self.prefix_bytes..self.prefix_bytes + count]
                .copy_from_slice(&buffer[..count]);
            self.prefix_bytes += count;
            buffer = &buffer[count..];
            if self.prefix_bytes < 4 && count != 0 {
                return Ok(());
            }
            self.started = true;
            let prefix = self.prefix;
            self.inspect_parsed(&prefix[..self.prefix_bytes])?;
        }
        if !buffer.is_empty() || eof {
            self.inspect_parsed(buffer)?;
        }
        Ok(())
    }
    fn inspect_parsed(&mut self, buffer: &[u8]) -> io::Result<()> {
        if self.header_only && self.records > 0 {
            return Ok(());
        }
        let mut offset = 0;
        let mut output = [0_u8; 8192];
        loop {
            let (result, consumed, written) =
                self.parser.read_field(&buffer[offset..], &mut output);
            offset += consumed;
            self.record_bytes += written as u128;
            if self.records != 0 && self.fields == 0 {
                self.id_bytes += written as u128;
                self.total_ids += written as u128;
            }
            let record_limit = if self.records == 0 {
                self.shape.header_bytes
            } else {
                self.shape.max_record_bytes
            };
            if self.record_bytes > record_limit
                || self.id_bytes > self.shape.max_id as u128
                || self.total_ids > self.shape.id_bytes
            {
                return Err(io::Error::other(format!(
                    "{} record exceeded its admitted shape",
                    self.label
                )));
            }
            match result {
                ReadFieldResult::Field { record_end } => {
                    self.fields += 1;
                    if self.fields > self.shape.samples + 1 {
                        return Err(io::Error::other(format!(
                            "{} columns exceeded its admitted shape",
                            self.label
                        )));
                    }
                    if record_end {
                        self.records += 1;
                        if self.records > self.shape.genes + 1 {
                            return Err(io::Error::other(format!(
                                "{} rows exceeded its admitted shape",
                                self.label
                            )));
                        }
                        self.fields = 0;
                        self.record_bytes = 0;
                        self.id_bytes = 0;
                        if self.header_only {
                            return Ok(());
                        }
                    }
                }
                ReadFieldResult::End => break,
                ReadFieldResult::InputEmpty | ReadFieldResult::OutputFull => {}
            }
            if !buffer.is_empty() && offset == buffer.len() {
                break;
            }
        }
        Ok(())
    }
}
impl<R: Read> Read for BoundedMatrixReader<R> {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        if buffer.is_empty() {
            return Ok(0);
        }
        let mut count = self.inner.read(buffer)?;
        // csv-core needs the complete BOM plus one data byte to avoid treating
        // a BOM-only chunk as EOF. Allocating CSV readers request >= 4 bytes.
        while count > 0 && !self.started && buffer.len() >= 4 && count < 4 {
            let extra = self.inner.read(&mut buffer[count..4])?;
            if extra == 0 {
                break;
            }
            count += extra;
        }
        self.inspect(&buffer[..count])?;
        Ok(count)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::corr::limits::inspect_shape_reader;
    #[test]
    fn allocating_csv_reads_keep_complete_and_repeated_boms_with_short_sources()
    -> anyhow::Result<()> {
        struct Short<R>(R);
        impl<R: Read> Read for Short<R> {
            fn read(&mut self, bytes: &mut [u8]) -> io::Result<usize> {
                let length = bytes.len().min(1);
                self.0.read(&mut bytes[..length])
            }
        }
        for prefix in ["", "\u{feff}", "\u{feff}\u{feff}"] {
            let text = format!("{prefix}gene\tS1\tS2\nG1\t1\t2\nG2\t3\t4");
            let shape = inspect_shape_reader(text.as_bytes(), &|| Ok(()))?;
            let mut reader = csv::ReaderBuilder::new()
                .delimiter(b'\t')
                .from_reader(BoundedMatrixReader::new(Short(text.as_bytes()), shape));
            let expected = if prefix == "\u{feff}\u{feff}" {
                "\u{feff}gene"
            } else {
                "gene"
            };
            assert_eq!(reader.headers()?.get(0), Some(expected));
            assert_eq!(reader.records().collect::<Result<Vec<_>, _>>()?.len(), 2);
        }
        Ok(())
    }
    #[test]
    fn admitted_shapes_stop_record_and_identifier_growth_before_delivery() -> anyhow::Result<()> {
        let original = b"gene\tS1\tS2\nG1\t1\t2\nG2\t3\t4\n";
        let shape = inspect_shape_reader(original.as_slice(), &|| Ok(()))?;
        let mut text = Vec::new();
        BoundedMatrixReader::new(original.as_slice(), shape).read_to_end(&mut text)?;
        assert_eq!(text, original);
        let quoted = format!(
            "\u{feff}gene\t\"S\t1\"\tS2\r\n\"{}\"\t1\t2\r\nG2\t3\t4",
            "a\"\"b\t\n".repeat(40_000)
        );
        let quoted_shape = inspect_shape_reader(quoted.as_bytes(), &|| Ok(()))?;
        let mut text = Vec::new();
        BoundedMatrixReader::new(quoted.as_bytes(), quoted_shape).read_to_end(&mut text)?;
        assert_eq!(text, quoted.as_bytes());
        for input in [
            "gene\tS1\tS2\nlonggene\t1\t2\nG2\t3\t4\n",
            "gene\tS1\tS2\nG1\t111111111111\t2\nG2\t3\t4\n",
            "gene\tS1\tS2\nG1\t1\t2\nG2\t3\t4\nG3\t1\t2\n",
            "gene\tS1\tS2\nG1\t1\t2\t3\nG2\t3\t4\n",
        ] {
            let mut delivered = Vec::new();
            assert!(
                BoundedMatrixReader::new(input.as_bytes(), shape)
                    .read_to_end(&mut delivered)
                    .is_err()
            );
            assert!(delivered.is_empty());
        }
        Ok(())
    }
}
