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
        }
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
    pub(crate) fn for_adjustment(inner: R, shape: Shape) -> Self {
        let mut reader = Self::new(inner, shape);
        reader.label = "adjustment input";
        reader
    }
    pub(crate) fn into_inner(self) -> R {
        self.inner
    }
    fn inspect(&mut self, buffer: &[u8]) -> io::Result<()> {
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
        let count = self.inner.read(buffer)?;
        self.inspect(&buffer[..count])?;
        Ok(count)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::corr::limits::inspect_shape_reader;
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
