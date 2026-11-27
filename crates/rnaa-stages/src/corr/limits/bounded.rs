//! Enforce decoded record/ID/dimension promises before CSV can grow allocations.
use super::{Shape, ShapeInspector};
use rnaa_storage::{Fence, error::io_error};
use std::io::{self, Read};

pub(crate) struct BoundedMatrixReader<R> {
    inner: R,
    inspector: ShapeInspector,
}

pub(crate) struct SelectedRecord<'a, R> {
    inner: R,
    inspector: ShapeInspector,
    fence: &'a Fence<'a>,
}
impl<'a, R> SelectedRecord<'a, R> {
    pub(crate) fn new(inner: R, shape: Shape, fence: &'a Fence<'a>) -> Self {
        Self {
            inner,
            inspector: ShapeInspector::selected_row(shape),
            fence,
        }
    }
}
impl<R: Read> Read for SelectedRecord<'_, R> {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        if buffer.is_empty() || self.inspector.done {
            return Ok(0);
        }
        self.fence
            .poll()
            .map_err(|error| io_error(io::ErrorKind::Other, error))?;
        let limit = buffer.len().min(64 * 1024);
        let bytes = self.inner.read(&mut buffer[..limit])?;
        self.inspector
            .push_parsed(&buffer[..bytes])
            .map_err(|error| io_error(io::ErrorKind::InvalidData, error))
    }
}
impl<R> BoundedMatrixReader<R> {
    pub(crate) fn new(inner: R, shape: Shape, label: &'static str) -> Self {
        Self {
            inner,
            inspector: ShapeInspector::bounded(shape, label, false),
        }
    }
    pub(crate) fn for_model_header(inner: R, shape: Shape) -> Self {
        Self {
            inner,
            inspector: ShapeInspector::bounded(shape, "correlation model header", true),
        }
    }
    pub(crate) fn into_inner(self) -> R {
        self.inner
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
        while count > 0 && !self.inspector.started && buffer.len() >= 4 && count < 4 {
            let extra = self.inner.read(&mut buffer[count..4])?;
            if extra == 0 {
                break;
            }
            count += extra;
        }
        if count == 0 {
            self.inspector.finish_input()
        } else {
            self.inspector.push(&buffer[..count])
        }
        .map_err(|error| io_error(io::ErrorKind::InvalidData, error))?;
        Ok(count)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::corr::limits::inspect_table_shape_reader;
    use rnaa_storage::Fence;
    use rnaa_storage::error::{Condition, condition};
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
            let shape = inspect_table_shape_reader(text.as_bytes(), &Fence::never())?;
            let mut reader =
                csv::ReaderBuilder::new()
                    .delimiter(b'\t')
                    .from_reader(BoundedMatrixReader::new(
                        Short(text.as_bytes()),
                        shape,
                        "test matrix",
                    ));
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
        let shape = inspect_table_shape_reader(original.as_slice(), &Fence::never())?;
        let mut text = Vec::new();
        BoundedMatrixReader::new(original.as_slice(), shape, "test matrix")
            .read_to_end(&mut text)?;
        assert_eq!(text, original);
        let quoted = format!(
            "\u{feff}gene\t\"S\t1\"\tS2\r\n\"{}\"\t1\t2\r\nG2\t3\t4",
            "a\"\"b\t\n".repeat(40_000)
        );
        let quoted_shape = inspect_table_shape_reader(quoted.as_bytes(), &Fence::never())?;
        let mut text = Vec::new();
        BoundedMatrixReader::new(quoted.as_bytes(), quoted_shape, "test matrix")
            .read_to_end(&mut text)?;
        assert_eq!(text, quoted.as_bytes());
        for input in [
            "gene\tS1\tS2\nlonggene\t1\t2\nG2\t3\t4\n",
            "gene\tS1\tS2\nG1\t111111111111\t2\nG2\t3\t4\n",
            "gene\tS1\tS2\nG1\t1\t2\nG2\t3\t4\nG3\t1\t2\n",
            "gene\tS1\tS2\nG1\t1\t2\t3\nG2\t3\t4\n",
        ] {
            let mut delivered = Vec::new();
            let error = BoundedMatrixReader::new(input.as_bytes(), shape, "test matrix")
                .read_to_end(&mut delivered)
                .unwrap_err();
            assert_eq!(condition(&error.into()), Some(Condition::InputChanged));
            assert!(delivered.is_empty());
        }

        // A read can cross the ID limit before the first field or row ends.
        let header = b"gene\tS1\tS2\n";
        let source = b"gene\tS1\tS2\nG1\t1\t222222222222222222222222222222\n";
        let shape = inspect_table_shape_reader(source.as_slice(), &Fence::never())?;
        let mut reader = BoundedMatrixReader::new(
            header.as_slice().chain(b"\"long".as_slice()),
            shape,
            "test matrix",
        );
        let mut buffer = [0; 64];
        assert_eq!(reader.read(&mut buffer)?, header.len());
        let error = reader.read(&mut buffer).unwrap_err();
        assert_eq!(condition(&error.into()), Some(Condition::InputChanged));
        Ok(())
    }
}
