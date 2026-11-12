//! Bound decoded seek records before an allocating CSV parser receives bytes.
use super::super::limits::Shape;
use anyhow::Result;
use csv_core::{ReadFieldResult, Reader, ReaderBuilder};
use std::io::{self, Read};

pub(super) struct SelectedRecord<'a, R, F> {
    input: R,
    parser: Reader,
    shape: Shape,
    fields: usize,
    decoded: u128,
    id_bytes: u128,
    done: bool,
    check: &'a F,
}
impl<'a, R, F: Fn() -> Result<()>> SelectedRecord<'a, R, F> {
    pub fn new(input: R, shape: Shape, check: &'a F) -> Self {
        let mut parser = ReaderBuilder::new().delimiter(b'\t').build();
        // The original header has already consumed the file's BOM. A seek into
        // a data row must preserve a U+FEFF that belongs to the gene identifier.
        parser.read_field(b"\n", &mut [0; 1]);
        Self {
            input,
            parser,
            shape,
            fields: 0,
            decoded: 0,
            id_bytes: 0,
            done: false,
            check,
        }
    }
}
impl<R: Read, F: Fn() -> Result<()>> Read for SelectedRecord<'_, R, F> {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        if buffer.is_empty() || self.done {
            return Ok(0);
        }
        (self.check)().map_err(|e| io::Error::other(format!("{e:#}")))?;
        let limit = buffer.len().min(64 * 1024);
        let count = self.input.read(&mut buffer[..limit])?;
        let mut offset = 0;
        let mut output = [0; 8192];
        loop {
            let (result, consumed, written) =
                self.parser.read_field(&buffer[offset..count], &mut output);
            offset += consumed;
            self.decoded += written as u128;
            if self.fields == 0 {
                self.id_bytes += written as u128;
            }
            if self.decoded > self.shape.max_record_bytes
                || self.id_bytes > self.shape.max_id as u128
            {
                return Err(io::Error::other(
                    "selected matrix record exceeded its admitted shape",
                ));
            }
            match result {
                ReadFieldResult::Field { record_end } => {
                    self.fields += 1;
                    if self.fields > self.shape.samples + 1 {
                        return Err(io::Error::other(
                            "selected matrix columns exceeded its admitted shape",
                        ));
                    }
                    if record_end {
                        self.done = true;
                        if self.fields != self.shape.samples + 1 {
                            return Err(io::Error::other(
                                "selected matrix columns changed after admission",
                            ));
                        }
                        return Ok(offset);
                    }
                }
                ReadFieldResult::End => return Ok(offset),
                ReadFieldResult::InputEmpty | ReadFieldResult::OutputFull => {}
            }
            if count != 0 && offset == count {
                return Ok(count);
            }
        }
    }
}

pub(super) fn visit(
    plan: &super::plan::GeneSelectionPlan,
    selected: &[super::SelectedRow],
    samples: usize,
    check: &impl Fn() -> Result<()>,
    mut visitor: impl FnMut(&str, &[f64]) -> Result<()>,
) -> Result<()> {
    use anyhow::{Context, bail};
    use std::{
        fs::File,
        io::{Cursor, Seek, SeekFrom},
    };
    let mut input = File::open(&plan.matrix.path)?;
    let mut record = csv::StringRecord::new();
    for (index, row) in selected.iter().enumerate() {
        if index.is_multiple_of(256) {
            check()?;
        }
        let super::Position::Text(position) = &row.position else {
            bail!("invalid text selection row witness");
        };
        input.seek(SeekFrom::Start(position.byte()))?;
        let bounded = SelectedRecord::new(&mut input, plan.shape, check);
        // Preserve a data-row BOM after seeking past the original header.
        let mut reader = csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .has_headers(false)
            .from_reader(Cursor::new(b"\n").chain(bounded));
        if !reader.read_record(&mut record)? || super::row_digest(&record, check)? != row.digest {
            bail!("selected row changed after its verified matrix scan");
        }
        let values = super::parse_values(&record, samples)?;
        visitor(
            record.get(0).context("selected row has no gene ID")?,
            &values,
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::corr::limits::inspect_table_shape_reader;
    #[test]
    fn seek_reads_stop_at_the_first_record_and_refuse_growing_fields_before_delivery() -> Result<()>
    {
        let shape =
            inspect_table_shape_reader(b"gene\tA\tB\ng1\t1\t2\ng2\t3\t4\n".as_slice(), &|| Ok(()))?;
        for row in ["g1\t1\t2", "g1\t1\t2\r\n", "\n\ng1\t1\t2\n"] {
            let source = format!(
                "{row}{}",
                if row.ends_with('\n') {
                    "another\t3\t4\n"
                } else {
                    ""
                }
            );
            let mut bytes = Vec::new();
            SelectedRecord::new(source.as_bytes(), shape, &|| Ok(())).read_to_end(&mut bytes)?;
            // CR alone ends a CSV record; the following LF need not be delivered
            // to decode the same single row and must not expose a later row.
            let records = csv::ReaderBuilder::new()
                .delimiter(b'\t')
                .has_headers(false)
                .from_reader(bytes.as_slice())
                .records()
                .collect::<std::result::Result<Vec<_>, _>>()?;
            assert_eq!(records.len(), 1);
            assert_eq!(records[0].iter().collect::<Vec<_>>(), ["g1", "1", "2"]);
        }
        for source in [
            format!("{}\t1\t2\n", "x".repeat(100_000)),
            "g1\t1\t2\t3\n".into(),
            "g1\t111111111111111111\t2\n".into(),
        ] {
            let mut bytes = Vec::new();
            assert!(
                SelectedRecord::new(source.as_bytes(), shape, &|| Ok(()))
                    .read_to_end(&mut bytes)
                    .is_err()
            );
            assert!(bytes.is_empty());
        }
        Ok(())
    }
}
