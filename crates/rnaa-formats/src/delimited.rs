//! Stream plain and annotated projections from one sequence of values.
use anyhow::Result;
use std::{fmt::Write as _, io::Write};

pub struct Tables<W: Write> {
    writers: [Option<csv::Writer<W>>; 2],
    number: String,
}

impl<W: Write> Tables<W> {
    pub fn single(output: W, delimiter: u8, annotated: bool) -> Self {
        let mut writers = [None, None];
        writers[usize::from(annotated)] = Some(Self::writer(output, delimiter));
        Self {
            writers,
            number: String::new(),
        }
    }

    pub fn both(plain: W, annotated: W, delimiter: u8) -> Self {
        Self {
            writers: [plain, annotated].map(|output| Some(Self::writer(output, delimiter))),
            number: String::new(),
        }
    }

    fn writer(output: W, delimiter: u8) -> csv::Writer<W> {
        csv::WriterBuilder::new()
            .delimiter(delimiter)
            .from_writer(output)
    }

    pub fn primary_annotation_columns(&self) -> u64 {
        2 * u64::from(self.writers[0].is_none())
    }

    pub(crate) fn annotated(&self) -> bool {
        self.writers[1].is_some()
    }

    pub(crate) fn field(&mut self, field: impl AsRef<[u8]>) -> Result<()> {
        for writer in self.writers.iter_mut().flatten() {
            writer.write_field(field.as_ref())?;
        }
        Ok(())
    }

    pub(crate) fn number(&mut self, value: Option<f64>) -> Result<()> {
        self.number.clear();
        if let Some(value) = value {
            write!(self.number, "{value}")?;
        }
        for writer in self.writers.iter_mut().flatten() {
            writer.write_field(&self.number)?;
        }
        Ok(())
    }

    pub(crate) fn annotations(&mut self, symbol: &str, biotype: &str) -> Result<()> {
        if let Some(writer) = &mut self.writers[1] {
            writer.write_field(symbol)?;
            writer.write_field(biotype)?;
        }
        Ok(())
    }

    pub(crate) fn end_row(&mut self) -> Result<()> {
        for writer in self.writers.iter_mut().flatten() {
            writer.write_record(std::iter::empty::<&str>())?;
        }
        Ok(())
    }

    pub(crate) fn flush(&mut self) -> Result<()> {
        for writer in self.writers.iter_mut().flatten() {
            writer.flush()?;
        }
        Ok(())
    }
}
