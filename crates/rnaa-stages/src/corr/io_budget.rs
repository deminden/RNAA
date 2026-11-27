//! Correlation phases share the core cancellable output allowance.
pub(super) use rnaa_storage::util::{BudgetedOutput, OutputBudget};

use anyhow::Result;
use rnaa_formats::edge_h5::{EdgePlan, EdgeWriter};
use rnaa_storage::Fence;
use std::{
    fs::File,
    io::{self, Write},
    path::Path,
};

pub(super) type TsvTable<'a> = csv::Writer<TableOutput<'a>>;

pub(super) fn tsv_writer<W: Write>(output: W) -> csv::Writer<W> {
    csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_writer(output)
}

pub(super) fn open_tsv<'a>(
    path: &Path,
    edge_plan: Option<EdgePlan>,
    budget: &OutputBudget,
    fence: &'a Fence<'a>,
) -> Result<TsvTable<'a>> {
    let output = match edge_plan {
        Some(plan) => TableOutput::Edges(Box::new(EdgeWriter::create(path, plan, fence)?)),
        None => TableOutput::Plain(budget.writer_fenced(File::create(path)?, fence)),
    };
    Ok(tsv_writer(output))
}

pub(super) fn finish_tsv(writer: TsvTable<'_>) -> Result<()> {
    match writer.into_inner().map_err(|error| error.into_error())? {
        TableOutput::Plain(mut writer) => Ok(writer.flush()?),
        TableOutput::Edges(writer) => writer.finish(),
    }
}

pub(super) enum TableOutput<'a> {
    Plain(BudgetedOutput<'a, File>),
    Edges(Box<EdgeWriter<'a>>),
}

impl Write for TableOutput<'_> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        match self {
            Self::Plain(writer) => writer.write(bytes),
            Self::Edges(writer) => writer.write(bytes),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            Self::Plain(writer) => writer.flush(),
            Self::Edges(writer) => writer.flush(),
        }
    }
}
