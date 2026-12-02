//! Dense matrices and sparse TSV streams use their respective HDF5 layouts.
use super::super::tsv_writer;
use super::{Edge, PairPValues, Target};
use anyhow::{Context, Result};
use rnaa_formats::edge_h5::EdgeWriter;
use rnaa_formats::matrix_h5::{MatrixKind, MatrixPlan, MatrixWriter};
use rnaa_storage::Fence;
use rnaa_storage::model::OutputMode;
use rnaa_storage::util::{BudgetedOutput, OutputBudget};
use std::{
    fs::File,
    io::{BufWriter, Write},
};

pub(super) enum Sink<'a> {
    Dense(MatrixWriter),
    Edges(csv::Writer<Box<EdgeWriter<'a>>>),
    Scratch(BufWriter<BudgetedOutput<'a, File>>),
}
impl<'a> Sink<'a> {
    pub fn create(
        Target {
            path,
            mode,
            budget,
            edge_plan,
        }: Target<'_>,
        genes: &[String],
        fence: &'a Fence<'a>,
    ) -> Result<Self> {
        if matches!(mode, OutputMode::Dense) {
            let plan = MatrixPlan::from_labels(MatrixKind::DenseCorrelation, genes, genes, None)?;
            Ok(Self::Dense(MatrixWriter::create(
                path, plan, budget, fence,
            )?))
        } else if let Some(plan) = edge_plan {
            let mut writer = tsv_writer(Box::new(EdgeWriter::create(path, plan, fence)?));
            writer.write_record(["gene_a", "gene_b", "r"])?;
            Ok(Self::Edges(writer))
        } else {
            Ok(Self::Scratch(BufWriter::with_capacity(
                64 * 1024,
                OutputBudget::new(budget, "correlation scratch")
                    .writer_fenced(File::create(path)?, fence),
            )))
        }
    }
    pub fn row(
        &mut self,
        gene: usize,
        stripe: &[Edge],
        genes: &[String],
        pairs: Option<&mut PairPValues<'_>>,
        fence: &Fence<'_>,
    ) -> Result<()> {
        match self {
            Self::Dense(writer) => {
                for chunk in stripe.chunks(8192) {
                    let cells: Vec<_> = chunk.iter().map(|edge| edge.value).collect();
                    writer.push_f64(&cells, fence)?;
                }
            }
            Self::Edges(writer) => {
                for chunk in stripe.chunks(1024) {
                    fence.poll()?;
                    for edge in chunk {
                        writer.write_record([
                            genes[gene].as_str(),
                            genes[edge.target].as_str(),
                            &edge.value.to_string(),
                        ])?;
                    }
                }
            }
            Self::Scratch(writer) => {
                let pairs = pairs.context("edge scratch requires pair statistics")?;
                for chunk in stripe.chunks(1024) {
                    fence.poll()?;
                    for edge in chunk {
                        pairs.write_edge(writer, gene, edge.target, edge.value)?;
                    }
                }
            }
        }
        Ok(())
    }
    pub fn finish(self, genes: &[String], fence: &Fence<'_>) -> Result<()> {
        match self {
            Self::Dense(writer) => writer.finish(genes, genes, None, fence),
            Self::Edges(writer) => writer
                .into_inner()
                .map_err(|error| error.into_error())?
                .finish(),
            Self::Scratch(mut writer) => Ok(writer.flush()?),
        }
    }
}
