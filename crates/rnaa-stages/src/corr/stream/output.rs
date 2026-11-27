//! Dense matrices and sparse TSV streams use their respective HDF5 layouts.
use super::super::io_budget::{OutputBudget, TsvTable, finish_tsv, open_tsv};
use super::{Edge, Target};
use anyhow::Result;
use rnaa_formats::matrix_h5::{MatrixKind, MatrixPlan, MatrixWriter};
use rnaa_storage::Fence;
use rnaa_storage::model::OutputMode;

pub(super) enum Sink<'a> {
    Dense(MatrixWriter),
    Edges(TsvTable<'a>),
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
        } else {
            let mut writer = open_tsv(
                path,
                edge_plan,
                &OutputBudget::new(budget, "correlation"),
                fence,
            )?;
            writer.write_record(["gene_a", "gene_b", "r"])?;
            Ok(Self::Edges(writer))
        }
    }
    pub fn row(
        &mut self,
        gene: &str,
        stripe: &[Edge],
        genes: &[String],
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
                            gene,
                            genes[edge.target].as_str(),
                            &edge.value.to_string(),
                        ])?;
                    }
                }
            }
        }
        Ok(())
    }
    pub fn finish(self, genes: &[String], fence: &Fence<'_>) -> Result<()> {
        match self {
            Self::Dense(writer) => writer.finish(genes, genes, None, fence),
            Self::Edges(writer) => finish_tsv(writer),
        }
    }
}
