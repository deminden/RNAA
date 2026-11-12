//! Dense numerical cells stay binary; sparse edge tables keep their text contract.
use super::{Edge, OutputBudget};
use anyhow::Result;
use rnaa_core::model::OutputMode;
use rnaa_formats::matrix_h5::{MatrixKind, MatrixPlan, MatrixWriter};
use std::{fs::File, path::Path};

pub(super) enum Sink {
    Dense(MatrixWriter),
    Edges(csv::Writer<OutputBudget<File>>),
}
impl Sink {
    pub fn create(
        path: &Path,
        genes: &[String],
        mode: &OutputMode,
        limit: u64,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Self> {
        if matches!(mode, OutputMode::Dense) {
            let labels = MatrixPlan::labels_size(genes, genes, None)?;
            let plan = MatrixPlan::new(
                genes.len() as u64,
                genes.len() as u64,
                MatrixKind::DenseCorrelation,
                false,
                labels,
            )?;
            Ok(Self::Dense(MatrixWriter::create(path, plan, limit, check)?))
        } else {
            let mut writer = csv::WriterBuilder::new()
                .delimiter(b'\t')
                .from_writer(OutputBudget::new(File::create(path)?, limit));
            writer.write_record(["gene_a", "gene_b", "r"])?;
            Ok(Self::Edges(writer))
        }
    }
    pub fn row(
        &mut self,
        gene: &str,
        stripe: &[Edge],
        genes: &[String],
        check: &impl Fn() -> Result<()>,
    ) -> Result<()> {
        match self {
            Self::Dense(writer) => {
                for chunk in stripe.chunks(8192) {
                    let cells: Vec<_> = chunk.iter().map(|edge| edge.value).collect();
                    writer.push_f64(&cells, check)?;
                }
            }
            Self::Edges(writer) => {
                for chunk in stripe.chunks(1024) {
                    check()?;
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
    pub fn finish(self, genes: &[String], check: &impl Fn() -> Result<()>) -> Result<()> {
        match self {
            Self::Dense(writer) => writer.finish(genes, genes, None, check),
            Self::Edges(mut writer) => {
                writer.flush()?;
                Ok(())
            }
        }
    }
}
