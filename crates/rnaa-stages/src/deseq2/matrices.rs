//! Stream borrowed engine matrices into one canonical, annotated HDF5 payload.
use super::output::Annotation;
use anyhow::{Result, bail};
use rnaa_formats::matrix_h5::{MatrixKind, MatrixPlan, MatrixWriter};
use std::path::Path;

pub(super) trait Value {
    const KIND: MatrixKind;
    fn append(
        values: &[Self],
        writer: &mut MatrixWriter,
        check: &impl Fn() -> Result<()>,
    ) -> Result<()>
    where
        Self: Sized;
}
impl Value for u32 {
    const KIND: MatrixKind = MatrixKind::Counts;
    fn append(
        values: &[Self],
        writer: &mut MatrixWriter,
        check: &impl Fn() -> Result<()>,
    ) -> Result<()> {
        writer.push_u32(values, check)
    }
}
impl Value for f64 {
    const KIND: MatrixKind = MatrixKind::Expression;
    fn append(
        values: &[Self],
        writer: &mut MatrixWriter,
        check: &impl Fn() -> Result<()>,
    ) -> Result<()> {
        writer.push_f64(values, check)
    }
}
pub(super) fn write<T: Value>(
    path: &Path,
    genes: &[String],
    samples: &[String],
    values: &[T],
    annotation: &Annotation,
    check: &impl Fn() -> Result<()>,
) -> Result<()> {
    if genes.is_empty()
        || samples.is_empty()
        || genes.len().checked_mul(samples.len()) != Some(values.len())
    {
        bail!("matrix dimensions differ from its borrowed numerical buffer");
    }
    let annotations = genes
        .iter()
        .map(|gene| {
            annotation
                .get(gene)
                .map(|a| (a.0.as_str(), a.1.as_str()))
                .unwrap_or(("", ""))
        })
        .collect::<Vec<_>>();
    let labels = MatrixPlan::labels_size(genes, samples, Some(&annotations))?;
    let plan = MatrixPlan::new(
        genes.len() as u64,
        samples.len() as u64,
        T::KIND,
        true,
        labels,
    )?;
    let mut writer = MatrixWriter::create(path, plan, plan.output_bytes, check)?;
    T::append(values, &mut writer, check)?;
    writer.finish(genes, samples, Some(&annotations), check)
}
