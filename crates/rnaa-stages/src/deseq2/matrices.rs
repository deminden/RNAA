//! Stream borrowed engine matrices into one canonical, annotated HDF5 payload.
use super::output::Annotation;
use anyhow::{Result, bail};
use rnaa_formats::matrix_h5::{MatrixKind, MatrixPlan, MatrixWriter};
use rnaa_storage::Fence;
use std::path::Path;

pub(super) trait Value {
    const KIND: MatrixKind;
    fn append(values: &[Self], writer: &mut MatrixWriter, fence: &Fence<'_>) -> Result<()>
    where
        Self: Sized;
}
impl Value for u32 {
    const KIND: MatrixKind = MatrixKind::Counts;
    fn append(values: &[Self], writer: &mut MatrixWriter, fence: &Fence<'_>) -> Result<()> {
        writer.push_u32(values, fence)
    }
}
impl Value for f64 {
    const KIND: MatrixKind = MatrixKind::Expression;
    fn append(values: &[Self], writer: &mut MatrixWriter, fence: &Fence<'_>) -> Result<()> {
        writer.push_f64(values, fence)
    }
}
pub(super) fn write<T: Value>(
    path: &Path,
    genes: &[String],
    samples: &[String],
    values: &[T],
    annotation: &Annotation,
    fence: &Fence<'_>,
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
    let plan = MatrixPlan::from_labels(T::KIND, genes, samples, Some(&annotations))?;
    let mut writer = MatrixWriter::create(path, plan, plan.output_bytes, fence)?;
    T::append(values, &mut writer, fence)?;
    writer.finish(genes, samples, Some(&annotations), fence)
}

#[cfg(test)]
mod tests {
    use super::*;
    use rnaa_formats::matrix_h5::MatrixReader;

    fn read(path: &Path) -> Result<MatrixReader> {
        MatrixReader::open(std::fs::File::open(path)?, None, &Fence::never())
    }

    #[test]
    fn writes_values_labels_and_annotations_that_read_back_exactly() -> Result<()> {
        let root = tempfile::tempdir()?;
        let genes = vec!["gene\t1".to_owned(), "gene2".to_owned()];
        let samples = vec!["sample\"1".to_owned(), "sample2".to_owned()];
        let annotation =
            Annotation::from([(genes[0].clone(), ("name\nline".into(), "type\t1".into()))]);
        let floats = [0.0, -0.0, 1e-300, f64::MAX];
        let path = root.path().join("vst.h5");
        write(
            &path,
            &genes,
            &samples,
            &floats,
            &annotation,
            &Fence::never(),
        )?;
        let reader = read(&path)?;
        assert_eq!(reader.shape().kind, MatrixKind::Expression);
        assert_eq!(reader.columns(&Fence::never())?, samples);
        for (row, gene) in genes.iter().enumerate() {
            assert_eq!(&reader.row_id(row as u64, &Fence::never())?, gene);
            let values = reader.row_values(row as u64, &Fence::never())?;
            let expected = &floats[row * 2..row * 2 + 2];
            assert_eq!(
                values.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
                expected.iter().map(|v| v.to_bits()).collect::<Vec<_>>()
            );
        }
        assert_eq!(
            reader.annotation(0, &Fence::never())?,
            ("name\nline".to_owned(), "type\t1".to_owned())
        );
        assert_eq!(
            reader.annotation(1, &Fence::never())?,
            (String::new(), String::new())
        );
        let counts = root.path().join("counts.h5");
        write(
            &counts,
            &genes[..1],
            &samples,
            &[0_u32, u32::MAX],
            &annotation,
            &Fence::never(),
        )?;
        let reader = read(&counts)?;
        assert_eq!(reader.shape().kind, MatrixKind::Counts);
        assert_eq!(
            reader.row_values(0, &Fence::never())?,
            [0.0, f64::from(u32::MAX)]
        );
        Ok(())
    }

    #[test]
    fn rejects_mismatched_dimensions_and_non_finite_values() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("m.h5");
        let one = vec!["g".to_owned()];
        let two = vec!["a".to_owned(), "b".to_owned()];
        let none = Annotation::new();
        assert!(write(&path, &one, &two, &[1.0_f64], &none, &Fence::never()).is_err());
        assert!(write(&path, &[], &two, &[] as &[f64], &none, &Fence::never()).is_err());
        for bad in [f64::NAN, f64::INFINITY] {
            let path = root.path().join(format!("{bad}.h5"));
            assert!(write(&path, &one, &two, &[1.0, bad], &none, &Fence::never()).is_err());
        }
        Ok(())
    }
}
