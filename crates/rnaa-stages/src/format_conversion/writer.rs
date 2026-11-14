use super::*;
use rnaa_formats::{matrix_h5::MatrixWriter, quant_h5::QuantValues, table_h5::TableValues};
use std::{collections::BTreeSet, fs::File, io::Write};

pub(super) fn convert(
    source: File,
    plan: &ConversionPlan,
    path: &Path,
    created: &impl Fn(&File) -> Result<()>,
    check: &impl Fn() -> Result<()>,
) -> Result<semantic::Summary> {
    let mut unique = BTreeSet::new();
    let mut rows = Vec::new();
    let mut ids = Vec::new();
    let mut columns = Vec::new();
    let mut annotations = Vec::new();
    let mut matrix = None;
    let matrix_plan = plan.matrix_plan()?;
    let observed = text::visit(source, &plan.inspection, check, |header, row| {
        if !unique.insert(row.id.clone()) {
            bail!("retained text contains duplicate row IDs");
        }
        if ids.is_empty() {
            columns = header.columns.clone();
            matrix = matrix_plan
                .map(|shape| {
                    MatrixWriter::create_checked(path, shape, shape.output_bytes, created, check)
                })
                .transpose()?;
        }
        if plan.kind() == ConversionKind::DenseCorrelation
            && columns.get(ids.len()) != Some(&row.id)
        {
            bail!("retained dense correlation axes differ in gene order");
        }
        ids.push(row.id);
        if let Some(annotation) = row.annotations {
            annotations.push(annotation);
        }
        if let Some(writer) = matrix.as_mut() {
            if plan.kind() == ConversionKind::Counts {
                let values = row
                    .values
                    .into_iter()
                    .map(|value| text::exact_u32(value.context("missing count value")?, false))
                    .collect::<Result<Vec<_>>>()?;
                writer.push_u32(&values, check)?;
            } else {
                let values = row
                    .values
                    .into_iter()
                    .map(|value| value.context("missing matrix value"))
                    .collect::<Result<Vec<_>>>()?;
                writer.push_f64(&values, check)?;
            }
        } else {
            rows.push(row.values);
        }
        Ok(())
    })?;
    drop(unique);
    if observed != plan.summary {
        bail!("retained source values differ from the admitted conversion plan");
    }
    let annotation_refs = annotations
        .iter()
        .map(|(s, b)| (s.as_str(), b.as_str()))
        .collect::<Vec<_>>();
    if let Some(writer) = matrix {
        writer.finish(
            &ids,
            &columns,
            plan.summary.annotated.then_some(annotation_refs.as_slice()),
            check,
        )?;
    } else {
        let ids = ids.iter().map(String::as_str).collect::<Vec<_>>();
        let file = File::options().write(true).create_new(true).open(path)?;
        created(&file)?;
        let output = LimitedOutput {
            file,
            remaining: plan.output_bytes()?,
            check,
        };
        if let Some(kind) = plan.kind().table() {
            rnaa_formats::table_h5::write(
                output,
                TableValues {
                    kind,
                    ids: &ids,
                    annotations: plan.summary.annotated.then_some(annotation_refs.as_slice()),
                    value: &|row, column| rows[row][column],
                },
                check,
            )?;
        } else {
            let lengths = rows
                .iter()
                .map(|row| text::exact_u32(row[0].context("missing quant length")?, true))
                .collect::<Result<Vec<_>>>()?;
            let column = |index: usize| {
                rows.iter()
                    .map(|row| row[index].context("missing quant value"))
                    .collect::<Result<Vec<_>>>()
            };
            let effective_lengths = column(1)?;
            let counts = column(2)?;
            let tpm = column(3)?;
            rnaa_formats::quant_h5::write(
                output,
                QuantValues {
                    ids: &ids,
                    lengths: &lengths,
                    effective_lengths: &effective_lengths,
                    counts: &counts,
                    tpm: &tpm,
                },
                check,
            )?;
        }
    }
    check()?;
    File::open(path)?.sync_all()?;
    Ok(observed)
}

struct LimitedOutput<'a, C> {
    file: File,
    remaining: u64,
    check: &'a C,
}
impl<C: Fn() -> Result<()>> Write for LimitedOutput<'_, C> {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        (self.check)().map_err(std::io::Error::other)?;
        if bytes.len() as u64 > self.remaining {
            return Err(std::io::Error::other(
                "conversion exceeds its admitted output limit",
            ));
        }
        let n = self.file.write(&bytes[..bytes.len().min(64 * 1024)])?;
        self.remaining -= n as u64;
        Ok(n)
    }
    fn flush(&mut self) -> std::io::Result<()> {
        self.file.flush()
    }
}
