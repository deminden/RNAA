use super::*;
use sha2::{Digest, Sha256};
use std::fs::File;
use text::Row;

#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct Summary {
    pub rows: u64,
    pub columns: u64,
    pub annotated: bool,
    pub label_bytes: u64,
    pub sha256: String,
}
pub(super) struct Fingerprint {
    hash: Sha256,
    rows: u64,
    columns: u64,
    annotated: bool,
    labels: u64,
    matrix: bool,
}
impl Fingerprint {
    pub fn new(
        kind: ConversionKind,
        columns: &[String],
        annotated: bool,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Self> {
        let mut hash = Sha256::new();
        hash.update(b"rnaa-retained-text-values-v1\0");
        hash.update([kind.tag(), u8::from(annotated)]);
        hash.update((columns.len() as u64).to_le_bytes());
        let matrix = kind.matrix().is_some();
        let mut labels = 0_u64;
        for column in columns {
            string(&mut hash, column, check)?;
            if matrix {
                labels = labels
                    .checked_add(column.len() as u64)
                    .context("conversion column label size overflow")?;
            }
        }
        Ok(Self {
            hash,
            rows: 0,
            columns: columns.len() as u64,
            annotated,
            labels,
            matrix,
        })
    }
    pub fn row(&mut self, row: &Row, check: &impl Fn() -> Result<()>) -> Result<()> {
        if row.annotations.is_some() != self.annotated || row.values.len() as u64 != self.columns {
            bail!("converted row does not match its semantic shape");
        }
        self.rows = self
            .rows
            .checked_add(1)
            .context("conversion row count overflow")?;
        self.hash.update([1]);
        string(&mut self.hash, &row.id, check)?;
        self.labels = self
            .labels
            .checked_add(row.id.len() as u64)
            .context("conversion label size overflow")?;
        if let Some((symbol, biotype)) = &row.annotations {
            for value in [symbol, biotype] {
                string(&mut self.hash, value, check)?;
                self.labels = self
                    .labels
                    .checked_add(value.len() as u64)
                    .context("conversion label size overflow")?;
            }
        }
        for (index, value) in row.values.iter().enumerate() {
            if index.is_multiple_of(1024) {
                check()?;
            }
            self.hash.update([u8::from(value.is_some())]);
            if let Some(value) = value {
                self.hash.update(value.to_bits().to_le_bytes());
            }
        }
        Ok(())
    }
    pub fn finish(mut self) -> Result<Summary> {
        if self.rows == 0 {
            bail!("converted table has no rows");
        }
        self.hash.update([0]);
        self.hash.update(self.rows.to_le_bytes());
        let arrays = if self.annotated { 3 } else { 1 };
        let offsets = self
            .rows
            .checked_add(1)
            .and_then(|n| n.checked_mul(arrays))
            .and_then(|n| {
                if self.matrix {
                    n.checked_add(self.columns.checked_add(1)?)
                } else {
                    Some(n)
                }
            })
            .and_then(|n| n.checked_mul(8))
            .context("conversion string-offset size overflow")?;
        Ok(Summary {
            rows: self.rows,
            columns: self.columns,
            annotated: self.annotated,
            label_bytes: self
                .labels
                .checked_add(offsets)
                .context("conversion label size overflow")?,
            sha256: hex::encode(self.hash.finalize()),
        })
    }
}
fn string(hash: &mut Sha256, value: &str, check: &impl Fn() -> Result<()>) -> Result<()> {
    check()?;
    hash.update((value.len() as u64).to_le_bytes());
    for part in value.as_bytes().chunks(64 * 1024) {
        check()?;
        hash.update(part);
    }
    Ok(())
}

/// Independent canonical reader; it does not inspect writer buffers or perform
/// a decimal export/parse round trip that would discard IEEE payload bits.
pub(super) fn read_hdf5(
    file: File,
    plan: &ConversionPlan,
    check: &impl Fn() -> Result<()>,
) -> Result<Summary> {
    let kind = plan.kind();
    if let Some(expected) = kind.matrix() {
        let reader = rnaa_formats::matrix_h5::MatrixReader::from_frozen_file(file, check)?;
        let shape = reader.shape();
        if shape.kind != expected {
            bail!("converted matrix kind differs from its source role");
        }
        let columns = reader.columns(check)?;
        let mut fingerprint = Fingerprint::new(kind, &columns, shape.annotated, check)?;
        for row in 0..shape.rows {
            check()?;
            let annotations = if shape.annotated {
                Some(reader.annotation(row, check)?)
            } else {
                None
            };
            fingerprint.row(
                &Row {
                    id: reader.row_id(row, check)?,
                    annotations,
                    values: reader
                        .row_values(row, check)?
                        .into_iter()
                        .map(Some)
                        .collect(),
                },
                check,
            )?;
        }
        return fingerprint.finish();
    }
    if let Some(expected) = kind.table() {
        let reader = rnaa_formats::table_h5::TableReader::from_frozen_file(file)?;
        let shape = reader.shape();
        if shape.kind != expected {
            bail!("converted table kind differs from its source role");
        }
        let columns = expected
            .columns()
            .iter()
            .map(|s| (*s).to_owned())
            .collect::<Vec<_>>();
        let mut fingerprint = Fingerprint::new(kind, &columns, shape.annotated, check)?;
        reader.visit(check, |row| {
            fingerprint.row(
                &Row {
                    id: row.id,
                    annotations: row.annotations,
                    values: row.values,
                },
                check,
            )
        })?;
        return fingerprint.finish();
    }
    let reader = rnaa_formats::quant_h5::QuantReader::from_frozen_file(file)?;
    let columns = ["length", "eff_length", "est_counts", "tpm"].map(str::to_owned);
    let mut fingerprint = Fingerprint::new(kind, &columns, false, check)?;
    reader.visit(check, |row| {
        fingerprint.row(
            &Row {
                id: row.target_id,
                annotations: None,
                values: vec![
                    Some(row.length),
                    Some(row.eff_length),
                    Some(row.est_counts),
                    Some(row.tpm),
                ],
            },
            check,
        )
    })?;
    fingerprint.finish()
}
