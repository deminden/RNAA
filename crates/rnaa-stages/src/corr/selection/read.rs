//! Read selected positions and verify each row against the initial scan.
use super::super::limits::SelectedRecord;
use super::{GeneSelectionPlan, SelectedRow};
use anyhow::Result;
use rnaa_formats::{
    matrix::{append_matrix_row, matrix_csv_error},
    matrix_h5::MatrixReader,
};
use rnaa_storage::{Fence, error::Condition};
use sha2::{Digest, Sha256};

pub(super) fn text_digest(record: &csv::StringRecord, fence: &Fence<'_>) -> Result<[u8; 32]> {
    let mut hash = Sha256::new();
    let mut unchecked = 0;
    for field in record {
        hash.update((field.len() as u64).to_be_bytes());
        for bytes in field.as_bytes().chunks(64 * 1024) {
            unchecked += bytes.len();
            if unchecked >= 64 * 1024 {
                fence.poll()?;
                unchecked = 0;
            }
            hash.update(bytes);
        }
    }
    Ok(hash.finalize().into())
}

pub(super) fn native_digest(gene: &str, values: &[f64], fence: &Fence<'_>) -> Result<[u8; 32]> {
    let mut hash = Sha256::new();
    hash.update(b"rnaa-matrix-row-v1");
    hash.update((gene.len() as u64).to_be_bytes());
    for bytes in gene.as_bytes().chunks(64 * 1024) {
        if gene.len() >= 64 * 1024 {
            fence.poll()?;
        }
        hash.update(bytes);
    }
    hash.update((values.len() as u64).to_be_bytes());
    for frame in values.chunks(8192) {
        if frame.len() == 8192 {
            fence.poll()?;
        }
        for value in frame {
            hash.update(value.to_bits().to_le_bytes());
        }
    }
    Ok(hash.finalize().into())
}

pub(super) fn visit_text(
    plan: &GeneSelectionPlan,
    selected: &[SelectedRow],
    samples: usize,
    fence: &Fence<'_>,
    mut visitor: impl FnMut(&str, &[f64]) -> Result<()>,
) -> Result<()> {
    use std::{
        fs::File,
        io::{Cursor, Read, Seek, SeekFrom},
    };
    let mut input = File::open(&plan.matrix.path)?;
    let mut record = csv::StringRecord::new();
    let mut values = Vec::with_capacity(samples);
    for row in selected {
        fence.check()?;
        input.seek(SeekFrom::Start(row.position))?;
        let bounded = SelectedRecord::new(&mut input, plan.shape, fence);
        // Preserve a data-row BOM after seeking past the original header.
        let mut reader = csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .has_headers(false)
            .from_reader(Cursor::new(b"\n").chain(bounded));
        if !reader.read_record(&mut record).map_err(matrix_csv_error)?
            || text_digest(&record, fence)? != row.digest
        {
            return Err(Condition::InputChanged
                .with_message("selected row changed after its verified matrix scan"));
        }
        values.clear();
        let gene = append_matrix_row(&record, samples, &mut values, fence)?;
        visitor(gene, &values)?;
    }
    Ok(())
}

pub(super) fn visit_native(
    source: &MatrixReader,
    selected: &[SelectedRow],
    fence: &Fence<'_>,
    mut visit: impl FnMut(&str, &[f64]) -> Result<()>,
) -> Result<()> {
    let mut values = Vec::new();
    for row in selected {
        let gene = source.row_id(row.position, fence)?;
        values.clear();
        source.append_row_values(row.position, &mut values, fence)?;
        if native_digest(&gene, &values, fence)? != row.digest {
            return Err(Condition::InputChanged
                .with_message("selected native row differs from its verified scan"));
        }
        visit(&gene, &values)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::corr::limits::inspect_table_shape_reader;
    use std::io::Read;
    #[test]
    fn seek_reads_stop_at_the_first_record_and_refuse_growing_fields_before_delivery() -> Result<()>
    {
        let shape = inspect_table_shape_reader(
            b"gene\tA\tB\ng1\t1\t2\ng2\t3\t4\n".as_slice(),
            &Fence::never(),
        )?;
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
            SelectedRecord::new(source.as_bytes(), shape, &Fence::never())
                .read_to_end(&mut bytes)?;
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
            let error = SelectedRecord::new(source.as_bytes(), shape, &Fence::never())
                .read_to_end(&mut bytes)
                .unwrap_err();
            assert_eq!(
                rnaa_storage::error::condition(&error.into()),
                Some(Condition::InputChanged)
            );
            assert!(bytes.is_empty());
        }
        Ok(())
    }
}
