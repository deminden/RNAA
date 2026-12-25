//! Fragments of one run that belong to a single gene, by library orientation.
//!
//! A tab-separated table with one row per gene of the reference annotation.
use anyhow::{Context, Result, bail};
use rnaa_runtime::Fence;
use std::io::{Read, Write};

pub const COLUMNS: [&str; 3] = ["gene_id", "unique_forward", "unique_reverse"];

/// One gene: its ID and its fragments in forward and in reverse orientation.
pub type Row<'a> = (&'a str, [u64; 2]);

pub fn write<'a>(
    output: impl Write,
    rows: impl IntoIterator<Item = Row<'a>>,
    fence: &Fence<'_>,
) -> Result<()> {
    let mut writer = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_writer(output);
    writer.write_record(COLUMNS)?;
    for (gene, [forward, reverse]) in rows {
        fence.check()?;
        writer.serialize((gene, forward, reverse))?;
    }
    writer.flush()?;
    Ok(())
}

/// Read a table in file order, and return the input after its last row.
pub fn visit<R: Read>(
    input: R,
    fence: &Fence<'_>,
    mut row: impl FnMut(Row<'_>) -> Result<()>,
) -> Result<R> {
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(input);
    if reader.headers()? != COLUMNS.as_slice() {
        bail!("invalid columns in a unique fragment table");
    }
    let mut record = csv::StringRecord::new();
    while reader.read_record(&mut record)? {
        fence.check()?;
        let count = |at: usize| {
            record[at]
                .parse()
                .with_context(|| format!("invalid {} of gene '{}'", COLUMNS[at], &record[0]))
        };
        row((&record[0], [count(1)?, count(2)?]))?;
    }
    Ok(reader.into_inner())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tables_read_back_and_reject_other_columns_and_values() -> Result<()> {
        let fence = Fence::never();
        let rows = [("G1", [0, u64::MAX]), ("G2_PAR_Y", [7, 1])];
        let mut table = Vec::new();
        write(&mut table, rows, &fence)?;
        assert_eq!(
            String::from_utf8(table.clone())?,
            format!(
                "gene_id\tunique_forward\tunique_reverse\nG1\t0\t{}\nG2_PAR_Y\t7\t1\n",
                u64::MAX
            )
        );
        let mut read = Vec::new();
        visit(table.as_slice(), &fence, |(gene, counts)| {
            read.push((gene.to_owned(), counts));
            Ok(())
        })?;
        assert_eq!(read, rows.map(|(gene, counts)| (gene.to_owned(), counts)));
        for bad in [
            "gene_id\tunique_reverse\tunique_forward\nG1\t1\t2\n",
            "gene_id\tunique_forward\tunique_reverse\nG1\t1.5\t2\n",
            "gene_id\tunique_forward\tunique_reverse\nG1\t1\n",
        ] {
            assert!(visit(bad.as_bytes(), &fence, |_| Ok(())).is_err(), "{bad}");
        }
        Ok(())
    }
}
