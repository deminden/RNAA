use std::collections::BTreeSet;
use std::io::Read;

use anyhow::{Context, Result};
use csv::ReaderBuilder;
use rnaa_runtime::{
    Fence,
    error::{Condition, tag},
};

#[cfg(any(test, feature = "test-support"))]
pub mod fixture;

/// Open a TSV reader and decode its sample axis. Callers supply any input bounds.
pub fn matrix_tsv<R: Read>(input: R, fence: &Fence<'_>) -> Result<(csv::Reader<R>, Vec<String>)> {
    let mut reader = ReaderBuilder::new()
        .delimiter(b'\t')
        .buffer_capacity(64 * 1024)
        .from_reader(input);
    let samples: Vec<_> = reader
        .headers()
        .map_err(matrix_csv_error)?
        .iter()
        .skip(1)
        .map(str::to_owned)
        .collect();
    validate_axis_ids(&samples, "sample", fence)?;
    Ok((reader, samples))
}

/// Append a validated TSV row to a caller's buffer and return the borrowed gene ID.
/// The output length is preserved on error.
pub fn append_matrix_row<'a>(
    record: &'a csv::StringRecord,
    samples: usize,
    output: &mut Vec<f64>,
    fence: &Fence<'_>,
) -> Result<&'a str> {
    fence.check()?;
    let invalid = || {
        Condition::InvalidInput.with_message(
            "matrix IDs must be nonempty and values finite with matching sample dimensions",
        )
    };
    let gene = record
        .get(0)
        .filter(|id| !id.trim().is_empty())
        .ok_or_else(invalid)?;
    if record.len().checked_sub(1) != Some(samples) {
        return Err(invalid());
    }
    let len = output.len();
    let result = (|| {
        let mut unchecked = 0;
        for field in record.iter().skip(1) {
            unchecked += field.len().max(8);
            if unchecked >= 64 * 1024 {
                fence.poll()?;
                unchecked = 0;
            }
            let value = parse_matrix_value(field)?;
            if !value.is_finite() {
                return Err(invalid());
            }
            output.push(value);
        }
        Ok(gene)
    })();
    if result.is_err() {
        output.truncate(len);
    }
    result
}

/// Preserve errors from a fenced reader and classify malformed TSV records.
pub fn matrix_csv_error(error: csv::Error) -> anyhow::Error {
    if !error.is_io_error() {
        return tag(error.into(), Condition::InvalidInput);
    }
    let csv::ErrorKind::Io(error) = error.into_kind() else {
        unreachable!("CSV I/O error")
    };
    error.into()
}

fn parse_matrix_value(field: &str) -> Result<f64> {
    field
        .parse::<f64>()
        .with_context(|| format!("failed to parse float '{field}'"))
        .map_err(|error| tag(error, Condition::InvalidInput))
}

pub fn validate_axis_ids(ids: &[String], label: &str, fence: &Fence<'_>) -> Result<()> {
    let invalid = || {
        Condition::InvalidInput.with_message(format_args!(
            "matrix contains duplicate or empty {label} IDs"
        ))
    };
    if ids.is_empty() {
        return Err(invalid());
    }
    validate_unique_ids(ids.iter().map(String::as_str), invalid, fence)
}

pub(crate) fn validate_unique_ids<'a>(
    ids: impl IntoIterator<Item = &'a str>,
    invalid: impl Fn() -> anyhow::Error,
    fence: &Fence<'_>,
) -> Result<()> {
    let mut unique = BTreeSet::new();
    for id in ids {
        if id.len() >= 64 * 1024 {
            fence.poll()?;
        } else {
            fence.check()?;
        }
        if id.trim().is_empty() || !unique.insert(id) {
            return Err(invalid());
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use fixture::{MatrixData, read_matrix_from_reader, write_matrix_tsv};
    use rnaa_runtime::error::condition;
    use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

    #[test]
    fn rejects_nonfinite_values_duplicate_ids_and_wrong_dimensions() {
        for input in [
            "gene_id\tS\nG\tNaN\n",
            "gene_id\tS\tS\nG\t1\t2\n",
            "gene_id\tS\nG\t1\nG\t2\n",
            "gene_id\tS\nG\t1\t2\n",
        ] {
            let error = read_matrix_from_reader(input.as_bytes()).unwrap_err();
            assert_eq!(condition(&error), Some(Condition::InvalidInput));
        }
        let matrix = MatrixData {
            row_ids: vec!["G".into()],
            col_ids: vec!["S".into()],
            values: vec![],
        };
        let temp = tempfile::tempdir().unwrap();
        let path = temp.path().join("matrix.tsv");
        assert!(write_matrix_tsv(&path, &matrix).is_err());
        assert!(!path.exists());
    }

    #[test]
    fn interrupted_or_invalid_row_preserves_the_existing_values() {
        let mut output = vec![7.0];
        let record = csv::StringRecord::from(vec!["gene", "1", "NaN"]);
        let error = append_matrix_row(&record, 2, &mut output, &Fence::never()).unwrap_err();
        assert_eq!(condition(&error), Some(Condition::InvalidInput));
        assert_eq!(output, [7.0]);

        let mut record = csv::StringRecord::from(vec!["wide"]);
        for _ in 0..8192 {
            record.push_field("2");
        }
        let calls = AtomicUsize::new(0);
        let abort = || {
            if calls.fetch_add(1, Relaxed) > 0 {
                return Err(Condition::Cancelled.into());
            }
            Ok(())
        };
        let error =
            append_matrix_row(&record, 8192, &mut output, &Fence::unthrottled(&abort)).unwrap_err();
        assert_eq!(condition(&error), Some(Condition::Cancelled));
        assert_eq!(output, [7.0]);
    }
}
