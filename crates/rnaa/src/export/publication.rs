//! Bounded table writing and no-replacement publication.
use super::{ExportFormat, inspection::Selected};
use anyhow::{Context, Result, bail};
use rnaa_formats::delimited::Tables;
use rnaa_runtime::{
    file_identity::same_observation,
    json::{Layout, encode_checked},
    metrics::{self, Counter},
};
use rnaa_stages::analysis_tables::{self, TableFormat};
use rnaa_storage::{
    Fence,
    error::Condition,
    util::{ByteDigest, HashingWriter, OutputBudget},
};
use std::{fs::File, io::Write, path::Path};

pub(super) fn publish(
    db: &rnaa_storage::Database,
    source: &Path,
    destination: &Path,
    fence: &Fence<'_>,
    complete: impl FnOnce(&rnaa_storage::Database) -> Result<()>,
) -> Result<()> {
    fence.check_now()?;
    let mut renamed = false;
    let result = db.atomic(|transaction| {
        fence.check_now()?;
        transaction.check_job_now()?;
        rename_exclusive(source, destination)?;
        renamed = true;
        complete(transaction)
    });
    if let Err(error) = result {
        if renamed {
            rename_exclusive(destination, source).with_context(|| {
                format!(
                    "export finalization failed ({error:#}); complete output may remain at {}",
                    destination.display()
                )
            })?;
        }
        return Err(error);
    }
    Ok(())
}

pub(super) fn write_json(
    path: &Path,
    value: &impl serde::Serialize,
    limit: u64,
    fence: &Fence<'_>,
) -> Result<ByteDigest> {
    let maximum = limit
        .checked_sub(1)
        .context("export JSON has no space for its final newline")?;
    let file = HashingWriter::new(File::create_new(path)?);
    let (mut output, _) = encode_checked(file, value, Some(maximum), Layout::Pretty, fence)?;
    output.write_all(b"\n")?;
    sync_output(path, output)
}

fn sync_output(path: &Path, output: HashingWriter<File>) -> Result<ByteDigest> {
    let (file, digest) = output.finish();
    file.sync_all()?;
    let written = file.metadata()?;
    let named = path.symlink_metadata()?;
    if written.len() != digest.bytes || !same_observation(&written, &named) {
        return Err(Condition::InputChanged.with_message(format_args!(
            "staged export changed while writing: {}",
            path.display()
        )));
    }
    metrics::add(Counter::Sha256Bytes, digest.bytes);
    metrics::add_digest_bytes(path, digest.bytes);
    Ok(digest)
}

pub(super) fn output_limit(format: TableFormat, decoded_bytes: u64) -> Result<u64> {
    // Uncompressed native f64 arrays can expand to >300 decimal characters per
    // value. Keep the cap independent of the observed values and cover escaping.
    decoded_bytes
        .checked_mul(if format.has_numeric_columns() { 64 } else { 4 })
        .and_then(|bytes| bytes.checked_add(64 * 1024))
        .context("export output limit overflow")
}
#[derive(Clone, Copy, serde::Serialize)]
pub(super) enum Projection {
    Table {
        annotated: bool,
    },
    Provenance,
    /// AnnData file of a native sample matrix (annotations included).
    H5ad,
}

impl Projection {
    pub(super) fn for_table(table: TableFormat, format: ExportFormat) -> Self {
        if matches!(format, ExportFormat::H5ad) {
            Self::H5ad
        } else {
            Self::Table {
                annotated: table.has_annotations(),
            }
        }
    }
}

#[derive(Debug)]
pub(super) struct WrittenTable {
    pub rows: Option<u64>,
    pub columns: Option<u64>,
    pub primary: ByteDigest,
    pub annotated: Option<ByteDigest>,
}

pub(super) fn write(
    file: &Selected,
    (target, annotated): (&Path, Option<&Path>),
    delimiter: u8,
    fence: &Fence<'_>,
) -> Result<WrittenTable> {
    let &Selected {
        ref source,
        projection,
        format,
        limit,
        ..
    } = file;
    let provenance = file.is_provenance();
    let native =
        !provenance && (matches!(projection, Projection::H5ad) || format.has_numeric_columns());
    let input = (!native)
        .then(|| analysis_tables::TextTableReader::open(source, fence))
        .transpose()?;
    let mut file = HashingWriter::new(File::create_new(target)?);
    let mut annotated_file = annotated
        .map(File::create_new)
        .transpose()?
        .map(HashingWriter::new);
    let mut output = OutputBudget::new(limit, "export").writer_fenced(&mut file, fence);
    let (rows, columns) = if let Some(mut input) = input {
        if provenance {
            std::io::copy(&mut input, &mut output)?;
            input.finish()?;
            (None, None)
        } else {
            let mut reader = csv::ReaderBuilder::new()
                .delimiter(b'\t')
                .has_headers(false)
                .from_reader(input);
            let mut writer = csv::WriterBuilder::new()
                .delimiter(delimiter)
                .has_headers(false)
                .from_writer(&mut output);
            let mut records = 0_u64;
            let mut columns = None;
            let mut row = csv::ByteRecord::new();
            while reader.read_byte_record(&mut row)? {
                fence.check()?;
                columns.get_or_insert(row.len() as u64);
                writer.write_byte_record(&row)?;
                records = records
                    .checked_add(1)
                    .context("export row count overflow")?;
            }
            reader.into_inner().finish()?;
            writer.flush()?;
            if records == 0 {
                bail!("cannot export an empty table: {}", source.path);
            }
            (Some(records - 1), columns)
        }
    } else if matches!(projection, Projection::H5ad) {
        let (rows, columns) = analysis_tables::export_h5ad(source, &mut output, fence)?;
        (Some(rows), Some(columns))
    } else if matches!(format, TableFormat::Matrix { .. } | TableFormat::Table(_)) {
        let mut annotated_output = annotated_file
            .as_mut()
            .map(|file| OutputBudget::new(limit, "export").writer_fenced(file, fence));
        let outputs = match &mut annotated_output {
            Some(annotated) => Tables::both(&mut output, annotated, delimiter),
            None => Tables::single(&mut output, delimiter, false),
        };
        let (rows, columns) = analysis_tables::export_hdf5(source, outputs, fence)?;
        (Some(rows), Some(columns))
    } else {
        let rows = rnaa_stages::abundance::export_hdf5(source, &mut output, delimiter, fence)?;
        (Some(rows), Some(5))
    };
    output.flush()?;
    let primary = sync_output(target, file)?;
    let annotated = annotated
        .zip(annotated_file)
        .map(|(path, writer)| sync_output(path, writer))
        .transpose()?;
    fence.poll()?;
    Ok(WrittenTable {
        rows,
        columns,
        primary,
        annotated,
    })
}

#[cfg(any(target_os = "macos", target_os = "linux"))]
pub(super) fn rename_exclusive(source: &Path, destination: &Path) -> Result<()> {
    rnaa_storage::filesystem::rename_no_replace(source, destination)
        .context("cannot publish export without replacement")
}

#[cfg(not(any(target_os = "macos", target_os = "linux")))]
pub(super) fn rename_exclusive(_source: &Path, _destination: &Path) -> Result<()> {
    bail!("atomic export publication is supported on macOS and Linux")
}

#[cfg(test)]
mod tests;
