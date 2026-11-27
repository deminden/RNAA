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
    let mut output = encode_checked(file, value, Some(maximum), Layout::Pretty, fence)?;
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
mod tests {
    use super::*;
    use rnaa_storage::{
        ManifestArtifact,
        error::{Condition, condition},
    };

    fn table(source: &ManifestArtifact, limit: u64) -> Selected {
        let format = TableFormat::for_artifact(source);
        Selected {
            owner: 0,
            source: source.clone(),
            projection: Projection::for_table(format, ExportFormat::Tsv),
            limit,
            format,
        }
    }

    #[test]
    fn export_requires_native_numerical_payloads_and_accepts_current_text_tables() -> Result<()> {
        use crate::export::{Selection, is_native_vst};
        let temp = tempfile::tempdir()?;
        let text = temp.path().join("values.tsv");
        fs::write(&text, "id\tvalue\n")?;
        for (kind, selection) in [
            ("ABUNDANCE_H5", Selection::Transcripts),
            ("DE_TABLE", Selection::De),
            ("CORR_EDGES", Selection::Correlation),
            ("VST", Selection::Vst),
        ] {
            let input = ManifestArtifact::snapshot(kind, &text)?;
            let error = selection
                .selects_file(&input, TableFormat::Text)
                .unwrap_err();
            assert_eq!(condition(&error), Some(Condition::InvalidInput));
        }
        let modules = ManifestArtifact::snapshot("CORR_MODULES", &text)?;
        assert!(Selection::Correlation.selects_file(&modules, TableFormat::Text)?);
        let mut vst = ManifestArtifact::snapshot("VST", &text)?;
        vst.path = "vst.tsv".into();
        assert!(!is_native_vst(&vst));
        vst.path = "vst.h5".into();
        assert!(
            is_native_vst(&vst)
                && Selection::Vst.selects_file(&vst, TableFormat::for_artifact(&vst))?
        );
        Ok(())
    }

    #[test]
    fn native_sparse_edges_project_and_annotate_the_same_quoted_records_as_tsv() -> Result<()> {
        use rnaa_formats::edge_h5::{EdgePlan, EdgeWriter};
        use rnaa_stages::analysis_tables::{TextTableReader, inspect_edge_projection};
        use rnaa_stages::corr::{
            annotate_correlation_with_plan_checked, preflight_correlation_annotations_checked,
        };
        use std::io::{Read, Write};

        fn records(input: impl Read, delimiter: u8) -> Result<Vec<csv::StringRecord>> {
            Ok(csv::ReaderBuilder::new()
                .delimiter(delimiter)
                .has_headers(false)
                .from_reader(input)
                .into_records()
                .collect::<csv::Result<_>>()?)
        }

        let temp = tempfile::tempdir()?;
        let compressed = temp.path().join("edges_topk.h5");
        let plain = temp.path().join("edges_topk.tsv");
        let mut tsv = b"gene_a\tgene_b\tr\tp_value\tq_value\n".to_vec();
        for _ in 0..10_000 {
            tsv.extend_from_slice(b"\"gene\nA\"\tB\t0.5000\tNaN\t-1e-20\n");
        }
        let long_id = vec![b'A'; 160 * 1024];
        tsv.extend_from_slice(b"\"gene\n");
        tsv.extend_from_slice(&long_id);
        tsv.extend_from_slice(b"\"\tB\t0.5000\tNaN\t-1e-20\n");
        fs::write(&plain, &tsv)?;
        let fence = Fence::never();
        let mut writer = EdgeWriter::create(&compressed, EdgePlan::new(tsv.len() as u64)?, &fence)?;
        writer.write_all(&tsv)?;
        writer.finish()?;

        let source = ManifestArtifact::snapshot("CORR_EDGES", &compressed)?;
        let original = ManifestArtifact::snapshot("CORR_EDGES", &plain)?;
        let projection = inspect_edge_projection(&source, &fence)?;
        let decoded = projection.decoded_bytes;
        assert_eq!(decoded, tsv.len() as u64);
        assert!(projection.record_memory >= long_id.len() as u64 * 8);
        assert!(projection.record_memory < decoded * 4);
        let format = TableFormat::for_artifact(&source);
        assert!(decoded > output_limit(format, source.bytes)?);
        for &delimiter in b"\t," {
            let actual = temp.path().join(format!("actual-{delimiter}"));
            let expected = temp.path().join(format!("expected-{delimiter}"));
            let limit = output_limit(format, decoded)?;
            let written = write(&table(&source, limit), (&actual, None), delimiter, &fence)?;
            assert_eq!((written.rows, written.columns), (Some(10_001), Some(5)));
            assert_eq!(written.primary.bytes, fs::metadata(&actual)?.len());
            assert_eq!(
                written.primary.sha256,
                rnaa_storage::util::compute_sha256(&actual)?
            );
            write(
                &table(&original, limit),
                (&expected, None),
                delimiter,
                &fence,
            )?;
            assert_eq!(
                records(fs::File::open(actual)?, delimiter)?,
                records(fs::File::open(expected)?, delimiter)?
            );
        }
        let annotation = temp.path().join("annotation.tsv");
        fs::write(
            &annotation,
            "gene_id\tgene_name\tgene_biotype\nB\tBeta\tother\n",
        )?;
        let annotate = |input: &Path| -> Result<Vec<csv::StringRecord>> {
            let plan = preflight_correlation_annotations_checked(
                std::slice::from_ref(&input.to_owned()),
                &annotation,
                &fence,
            )?
            .context("missing annotation plan")?;
            let outputs = annotate_correlation_with_plan_checked(&plan, &fence)?;
            let output = &outputs[0].1;
            assert_eq!(output.extension(), input.extension());
            let source = ManifestArtifact::snapshot("CORR_EDGES", output)?;
            let mut reader = TextTableReader::open(&source, &fence)?;
            let data = records(&mut reader, b'\t')?;
            reader.finish()?;
            Ok(data)
        };
        assert_eq!(annotate(&compressed)?, annotate(&plain)?);
        Ok(())
    }
    use std::{
        fs,
        sync::atomic::{AtomicBool, AtomicUsize, Ordering::Relaxed},
    };

    #[test]
    fn json_manifest_cannot_exceed_its_reserved_budget() -> Result<()> {
        let temp = tempfile::tempdir()?;
        let value = serde_json::json!({"metadata": "x".repeat(1024)});
        let complete = temp.path().join("complete.json");
        let digest = write_json(&complete, &value, 4096, &Fence::never())?;
        let bytes = fs::read(&complete)?;
        assert_eq!(serde_json::from_slice::<serde_json::Value>(&bytes)?, value);
        assert_eq!(bytes.last(), Some(&b'\n'));
        assert_eq!(digest.bytes, bytes.len() as u64);
        assert_eq!(
            digest.sha256,
            rnaa_storage::util::compute_sha256(&complete)?
        );

        let limited = temp.path().join("limited.json");
        let error = write_json(&limited, &value, 64, &Fence::never()).unwrap_err();
        assert_eq!(condition(&error), Some(Condition::ResourceRefused));
        assert!(fs::metadata(&limited)?.len() <= 64);
        assert!(write_json(&complete, &serde_json::json!({}), 4096, &Fence::never()).is_err());
        assert_eq!(
            serde_json::from_slice::<serde_json::Value>(&fs::read(&complete)?)?,
            value
        );
        Ok(())
    }

    #[test]
    fn json_manifest_checks_cancellation_while_writing() -> Result<()> {
        let temp = tempfile::tempdir()?;
        let value = serde_json::json!({"metadata": "x".repeat(3 * 1024 * 1024)});
        let path = temp.path().join("cancelled.json");
        let error = write_json(
            &path,
            &value,
            4 * 1024 * 1024,
            &Fence::unthrottled(&|| {
                if fs::metadata(&path)?.len() >= 64 * 1024 {
                    return Err(Condition::Cancelled.into());
                }
                Ok(())
            }),
        )
        .unwrap_err();
        assert_eq!(condition(&error), Some(Condition::Cancelled));
        let written = fs::metadata(path)?.len();
        assert!((1..128 * 1024).contains(&written));
        Ok(())
    }

    #[test]
    fn publication_refreshes_cancellation_before_renaming() -> Result<()> {
        let temp = tempfile::tempdir()?;
        let db =
            rnaa_storage::Database::create(temp.path(), &rnaa_storage::ProjectConfig::default())?;
        let staged = temp.path().join("staged");
        let destination = temp.path().join("exported");
        fs::create_dir(&staged)?;
        fs::write(staged.join("table"), "keep")?;
        let cancelled = AtomicBool::new(false);
        let probe = || {
            if cancelled.load(Relaxed) {
                return Err(Condition::Cancelled.into());
            }
            Ok(())
        };
        let fence = Fence::with_interval(&probe, std::time::Duration::from_secs(3600));
        fence.poll()?;
        cancelled.store(true, Relaxed);
        let error = publish(&db, &staged, &destination, &fence, |_| {
            panic!("interrupted export reached completion")
        })
        .unwrap_err();
        assert_eq!(condition(&error), Some(Condition::Cancelled));
        assert!(!destination.exists());
        assert_eq!(fs::read(staged.join("table"))?, b"keep");

        // Cancellation can arrive while the catalog transaction is opening.
        cancelled.store(false, Relaxed);
        let probe = || {
            if cancelled.swap(true, Relaxed) {
                return Err(Condition::Cancelled.into());
            }
            Ok(())
        };
        let error = publish(
            &db,
            &staged,
            &destination,
            &Fence::unthrottled(&probe),
            |_| panic!("interrupted export reached completion"),
        )
        .unwrap_err();
        assert_eq!(condition(&error), Some(Condition::Cancelled));
        assert!(!destination.exists());
        assert_eq!(fs::read(staged.join("table"))?, b"keep");
        Ok(())
    }

    #[test]
    fn enrichment_table_conversion_preserves_quoted_fields_and_enforces_output_budget() -> Result<()>
    {
        let temp = tempfile::tempdir()?;
        let input = temp.path().join("input.tsv");
        fs::write(&input, b"id\tvalue\nrow\t\"comma, and \"\"quote\"\"\"\n")?;
        let source = ManifestArtifact::snapshot("ENRICHMENT_TABLE", &input)?;
        let target = temp.path().join("out.csv");
        let written = write(
            &table(&source, 1024),
            (&target, None),
            b',',
            &Fence::never(),
        )?;
        assert_eq!((written.rows, written.columns), (Some(1), Some(2)));
        let mut reader = csv::Reader::from_path(target)?;
        let row = reader.records().next().context("missing data row")??;
        assert_eq!(&row[1], "comma, and \"quote\"");
        assert!(
            write(
                &table(&source, 3),
                (&temp.path().join("limited.csv"), None),
                b',',
                &rnaa_storage::Fence::never()
            )
            .is_err()
        );
        Ok(())
    }

    #[test]
    fn cancellation_is_checked_during_table_conversion() -> Result<()> {
        let mut data = String::from("id\tvalue\n");
        for index in 0..3000 {
            data.push_str(&format!("{index}\tvalue\n"));
        }
        assert_conversion_cancelled(data.as_bytes(), 1024 * 1024, 2, data.len() as u64)
    }

    fn assert_conversion_cancelled(
        data: &[u8],
        output_limit: u64,
        cancel_at: usize,
        written_limit: u64,
    ) -> Result<()> {
        let temp = tempfile::tempdir()?;
        let input = temp.path().join("input.tsv");
        fs::write(&input, data)?;
        let source = ManifestArtifact::snapshot("TEST", &input)?;
        let checks = AtomicUsize::new(0);
        let target = temp.path().join("staged.csv");
        let error = write(
            &table(&source, output_limit),
            (&target, None),
            b',',
            &Fence::unthrottled(&|| {
                // Initial source verification finishes before the target is created.
                if target.exists() && checks.fetch_add(1, Relaxed) + 1 >= cancel_at {
                    return Err(Condition::Cancelled.into());
                }
                Ok(())
            }),
        )
        .unwrap_err();
        assert_eq!(condition(&error), Some(Condition::Cancelled));
        assert!(fs::metadata(target)?.len() < written_limit);
        assert_eq!(fs::read(input)?, data);
        Ok(())
    }

    #[test]
    fn conversion_rejects_temporary_source_changes_even_after_restoration() -> Result<()> {
        let temp = tempfile::tempdir()?;
        let input = temp.path().join("input.tsv");
        let mut original = String::from("id\tvalue\n");
        for index in 0..3000 {
            original.push_str(&format!("{index}\toriginal\n"));
        }
        let modified = original.replace("original", "modified");
        fs::write(&input, &original)?;
        let source = ManifestArtifact::snapshot("TEST", &input)?;
        let checks = AtomicUsize::new(0);
        let target = temp.path().join("staged.csv");
        let result = write(
            &table(&source, 1024 * 1024),
            (&target, None),
            b',',
            &rnaa_storage::Fence::with_interval(
                &|| {
                    // Change the open input during conversion, then restore its bytes.
                    if target.exists() {
                        match checks.fetch_add(1, Relaxed) + 1 {
                            1 => fs::write(&input, &modified)?,
                            2 => fs::write(&input, &original)?,
                            _ => {}
                        }
                    }
                    Ok(())
                },
                std::time::Duration::ZERO,
            ),
        );
        assert_eq!(
            condition(&result.unwrap_err()),
            Some(Condition::InputChanged)
        );
        assert!(source.matches_file()?);
        Ok(())
    }

    #[test]
    fn cancellation_interrupts_parsing_inside_one_large_quoted_record() -> Result<()> {
        let mut data = b"id\tvalue\nrow\t\"".to_vec();
        data.extend(std::iter::repeat_n(b'x', 4 * 1024 * 1024));
        data.extend_from_slice(b"\"\n");
        assert_conversion_cancelled(&data, 8 * 1024 * 1024, 5, 1024 * 1024)
    }

    #[test]
    fn cancellation_interrupts_serialization_inside_one_large_escaped_record() -> Result<()> {
        let mut output = Vec::new();
        // A CSV writer must consult the underlying stream while escaping a row;
        // checking only between complete records leaves this work uninterrupted.
        let cancelled = AtomicBool::new(false);
        let probe = || {
            if cancelled.load(Relaxed) {
                return Err(Condition::Cancelled.into());
            }
            Ok(())
        };
        let fence = Fence::unthrottled(&probe);
        {
            let budget = OutputBudget::new(8 * 1024 * 1024, "export");
            let mut writer =
                csv::WriterBuilder::new().from_writer(budget.writer_fenced(&mut output, &fence));
            writer.write_record(["id", "value"])?;
            writer.flush()?;
            cancelled.store(true, Relaxed);
            let error = writer
                .write_record(["row", &"\"".repeat(2 * 1024 * 1024)])
                .unwrap_err();
            assert_eq!(condition(&error.into()), Some(Condition::Cancelled));
        }
        assert!(output.len() <= 2 * 64 * 1024);
        Ok(())
    }

    #[cfg(any(target_os = "macos", target_os = "linux"))]
    #[test]
    fn exclusive_publication_never_replaces_an_existing_directory() -> Result<()> {
        let temp = tempfile::tempdir()?;
        let source = temp.path().join("source");
        let destination = temp.path().join("destination");
        fs::create_dir(&source)?;
        fs::create_dir(&destination)?;
        fs::write(source.join("new"), b"new")?;
        fs::write(destination.join("old"), b"old")?;
        assert!(rename_exclusive(&source, &destination).is_err());
        assert_eq!(fs::read(source.join("new"))?, b"new");
        assert_eq!(fs::read(destination.join("old"))?, b"old");
        Ok(())
    }

    #[cfg(any(target_os = "macos", target_os = "linux"))]
    #[test]
    fn failed_database_finalization_restores_the_staged_directory() -> Result<()> {
        use rnaa_storage::jobs::{JobLease, JobOutcome};
        let temp = tempfile::tempdir()?;
        let db =
            rnaa_storage::Database::create(temp.path(), &rnaa_storage::ProjectConfig::default())?;
        let mut lease =
            JobLease::try_acquire(&db, rnaa_storage::jobs::JobStage::Export, None, &[])?
                .context("missing lease")?;
        let source = temp.path().join("staged");
        let destination = temp.path().join("published");
        fs::create_dir(&source)?;
        fs::write(source.join("result"), b"content")?;
        let result = publish(
            &lease.database(),
            &source,
            &destination,
            &Fence::never(),
            |_| bail!("injected transaction failure"),
        );
        assert!(result.is_err());
        assert!(!destination.exists());
        assert_eq!(fs::read(source.join("result"))?, b"content");
        lease.finish(JobOutcome::Failed, Some("injected"))?;
        Ok(())
    }

    #[cfg(any(target_os = "macos", target_os = "linux"))]
    #[test]
    fn process_exit_after_rename_rolls_back_job_completion() -> Result<()> {
        use rnaa_storage::jobs::{JobLease, JobOutcome};
        const CHILD_ROOT: &str = "RNAA_TEST_PUBLICATION_CRASH_ROOT";
        if let Some(root) = std::env::var_os(CHILD_ROOT) {
            let root = std::path::PathBuf::from(root);
            let db = rnaa_storage::Database::open(&root)?;
            let lease =
                JobLease::try_acquire(&db, rnaa_storage::jobs::JobStage::Export, None, &[])?
                    .context("missing lease")?;
            let source = root.join("staged");
            fs::create_dir(&source)?;
            fs::write(source.join("result"), b"content")?;
            publish(
                &lease.database(),
                &source,
                &root.join("published"),
                &Fence::never(),
                |transaction| {
                    transaction.complete_owned_job(JobOutcome::Succeeded, None)?;
                    std::process::exit(73);
                },
            )?;
            unreachable!();
        }
        let temp = tempfile::tempdir()?;
        let db =
            rnaa_storage::Database::create(temp.path(), &rnaa_storage::ProjectConfig::default())?;
        let status = std::process::Command::new(std::env::current_exe()?)
            .arg("--exact")
            .arg("export::publication::tests::process_exit_after_rename_rolls_back_job_completion")
            .env(CHILD_ROOT, temp.path())
            .status()?;
        assert_eq!(status.code(), Some(73));
        assert!(!temp.path().join("staged").exists());
        assert_eq!(fs::read(temp.path().join("published/result"))?, b"content");
        let attempts = db.list_job_attempts(10)?;
        assert_eq!(attempts.len(), 1);
        assert_eq!(attempts[0].stage, rnaa_storage::jobs::JobStage::Export);
        assert_eq!(attempts[0].state, "RUNNING");
        Ok(())
    }
}
