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
fn native_sparse_edges_export_quoted_records_without_changing_fields() -> Result<()> {
    use rnaa_formats::edge_h5::{EdgePlan, EdgeWriter};
    use rnaa_stages::analysis_tables::inspect_edge_projection;
    use std::io::Read;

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
    let mut tsv = b"gene_a\tgene_b\tr\tp_value\tq_value\n".to_vec();
    for _ in 0..10_000 {
        tsv.extend_from_slice(b"\"gene\nA\"\tB\t0.5000\tNaN\t-1e-20\n");
    }
    let long_id = vec![b'A'; 160 * 1024];
    tsv.extend_from_slice(b"\"gene\n");
    tsv.extend_from_slice(&long_id);
    tsv.extend_from_slice(b"\"\tB\t0.5000\tNaN\t-1e-20\n");
    let fence = Fence::never();
    let mut writer = EdgeWriter::create(&compressed, EdgePlan::new(tsv.len() as u64)?, &fence)?;
    writer.write_all(&tsv)?;
    writer.finish()?;

    let source = ManifestArtifact::snapshot("CORR_EDGES", &compressed)?;
    let projection = inspect_edge_projection(&source, &fence)?;
    let decoded = projection.decoded_bytes;
    assert_eq!(decoded, tsv.len() as u64);
    assert!(projection.record_memory >= long_id.len() as u64 * 8);
    assert!(projection.record_memory < decoded * 4);
    let format = TableFormat::for_artifact(&source);
    assert!(decoded > output_limit(format, source.bytes)?);
    let expected = records(tsv.as_slice(), b'\t')?;
    for &delimiter in b"\t," {
        let actual = temp.path().join(format!("actual-{delimiter}"));
        let limit = output_limit(format, decoded)?;
        let written = write(&table(&source, limit), (&actual, None), delimiter, &fence)?;
        assert_eq!((written.rows, written.columns), (Some(10_001), Some(5)));
        assert_eq!(written.primary.bytes, fs::metadata(&actual)?.len());
        assert_eq!(
            written.primary.sha256,
            rnaa_storage::util::file_checksum::<rnaa_storage::util::Sha256>(&actual)?
        );
        assert_eq!(records(fs::File::open(actual)?, delimiter)?, expected);
    }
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
        rnaa_storage::util::file_checksum::<rnaa_storage::util::Sha256>(&complete)?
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
    let db = rnaa_storage::Database::create(temp.path(), &rnaa_storage::ProjectConfig::default())?;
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
fn enrichment_table_conversion_preserves_quoted_fields_and_enforces_output_budget() -> Result<()> {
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
    let db = rnaa_storage::Database::create(temp.path(), &rnaa_storage::ProjectConfig::default())?;
    let mut lease = JobLease::try_acquire(&db, rnaa_storage::jobs::JobStage::Export, None, &[])?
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
        let lease = JobLease::try_acquire(&db, rnaa_storage::jobs::JobStage::Export, None, &[])?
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
    let db = rnaa_storage::Database::create(temp.path(), &rnaa_storage::ProjectConfig::default())?;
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
