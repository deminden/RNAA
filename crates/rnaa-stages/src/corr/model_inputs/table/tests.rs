use super::*;
use anyhow::bail;
use rnaa_storage::error::condition;
use std::{fs, io};

#[test]
fn written_metadata_plan_checks_shape_and_rejects_a_same_size_edit_to_its_copy() -> Result<()> {
    let root = tempfile::tempdir()?;
    let sheet = root.path().join("filtered.tsv");
    let fence = &Fence::never();
    let bytes = b"run_accession\tcondition\tnote\nR1\tA\t\"one\ttwo\"\nR2\tB\t\"line\nsecond\"\n";
    let written =
        MetadataInputPlan::publish_table(&sheet, Some(bytes.len() as u64), fence, |output| {
            for bytes in bytes.chunks(3) {
                output.write_all(bytes)?;
            }
            Ok(())
        })?;
    assert_eq!(
        written,
        MetadataInputPlan::capture_checked(&sheet, None, fence)?
    );
    let target = root.path().join("copy.tsv");
    let copied = written.source().copy_to(&target, fence)?;
    let relocated = written.for_copy(&copied)?;
    let mut changed = *bytes;
    changed[0] = b'R';
    fs::write(&target, changed)?;
    let error = relocated
        .with_reader_checked(fence, |input| Ok(io::copy(input, &mut io::sink())?))
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    Ok(())
}

#[test]
fn metadata_shape_plan_preserves_quoted_bom_and_crlf_inputs() -> Result<()> {
    let root = tempfile::tempdir()?;
    let sheet = root.path().join("runs.tsv");
    fs::write(
        &sheet,
        "\u{feff}run_accession\tsample_accession\tcondition\tnote\r\nR1\tS1\tA\t\"embedded\tseparator\"\r\nR2\tS2\tB\t\"two\r\nlines\"\r\n",
    )?;
    let plan = MetadataInputPlan::capture_checked(&sheet, None, &Fence::never())?;
    let current = plan.sample_plan_checked(
        "~ condition",
        &[],
        &MetadataConfig::default(),
        &Fence::never(),
    )?;
    assert_eq!(current.sample_ids(), ["S1", "S2"]);
    assert_eq!(current.samples[0].runs, ["R1"]);
    assert_eq!(current.samples[1].runs, ["R2"]);
    assert_eq!(current.samples[0].metadata["note"], "embedded\tseparator");
    assert_eq!(current.samples[1].metadata["note"], "two\r\nlines");
    assert!(
        MetadataInputPlan::capture_checked(&sheet, Some(plan.source().bytes - 1), &Fence::never())
            .is_err()
    );
    assert!(
        plan.sample_plan_checked(
            "~ condition",
            &[],
            &MetadataConfig::default(),
            &Fence::new(&|| bail!("cancelled"))
        )
        .is_err()
    );
    Ok(())
}

#[test]
fn long_column_names_are_charged_for_each_retained_row() -> Result<()> {
    let root = tempfile::tempdir()?;
    let sheet = root.path().join("runs.tsv");
    let rows = (0..128)
        .map(|i| format!("R{i}\tA\tx\n"))
        .collect::<String>();
    fs::write(&sheet, format!("run_accession\tcondition\tnote\n{rows}"))?;
    let short = MetadataInputPlan::capture_checked(&sheet, None, &Fence::never())?;
    fs::write(
        &sheet,
        format!(
            "run_accession\tcondition\t{}\n{rows}",
            "n".repeat(64 * 1024)
        ),
    )?;
    let long = MetadataInputPlan::capture_checked(&sheet, None, &Fence::never())?;
    assert!(long.memory_bytes() > 128 * 64 * 1024 * 16);
    assert!(long.source().bytes < 70 * 1024);
    assert!(long.memory_bytes() > short.memory_bytes());
    Ok(())
}

#[test]
fn consumed_metadata_refuses_same_size_shape_changes_and_matrix_header_rewrites() -> Result<()> {
    let root = tempfile::tempdir()?;
    let sheet = root.path().join("runs.tsv");
    let original = format!(
        "run_accession\tcondition\tnote\nR1\tA\t{}\nR2\tB\t{}\n",
        "x".repeat(100),
        "y".repeat(100)
    );
    fs::write(&sheet, &original)?;
    let plan = MetadataInputPlan::capture_checked(&sheet, None, &Fence::never())?;
    let reshaped = format!(
        "run_accession\tcondition\tnote\nR1\tA\t{}\nR2\tB\ty\n",
        "x".repeat(199)
    );
    assert_eq!(original.len(), reshaped.len());
    fs::write(&sheet, &reshaped)?;
    let error = plan
        .with_reader_checked(&Fence::never(), |input| {
            io::copy(input, &mut io::sink())?;
            Ok(())
        })
        .unwrap_err();
    assert_eq!(
        condition(&error),
        Some(Condition::InputChanged),
        "{error:#}"
    );
    fs::write(&sheet, &original)?;
    assert!(
        plan.sample_plan_checked(
            "~ condition",
            &[],
            &MetadataConfig::default(),
            &Fence::never()
        )
        .is_ok()
    );
    let matrix = root.path().join("matrix.tsv");
    fs::write(&matrix, "gene_id\tR1\tR2\ng1\t1\t2\n")?;
    let header = CorrelationHeaderPlan::capture_checked(&matrix, &Fence::never())?;
    fs::write(&matrix, "gene_id\tR1\tR3\ng1\t1\t2\n")?;
    let error = header
        .samples(header.memory_bytes(), &Fence::never())
        .unwrap_err();
    assert_eq!(
        condition(&error),
        Some(Condition::InputChanged),
        "{error:#}"
    );
    Ok(())
}

#[test]
fn metadata_output_bounds_allow_numeric_decimal_expansion_beyond_source_multiples() -> Result<()> {
    use rnaa_storage::metadata::{ColumnSpec, ColumnType};
    let root = tempfile::tempdir()?;
    let sheet = root.path().join("tiny_numbers.tsv");
    let mut schema = MetadataConfig::default();
    let mut header = "run_accession".to_string();
    let mut row = String::new();
    for i in 0..64 {
        header.push_str(&format!("\tv{i}"));
        row.push_str("\t1e-300");
        schema
            .columns
            .insert(format!("v{i}"), ColumnSpec::new(ColumnType::Numeric));
    }
    fs::write(&sheet, format!("{header}\nR1{row}\nR2{row}\n"))?;
    let input = MetadataInputPlan::capture_checked(&sheet, None, &Fence::never())?;
    let grouped = input.sample_plan_checked("~ .", &[], &schema, &Fence::never())?;
    let output = root.path().join("grouped.tsv");
    grouped.write_sheet_checked(&output, Some(input.output_bytes()), &Fence::never())?;
    assert!(fs::metadata(output)?.len() > input.source().bytes * 16);
    Ok(())
}
