use super::*;
use rnaa_storage::error::condition;

fn sample_plan(path: &Path, design: &str) -> Result<SamplePlan> {
    SamplePlan::from_reader_with_metadata_checked(
        std::fs::File::open(path)?,
        design,
        &[],
        &MetadataConfig::default(),
        &Fence::never(),
    )
}

#[test]
fn groups_runs_in_deterministic_sample_order_and_preserves_membership() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let path = dir.path().join("metadata.tsv");
    std::fs::write(
        &path,
        "run_accession\tsample_accession\tbiological_sample_id\tidentity_source\tcondition\tbatch\tlane\nR2\tBIO1\t BIO1 \tsample_accession\tA\tB1\t2\nR3\tbio2\t\t\tB\tB1\t1\nR1\tBIO1\t\t\tA\tB1\t1\nR4\tBIO1\t\t\tA\tB1\t2\n",
    )?;
    let plan = sample_plan(&path, "~ batch + condition")?;
    assert_eq!(plan.sample_ids(), ["BIO1", "BIO2"]);
    assert_eq!(plan.samples[0].runs, ["R1", "R2", "R4"]);
    assert_eq!(
        plan.samples[0].identity_source,
        IdentitySource::SampleAccession
    );
    assert_eq!(plan.samples[0].metadata["lane"], "");
    assert_eq!(plan.samples[0].metadata["condition"], "A");
    let output = dir.path().join("sample_metadata.tsv");
    plan.write_sheet_checked(&output, None, &Fence::never())?;
    let text = std::fs::read_to_string(output)?;
    assert!(text.contains("sample_id\tbiological_sample_id\tidentity_source\trun_accessions"));
    let encoded = serde_json::to_vec(&plan)?;
    assert_eq!(plan, serde_json::from_slice::<SamplePlan>(&encoded)?);
    Ok(())
}

#[test]
fn conflicting_model_values_and_single_biological_samples_are_rejected() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let path = dir.path().join("metadata.tsv");
    std::fs::write(
        &path,
        "run_accession\tsample_accession\tcondition\nR1\tBIO1\tA\nR2\tBIO1\tB\nR3\tBIO2\tB\n",
    )?;
    let error = sample_plan(&path, "~ condition").unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InvalidInput));
    std::fs::write(
        &path,
        "run_accession\tsample_accession\tcondition\nR1\tBIO1\tA\nR2\tBIO1\tA\n",
    )?;
    let error = sample_plan(&path, "~ condition").unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InvalidInput));
    Ok(())
}

#[test]
fn duplicate_rows_headers_and_identity_covariates_are_rejected() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let path = dir.path().join("metadata.tsv");
    for text in [
        "run_accession\tcondition\tcondition\nR1\tA\tB\n",
        "run_accession\tcondition\nR1\tA\nR1\tB\n",
    ] {
        std::fs::write(&path, text)?;
        assert!(sample_plan(&path, "~ condition").is_err());
    }
    std::fs::write(&path, "run_accession\tcondition\nR1\tA\nR2\tB\n")?;
    assert!(sample_plan(&path, "~ run_accession").is_err());
    let plan = sample_plan(&path, "~ condition")?;
    assert_eq!(plan.samples[0].identity_source, IdentitySource::RunFallback);
    Ok(())
}

#[test]
fn typed_numeric_values_agree_across_technical_runs_without_merging_factor_labels() -> Result<()> {
    use rnaa_analysis::metadata::{ColumnSpec, ColumnType, MetadataConfig};
    let dir = tempfile::tempdir()?;
    let path = dir.path().join("metadata.tsv");
    std::fs::write(
        &path,
        "run_accession\tsample_accession\tage\tcondition\nR1\tBIO1\t21\t01\nR2\tBIO1\t21.0\t01\nR3\tBIO2\t22\t1\n",
    )?;
    let mut schema = MetadataConfig::default();
    schema
        .columns
        .insert("age".into(), ColumnSpec::new(ColumnType::Numeric));
    let plan = SamplePlan::from_reader_with_metadata_checked(
        std::fs::File::open(&path)?,
        "~ age + condition",
        &[],
        &schema,
        &Fence::never(),
    )?;
    assert_eq!(plan.samples[0].metadata["age"], "21");
    assert_eq!(plan.samples[0].metadata["condition"], "01");
    assert_eq!(plan.samples[1].metadata["condition"], "1");
    Ok(())
}

#[test]
fn streamed_sample_metadata_preserves_bytes_and_refuses_caps_or_cancellation_atomically()
-> Result<()> {
    let root = tempfile::tempdir()?;
    let source = root.path().join("runs.tsv");
    std::fs::write(
        &source,
        "run_accession\tsample_accession\tcondition\tnote\nR1\tS1\tA\t\"quoted\tvalue\"\nR2\tS2\tB\t\"two\nlines\"\n",
    )?;
    let plan = sample_plan(&source, "~ condition")?;
    let reference = concat!(
        "sample_id\tbiological_sample_id\tidentity_source\trun_accessions\tcondition\tnote\tsample_accession\n",
        "S1\tS1\tsample_accession\t\"[\"\"R1\"\"]\"\tA\t\"quoted\tvalue\"\tS1\n",
        "S2\tS2\tsample_accession\t\"[\"\"R2\"\"]\"\tB\t\"two\nlines\"\tS2\n",
    ).as_bytes();
    let destination = root.path().join("sample_metadata.tsv");
    std::fs::write(&destination, "previous")?;
    assert!(
        plan.write_sheet_checked(
            &destination,
            Some(reference.len() as u64 - 1),
            &Fence::never()
        )
        .is_err()
    );
    assert_eq!(std::fs::read(&destination)?, b"previous");
    let original_entries = std::fs::read_dir(root.path())?.count();
    let probe = || {
        if std::fs::read_dir(root.path())?.count() != original_entries {
            return Err(Condition::Cancelled.with_message("cancelled before metadata replacement"));
        }
        Ok(())
    };
    let fence = Fence::with_interval(&probe, std::time::Duration::from_secs(3600));
    fence.poll()?;
    let error = plan
        .write_sheet_checked(&destination, None, &fence)
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    assert_eq!(std::fs::read(&destination)?, b"previous");
    assert_eq!(std::fs::read_dir(root.path())?.count(), original_entries);
    plan.write_sheet_checked(&destination, Some(reference.len() as u64), &Fence::never())?;
    assert_eq!(std::fs::read(&destination)?, reference);
    Ok(())
}
