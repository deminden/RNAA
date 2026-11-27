use super::*;
use crate::analysis_request::metadata::prepare_de;
use rnaa_storage::{
    ContrastSpec, ManifestArtifact,
    error::condition,
    fingerprint::StageRequest,
    metadata::{ColumnSpec, ColumnType},
};
use std::fs;

fn sheet(path: &Path, decimal: bool, note: &str) -> Result<()> {
    let mut text = "run_accession\tcondition\tage\tnotes\tread1_path\n".to_owned();
    for i in 0..8 {
        text.push_str(&format!(
            "R{i}\t{}\t{}{}\t{note}\t/{note}/read{i}\n",
            if i < 4 { "A" } else { "B" },
            20 + i % 4,
            if decimal { ".0" } else { "" }
        ));
    }
    fs::write(path, text)?;
    Ok(())
}
fn config() -> ProjectConfig {
    let mut config = ProjectConfig::default();
    config.deseq2.design = "~ age + condition".into();
    config
        .metadata
        .columns
        .insert("age".into(), ColumnSpec::new(ColumnType::Numeric));
    config
}
fn request(path: &Path, config: &ProjectConfig) -> Result<AnalysisRequest<DeOptions>> {
    let contrasts = vec![ContrastSpec::new(
        None,
        "condition".into(),
        "B".into(),
        "A".into(),
    )];
    let input = MetadataInputPlan::capture_checked(path, None, &Fence::never())?;
    let (plan, design_contract) = prepare_de(
        &input,
        &config.deseq2.design,
        &contrasts,
        config,
        &Fence::never(),
    )?;
    Ok(AnalysisRequest {
        request: StageRequest::new(
            "deseq2",
            crate::deseq2::DE_ALGORITHM_VERSION,
            DeOptions::for_design(
                &config.deseq2,
                contrasts,
                plan.sample_ids(),
                &plan,
                design_contract,
            ),
        ),
        inputs: vec![input.source().with_kind("SAMPLESHEET")],
        policy: None,
        observations: vec![],
    })
}
#[test]
fn equivalent_science_writes_current_schema_and_source_metadata_like_fresh_preparation()
-> Result<()> {
    let root = tempfile::tempdir()?;
    let old_path = root.path().join("producer.tsv");
    let path = root.path().join("consumer.tsv");
    let mut config = config();
    sheet(&old_path, false, "producer")?;
    let producer = request(&old_path, &config)?;
    sheet(&path, true, "consumer")?;
    config.metadata.minimum_replicates = 3;
    config
        .metadata
        .columns
        .insert("notes".into(), ColumnSpec::new(ColumnType::Ignore));
    let current = request(&path, &config)?;
    assert_eq!(producer.request.digest()?, current.request.digest()?);
    assert_ne!(producer.inputs, current.inputs);
    let plan = MetadataInputPlan::capture_checked(&path, None, &Fence::never())?;
    let output = root.path().join("new-generation");
    fs::create_dir(&output)?;
    let local = current.write_reused_metadata_checked(
        &plan,
        &config,
        &output,
        1024 * 1024,
        &Fence::never(),
    )?;
    let (headers, rows) = local.model_table_checked(&Fence::never())?;
    let fresh = crate::design::PreparedDesign::prepare(
        &headers,
        &rows,
        &local.sample_ids(),
        &config.deseq2.design,
        &config.metadata,
        crate::design::DesignFit::DifferentialExpression(&current.request.parameters.contrasts),
        &Fence::never(),
    )?;
    let reused: serde_json::Value =
        serde_json::from_reader(fs::File::open(output.join("model_design.json"))?)?;
    assert_eq!(reused, serde_json::to_value(&fresh.contract)?);
    let mut table = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(output.join("sample_metadata.tsv"))?;
    let header = table.headers()?.clone();
    let notes = header.iter().position(|v| v == "notes").unwrap();
    let reads = header.iter().position(|v| v == "read1_path").unwrap();
    let records = table
        .records()
        .collect::<std::result::Result<Vec<_>, _>>()?;
    assert_eq!(records.len(), 8);
    for record in records {
        assert_eq!(&record[notes], "consumer");
        assert!(record[reads].starts_with("/consumer/"));
    }
    let error = producer
        .write_reused_metadata_checked(&plan, &config, &output, 1024 * 1024, &Fence::never())
        .unwrap_err();
    assert_eq!(
        condition(&error),
        Some(Condition::InputChanged),
        "scientific equality cannot substitute a foreign physical witness"
    );
    Ok(())
}

#[test]
fn stale_tables_settings_replication_caps_and_cancellation_fail_before_metadata_replacement()
-> Result<()> {
    for failure in [
        "source",
        "fresh-plan",
        "membership",
        "values",
        "setting",
        "replication",
        "cap",
        "cancel",
    ] {
        let root = tempfile::tempdir()?;
        let path = root.path().join("samplesheet.tsv");
        sheet(&path, false, "local")?;
        let mut config = config();
        let mut current = request(&path, &config)?;
        let mut plan = MetadataInputPlan::capture_checked(&path, None, &Fence::never())?;
        let output = root.path().join("new-generation");
        fs::create_dir(&output)?;
        for name in ["model_design.json", "sample_metadata.tsv"] {
            fs::write(output.join(name), b"previous")?;
        }
        match failure {
            "source" | "fresh-plan" => {
                sheet(&path, false, "other")?;
                if failure == "fresh-plan" {
                    plan = MetadataInputPlan::capture_checked(&path, None, &Fence::never())?;
                }
            }
            "membership" | "values" => {
                let text = fs::read_to_string(&path)?;
                fs::write(
                    &path,
                    if failure == "membership" {
                        text.replace("R0", "X0")
                    } else {
                        text.replacen("\t20\t", "\t21\t", 1)
                    },
                )?;
                // Bind the actual new bytes while retaining the earlier model:
                // the helper must independently refuse that stale scientific view.
                current.inputs[0] = ManifestArtifact::snapshot("SAMPLESHEET", &path)?;
                plan = MetadataInputPlan::capture_checked(&path, None, &Fence::never())?;
            }
            "setting" => config.deseq2.counts_from_abundance = rnaa_storage::config::CountMode::No,
            "replication" => config.metadata.minimum_replicates = 5,
            _ => {}
        }
        let result = current.write_reused_metadata_checked(
            &plan,
            &config,
            &output,
            if failure == "cap" { 1 } else { 1024 * 1024 },
            &Fence::new(&|| {
                if failure == "cancel" {
                    return Err(Condition::Cancelled.into());
                }
                Ok(())
            }),
        );
        let expected = match failure {
            "replication" => Condition::InvalidInput,
            "cap" => Condition::ResourceRefused,
            "cancel" => Condition::Cancelled,
            _ => Condition::InputChanged,
        };
        let error = result.unwrap_err();
        assert_eq!(condition(&error), Some(expected), "{failure}: {error:#}");
        for name in ["model_design.json", "sample_metadata.tsv"] {
            assert_eq!(fs::read(output.join(name))?, b"previous", "{failure}");
        }
    }
    Ok(())
}

#[test]
fn de_requests_freeze_without_a_resident_model_and_preserve_the_result_key() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("samplesheet.tsv");
    sheet(&path, false, "local")?;
    let request = request(&path, &config())?;
    let before = serde_json::to_vec(&request)?;
    let key = rnaa_storage::shared_store::SharedResultKey::from_request(&request.request)?;
    let work = root.path().join("private.json");
    let public = root.path().join("descriptor.json");
    request.write_descriptor(&public, None, &Fence::never())?;
    let descriptor = fs::read(&public)?;
    let frozen = request.freeze_checked(&work, 1024 * 1024, &rnaa_storage::Fence::never())?;
    assert_eq!(frozen.result_key(), &key);
    assert_eq!(frozen.result_key().stage(), "deseq2");
    let loaded = frozen.load_checked(&rnaa_storage::Fence::never())?;
    assert_eq!(serde_json::to_vec(&loaded)?, before);
    loaded.write_descriptor(&public, None, &Fence::never())?;
    assert_eq!(fs::read(&public)?, descriptor);
    frozen.remove_checked(&rnaa_storage::Fence::never())?;
    assert!(!work.exists());
    Ok(())
}
