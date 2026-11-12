use super::*;
use crate::analysis_request::metadata::prepare_de;
use rnaa_core::{
    ContrastSpec, ManifestArtifact,
    fingerprint::StageRequest,
    metadata::{ColumnSpec, ColumnType},
};
use std::{collections::BTreeMap, fs};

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
    let (plan, design_contract) = prepare_de(path, &config.deseq2.design, &contrasts, config)?;
    Ok(AnalysisRequest {
        request: StageRequest {
            schema_version: 1,
            stage: "deseq2".into(),
            algorithm_version: crate::deseq2::DE_ALGORITHM_VERSION,
            engines: BTreeMap::new(),
            inputs: vec![],
            dependencies: BTreeMap::new(),
            parameters: DeOptions {
                input_contract_version: 1,
                output_contract_version: 2,
                design: config.deseq2.design.clone(),
                transform: config.deseq2.transform.clone(),
                counts_from_abundance: config.deseq2.counts_from_abundance.clone(),
                contrasts,
                samples: plan.sample_ids(),
                sample_plan: plan.membership(),
                design_contract,
            },
        },
        inputs: vec![ManifestArtifact::snapshot("SAMPLESHEET", path)?],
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
    let plan = MetadataInputPlan::capture_checked(&path, None, &|| Ok(()))?;
    let output = root.path().join("new-generation");
    fs::create_dir(&output)?;
    let local =
        current.write_reused_metadata_checked(&plan, &config, &output, 1024 * 1024, &|| Ok(()))?;
    let (headers, rows) = local.model_table_checked(&|| Ok(()))?;
    let fresh = crate::design::PreparedDesign::new(
        &headers,
        &rows,
        &local.sample_ids(),
        &config.deseq2.design,
        &config.metadata,
        &current.request.parameters.contrasts,
        crate::design::Purpose::DifferentialExpression,
    )?;
    let fresh_path = root.path().join("fresh.json");
    rnaa_core::util::write_json_pretty(&fresh_path, &fresh.contract)?;
    assert_eq!(
        fs::read(output.join("model_design.json"))?,
        fs::read(&fresh_path)?
    );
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
    assert!(
        producer
            .write_reused_metadata_checked(&plan, &config, &output, 1024 * 1024, &|| Ok(()))
            .is_err(),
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
        let mut plan = MetadataInputPlan::capture_checked(&path, None, &|| Ok(()))?;
        let output = root.path().join("new-generation");
        fs::create_dir(&output)?;
        for name in ["model_design.json", "sample_metadata.tsv"] {
            fs::write(output.join(name), b"previous")?;
        }
        match failure {
            "source" | "fresh-plan" => {
                sheet(&path, false, "other")?;
                if failure == "fresh-plan" {
                    plan = MetadataInputPlan::capture_checked(&path, None, &|| Ok(()))?;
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
                plan = MetadataInputPlan::capture_checked(&path, None, &|| Ok(()))?;
            }
            "setting" => config.deseq2.transform = "rlog".into(),
            "replication" => config.metadata.minimum_replicates = 5,
            _ => {}
        }
        let result = current.write_reused_metadata_checked(
            &plan,
            &config,
            &output,
            if failure == "cap" { 1 } else { 1024 * 1024 },
            &|| {
                if failure == "cancel" {
                    bail!("cancelled while preparing reused metadata");
                }
                Ok(())
            },
        );
        assert!(result.is_err(), "must refuse {failure}");
        for name in ["model_design.json", "sample_metadata.tsv"] {
            assert_eq!(fs::read(output.join(name))?, b"previous", "{failure}");
        }
    }
    Ok(())
}

#[test]
fn de_requests_freeze_without_a_resident_model_and_reject_changed_private_work() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("samplesheet.tsv");
    sheet(&path, false, "local")?;
    let request = request(&path, &config())?;
    let before = serde_json::to_vec(&request)?;
    let key = rnaa_core::shared_store::SharedResultKey::from_request(&request.request)?;
    let work = root.path().join("private.json");
    let public = root.path().join("descriptor.json");
    request.write_descriptor(&public)?;
    let descriptor = fs::read(&public)?;
    let frozen = request.freeze_checked(&work, 1024 * 1024, &|| Ok(()))?;
    assert_eq!(frozen.result_key(), &key);
    assert_eq!(frozen.result_key().stage(), "deseq2");
    let loaded = frozen.load_checked(&|| Ok(()))?;
    assert_eq!(serde_json::to_vec(&loaded)?, before);
    loaded.write_descriptor(&public)?;
    assert_eq!(fs::read(&public)?, descriptor);
    let original = fs::read(&work)?;
    let mut changed = original.clone();
    // Even whitespace-only changes to private work invalidate its consumed witness.
    changed.push(b' ');
    fs::write(&work, &changed)?;
    assert!(frozen.load_checked(&|| Ok(())).is_err());
    assert!(frozen.remove_checked(&|| Ok(())).is_err());
    assert_eq!(fs::read(&public)?, descriptor);
    fs::write(&work, &original)?;
    assert!(frozen.load_checked(&|| bail!("cancelled")).is_err());
    frozen.remove_checked(&|| Ok(()))?;
    assert!(!work.exists());
    Ok(())
}
