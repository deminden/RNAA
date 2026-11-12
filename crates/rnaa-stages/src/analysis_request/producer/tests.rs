use super::*;
use rnaa_core::{
    ContrastSpec,
    metadata::{ColumnSpec, ColumnType},
};
use std::fs;

fn fixture(
    root: &Path,
    formula: &str,
) -> Result<(ProjectConfig, std::path::PathBuf, ManifestArtifact)> {
    let sheet = root.join("samples.tsv");
    let mut text = "run_accession\tcondition\tage\tnote\n".to_string();
    for (i, age) in [20, 22, 21, 23, 21, 23, 20, 22].iter().enumerate() {
        text.push_str(&format!(
            "R{i}\t{}\t{age}\toriginal\n",
            if i < 4 { "A" } else { "B" }
        ));
    }
    fs::write(&sheet, text)?;
    let mut config = ProjectConfig::default();
    config.deseq2.design = formula.into();
    config
        .metadata
        .columns
        .insert("age".into(), ColumnSpec::new(ColumnType::Numeric));
    let contrasts = vec![ContrastSpec {
        name: "effect".into(),
        factor: "condition".into(),
        level_a: "B".into(),
        level_b: "A".into(),
    }];
    let (plan, design) = super::super::metadata::prepare_de(&sheet, formula, &contrasts, &config)?;
    let request = StageRequest {
        schema_version: 1,
        stage: "deseq2".into(),
        algorithm_version: crate::deseq2::DE_ALGORITHM_VERSION,
        engines: BTreeMap::from([
            ("rsdeseq2".into(), crate::engines::RSDESEQ2.into()),
            (
                "dependency_lock".into(),
                crate::engines::DEPENDENCY_LOCK_SHA256.into(),
            ),
        ]),
        parameters: DeOptions {
            input_contract_version: 1,
            output_contract_version: 2,
            design: formula.into(),
            transform: config.deseq2.transform.clone(),
            counts_from_abundance: config.deseq2.counts_from_abundance.clone(),
            contrasts,
            samples: plan.sample_ids(),
            sample_plan: plan.membership(),
            design_contract: design,
        },
        inputs: vec![],
        dependencies: BTreeMap::new(),
    };
    let path = root.join("producer.json");
    fs::write(
        &path,
        serde_json::to_vec(
            &serde_json::json!({"schema_version":1,"request_sha256":request.digest()?,"request":request}),
        )?,
    )?;
    let witness = ManifestArtifact::snapshot("SEALED_DESCRIPTOR", &path)?;
    Ok((config, sheet, witness))
}
fn current(sheet: &Path) -> Result<MetadataInputPlan> {
    MetadataInputPlan::capture_checked(sheet, None, &|| Ok(()))
}

#[test]
fn frozen_producer_proof_matches_native_validation_for_typed_transforms_offsets_and_source_changes()
-> Result<()> {
    for formula in [
        "~ condition + age",
        "~ 0 + relevel(condition, ref='B') + scale(age)",
        "~ condition + offset(age)",
    ] {
        let root = tempfile::tempdir()?;
        let (config, sheet, witness) = fixture(root.path(), formula)?;
        let proof =
            DeProducerDescriptor::read_witness_checked(&witness, witness.bytes, &|| Ok(()))?;
        let check = |expected: bool| -> Result<()> {
            assert_eq!(
                proof.matches_metadata_checked(&current(&sheet)?, &config, &|| Ok(()))?,
                expected,
                "{formula}"
            );
            assert_eq!(
                proof.request.parameters.matches_metadata(&sheet, &config)?,
                expected,
                "native comparison: {formula}"
            );
            Ok(())
        };
        check(true)?;
        let original = fs::read_to_string(&sheet)?;
        fs::write(&sheet, original.replace("original", "unrelated edit"))?;
        check(true)?;
        fs::write(&sheet, original.replacen("\t20\t", "\t25\t", 1))?;
        check(false)?;
        fs::write(&sheet, original.replacen("R0\t", "R8\t", 1))?;
        check(false)?;
    }
    Ok(())
}

#[test]
fn frozen_producer_proof_enforces_current_replication_schema_and_settings() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (mut config, sheet, witness) = fixture(root.path(), "~ condition + age")?;
    let proof = DeProducerDescriptor::read_witness_checked(&witness, witness.bytes, &|| Ok(()))?;
    config.metadata.minimum_replicates = 5;
    let error = proof
        .matches_metadata_checked(&current(&sheet)?, &config, &|| Ok(()))
        .unwrap_err();
    assert!(format!("{error:#}").contains("minimum_replicates"));
    assert!(
        proof
            .request
            .parameters
            .matches_metadata(&sheet, &config)
            .is_err()
    );
    config.metadata.minimum_replicates = 2;
    config.metadata.missing_values = vec!["20".into()];
    assert!(
        proof
            .matches_metadata_checked(&current(&sheet)?, &config, &|| Ok(()))
            .is_err()
    );
    config.metadata.missing_values.clear();
    config
        .metadata
        .columns
        .insert("note".into(), ColumnSpec::new(ColumnType::Ignore));
    assert!(proof.matches_metadata_checked(&current(&sheet)?, &config, &|| Ok(()))?);
    config.deseq2.transform = "rlog".into();
    assert!(!proof.matches_metadata_checked(&current(&sheet)?, &config, &|| Ok(()))?);
    Ok(())
}

#[test]
fn frozen_producer_descriptor_refuses_unbounded_changed_incompatible_or_cancelled_reads()
-> Result<()> {
    let root = tempfile::tempdir()?;
    let (_config, _sheet, witness) = fixture(root.path(), "~ condition")?;
    assert!(
        DeProducerDescriptor::read_witness_checked(&witness, witness.bytes - 1, &|| Ok(()))
            .is_err()
    );
    assert!(
        DeProducerDescriptor::read_witness_checked(&witness, witness.bytes, &|| bail!("cancelled"))
            .is_err()
    );
    let original = fs::read(&witness.path)?;
    let mut value: serde_json::Value = serde_json::from_slice(&original)?;
    value["request"]["algorithm_version"] = serde_json::json!(0);
    let incompatible: StageRequest<DeOptions> = serde_json::from_value(value["request"].clone())?;
    value["request_sha256"] = serde_json::to_value(incompatible.digest()?)?;
    let changed = serde_json::to_vec(&value)?;
    fs::write(&witness.path, &changed)?;
    assert!(DeProducerDescriptor::read_witness_checked(&witness, u64::MAX, &|| Ok(())).is_err());
    let changed_witness = ManifestArtifact::snapshot("CHANGED", Path::new(&witness.path))?;
    assert!(
        DeProducerDescriptor::read_witness_checked(&changed_witness, u64::MAX, &|| Ok(())).is_err()
    );
    fs::write(&witness.path, original)?;
    assert!(
        DeProducerDescriptor::read_witness_checked(&witness, witness.bytes, &|| Ok(())).is_ok()
    );
    Ok(())
}

#[test]
fn text_output_history_is_readable_but_requires_recomputation_for_current_producers() -> Result<()>
{
    let root = tempfile::tempdir()?;
    let (_, _, witness) = fixture(root.path(), "~ condition + age")?;
    let mut old: serde_json::Value = serde_json::from_slice(&fs::read(&witness.path)?)?;
    old["request"]["parameters"]
        .as_object_mut()
        .unwrap()
        .remove("output_contract_version");
    let request: StageRequest<DeOptions> = serde_json::from_value(old["request"].clone())?;
    assert_eq!(
        serde_json::to_value(&request)?,
        old["request"],
        "retained descriptors are not rewritten"
    );
    old["request_sha256"] = request.digest()?.into();
    fs::write(&witness.path, serde_json::to_vec(&old)?)?;
    let witness = ManifestArtifact::snapshot("SEALED_DESCRIPTOR", Path::new(&witness.path))?;
    let error = DeProducerDescriptor::read_witness_checked(&witness, witness.bytes, &|| Ok(()))
        .err()
        .context("old output contract unexpectedly accepted")?;
    assert!(format!("{error:#}").contains("stale or incompatible"));
    Ok(())
}
