//! Admission boundaries, exact model codecs and authenticated cache sources.
use super::*;
use crate::{corr::CorrelationModelPreparationPlan, design::CorrelationModelLimits};
use rnaa_core::metadata::FrozenColumn;

fn fixture(root: &Path) -> Result<(PathBuf, PathBuf, ProjectConfig)> {
    let matrix = root.join("matrix.tsv");
    let sheet = root.join("sheet.tsv");
    fs::write(
        &matrix,
        "gene_id\tS0\tS1\tS2\tS3\ng1\t1\t2\t3\t4\ng2\t4\t3\t2\t1\n",
    )?;
    fs::write(
        &sheet,
        "sample_id\tcondition\tnote\nS0\tA\told\nS1\tA\told\nS2\tB\told\nS3\tB\told\n",
    )?;
    let mut config = ProjectConfig::default();
    config.corr.adjust = "residualize".into();
    config.corr.model = "~ condition".into();
    Ok((matrix, sheet, config))
}
#[test]
fn scalar_preparation_plan_preserves_models_and_rejects_changed_sources_and_configuration()
-> Result<()> {
    let root = tempfile::tempdir()?;
    let (matrix, sheet, config) = fixture(root.path())?;
    let inputs = CorrelationRequestInputs::capture_checked(
        &matrix,
        &sheet,
        None,
        &config,
        None,
        None,
        &|| Ok(()),
    )?;
    let plan = CorrelationModelPreparationPlan::capture_checked(
        inputs.model_inputs().unwrap(),
        &config.corr.model,
        &config.metadata,
        CorrelationModelLimits::from_config(&config.corr)?,
        &|| Ok(()),
    )?;
    let planned = inputs.prepare_checked(&config, None, Some(&plan), &|| Ok(()))?;
    let ordinary = correlation_request(&matrix, &sheet, None, &config, None)?;
    assert_eq!(planned.correlation_design(), ordinary.correlation_design());
    assert_eq!(planned.request.digest()?, ordinary.request.digest()?);
    let mut schema = config.metadata.clone();
    schema.minimum_replicates = 3;
    fs::remove_file(&matrix)?;
    let error = plan
        .prepare_checked(&config.corr.model, &schema, &|| Ok(()))
        .unwrap_err();
    assert!(format!("{error:#}").contains("configuration changed"));
    assert!(
        plan.prepare_checked(&config.corr.model, &config.metadata, &|| Ok(()))
            .is_err()
    );
    Ok(())
}

#[test]
fn cache_model_proof_requires_exact_consumed_sources_schema_and_sealed_descriptor_bytes()
-> Result<()> {
    let root = tempfile::tempdir()?;
    let (matrix, sheet, mut config) = fixture(root.path())?;
    let original = correlation_request(&matrix, &sheet, None, &config, None)?;
    let path = root.path().join("request.json");
    original.write_descriptor(&path)?;
    let witness = ManifestArtifact::snapshot("SEALED_DESCRIPTOR", &path)?;
    let capture = |config: &ProjectConfig| {
        CorrelationRequestInputs::capture_checked(
            &matrix,
            &sheet,
            None,
            config,
            None,
            None,
            &|| Ok(()),
        )
    };
    let inputs = capture(&config)?;
    let cached = inputs
        .cached_request_checked(&witness, witness.bytes, &config, None, &|| Ok(()))?
        .unwrap();
    assert_eq!(cached.request.digest()?, original.request.digest()?);
    assert!(
        inputs
            .cached_request_checked(&witness, witness.bytes - 1, &config, None, &|| Ok(()))?
            .is_none()
    );
    config.corr.threads += 1;
    let operational = capture(&config)?
        .cached_request_checked(&witness, witness.bytes, &config, None, &|| Ok(()))?
        .unwrap();
    assert_eq!(operational.request.digest()?, original.request.digest()?);
    config.metadata.minimum_replicates = 3;
    assert!(
        capture(&config)?
            .cached_request_checked(&witness, witness.bytes, &config, None, &|| Ok(()))?
            .is_none()
    );
    config.metadata.minimum_replicates = 2;
    let text = fs::read_to_string(&sheet)?.replace("old", "new");
    fs::write(&sheet, text)?;
    let changed = capture(&config)?;
    assert!(
        changed
            .cached_request_checked(&witness, witness.bytes, &config, None, &|| Ok(()))?
            .is_none()
    );
    // A semantic rebuild can still reuse results after unrelated metadata changes.
    assert_eq!(
        changed
            .prepare_checked(&config, None, None, &|| Ok(()))?
            .request
            .digest()?,
        original.request.digest()?
    );
    let mut edited: serde_json::Value = serde_json::from_slice(&fs::read(&path)?)?;
    edited["input_witnesses"][1]["checksum"] =
        serde_json::to_value(ManifestArtifact::snapshot("METADATA", &sheet)?.checksum)?;
    rnaa_core::util::write_json_pretty(&path, &edited)?;
    // Trust the expected committed bytes, never a new capture of altered evidence.
    assert!(
        changed
            .cached_request_checked(&witness, witness.bytes, &config, None, &|| Ok(()))
            .is_err()
    );
    Ok(())
}

#[test]
fn frozen_model_preserves_float_bits_policy_observations_and_public_descriptor_encoding()
-> Result<()> {
    let root = tempfile::tempdir()?;
    let (matrix, sheet, mut config) = fixture(root.path())?;
    config.quant.single_fragment_length = 100.12345678901234;
    config.quant.single_fragment_sd = 0.12345678901234568;
    let mut request = correlation_request(&matrix, &sheet, None, &config, None)?;
    let observed = root.path().join("observed");
    fs::write(&observed, b"before")?;
    request.observe_input(ManifestArtifact::snapshot("OBSERVED", &observed)?);
    // Codec stress only: numerical parity of valid fits is checked separately.
    let values = [
        f64::from_bits(1),
        f64::MIN_POSITIVE,
        -0.0,
        0.12345678901234568,
        f64::from_bits(0x3fd5555555555554),
        1.0000000000000002,
        f64::MAX,
        -1.2345678901234567,
    ];
    let design = request.request.parameters.design_contract.as_mut().unwrap();
    for (value, stress) in design.matrix.iter_mut().zip(values.into_iter().cycle()) {
        *value = stress;
    }
    design.columns.insert(
        "codec_only".into(),
        FrozenColumn::Numeric {
            values: values.to_vec(),
        },
    );
    design.offsets = values.to_vec();
    let before = serde_json::to_vec(&request)?;
    let public = root.path().join("public.json");
    request.write_descriptor(&public)?;
    let original_public = fs::read(&public)?;
    let work = root.path().join("private.json");
    let frozen = request.freeze_checked(&work, 1024 * 1024, &|| Ok(()))?;
    let loaded = frozen.load_checked(&|| Ok(()))?;
    assert_eq!(serde_json::to_vec(&loaded)?, before);
    assert_eq!(loaded.request.digest()?, frozen.digest());
    loaded.write_descriptor(&public)?;
    assert_eq!(fs::read(&public)?, original_public);
    fs::write(&observed, b"change")?;
    assert!(loaded.verify_inputs().is_err());
    frozen.remove_checked(&|| Ok(()))?;
    assert!(!work.exists());
    Ok(())
}

#[test]
fn frozen_limits_corruption_and_cancellation_preserve_previous_work() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (matrix, sheet, config) = fixture(root.path())?;
    let request = correlation_request(&matrix, &sheet, None, &config, None)?;
    let path = root.path().join("private.json");
    fs::write(&path, "old")?;
    assert!(
        request
            .clone()
            .freeze_checked(&path, 1, &|| Ok(()))
            .is_err()
    );
    assert_eq!(fs::read(&path)?, b"old");
    assert!(
        request
            .clone()
            .freeze_checked(&path, 1024 * 1024, &|| anyhow::bail!("cancelled"))
            .is_err()
    );
    assert_eq!(fs::read(&path)?, b"old");
    let frozen = request.freeze_checked(&path, 1024 * 1024, &|| Ok(()))?;
    assert!(frozen.load_checked(&|| anyhow::bail!("cancelled")).is_err());
    let original = fs::read(&path)?;
    let mut changed = original.clone();
    changed.push(b' ');
    fs::write(&path, changed)?;
    assert!(frozen.load_checked(&|| Ok(())).is_err());
    assert!(frozen.remove_checked(&|| Ok(())).is_err());
    fs::write(&path, original)?;
    frozen.remove_checked(&|| Ok(()))?;
    Ok(())
}
