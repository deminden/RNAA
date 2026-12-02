//! Admission boundaries, exact model codecs and authenticated cache sources.
use super::*;
use crate::corr::CorrelationModelPreparationPlan;
use rnaa_analysis::design::CorrelationModelLimits;
use rnaa_storage::{error::condition, metadata::FrozenColumn};
use std::{
    path::PathBuf,
    sync::atomic::{AtomicBool, Ordering},
    time::Duration,
};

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
    config.corr.adjust = rnaa_storage::config::Adjustment::Residualize;
    config.corr.model = "~ condition".into();
    Ok((matrix, sheet, config))
}

#[test]
fn verified_matrix_rejects_a_same_size_change_during_preparation_and_after_capture() -> Result<()> {
    use crate::corr::CorrelationInput;
    use rnaa_storage::config::Adjustment;

    let root = tempfile::tempdir()?;
    let (matrix, sheet, mut config) = fixture(root.path())?;
    let fence = &Fence::never();
    let original = fs::read_to_string(&matrix)?;
    for adjustment in [Adjustment::None, Adjustment::Residualize] {
        config.corr.adjust = adjustment;
        fs::write(&matrix, &original)?;
        let witness = ManifestArtifact::snapshot_checked("VST", &matrix, fence)?;
        let capture = || {
            CorrelationRequestInputs::capture_checked(
                CorrelationInput::Verified(&witness),
                &sheet,
                None,
                &config,
                None,
                fence,
            )
        };
        let request =
            capture()?.prepare_checked(&config, None, ModelPreparation::Configured, fence)?;
        assert!(required_input(&request.inputs, "MATRIX")?.same_file_identity(&witness));
        fs::write(&matrix, original.replace("S1", "SX"))?;
        assert_eq!(
            condition(&capture().unwrap_err()),
            Some(Condition::InputChanged)
        );
        assert_eq!(
            condition(&request.verify_inputs(fence).unwrap_err()),
            Some(Condition::InputChanged)
        );
    }
    Ok(())
}

#[test]
fn input_copy_preserves_the_request_and_rejects_changed_source_or_destination() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (matrix, sheet, config) = fixture(root.path())?;
    let fence = Fence::never();
    let mut request = correlation_request(&matrix, &sheet, &config, None, &fence)?;
    let metadata = required_input(&request.inputs, "METADATA")?.clone();
    assert!(required_input(&request.inputs, "PATHWAYS").is_err());
    assert!(required_input(&[metadata.clone(), metadata], "METADATA").is_err());
    let mut previous = request.clone();
    let digest = request.request.digest()?;
    let directory = root.path().join("staging");
    fs::create_dir(&directory)?;
    let copy = directory.join(sheet.file_name().unwrap());
    request.copy_input_checked("METADATA", &copy, &fence)?;
    request.verify_inputs(&fence)?;
    assert_eq!(request.request.digest()?, digest);

    let original = fs::read_to_string(&sheet)?;
    let changed = original.replace("old", "new");
    fs::write(&sheet, &changed)?;
    let error = previous
        .copy_input_checked("METADATA", &copy, &fence)
        .unwrap_err();
    assert_eq!(
        rnaa_storage::error::condition(&error),
        Some(Condition::InputChanged)
    );
    assert_eq!(fs::read_to_string(&copy)?, original);
    assert!(
        previous
            .inputs
            .iter()
            .any(|input| input.kind == "METADATA" && Path::new(&input.path) == sheet)
    );

    fs::write(&copy, changed)?;
    let error = request.verify_inputs(&fence).unwrap_err();
    assert_eq!(
        rnaa_storage::error::condition(&error),
        Some(Condition::InputChanged)
    );
    Ok(())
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
        &Fence::never(),
    )?;
    let plan = CorrelationModelPreparationPlan::capture_checked(
        inputs.model_inputs().unwrap(),
        &config.corr.model,
        &config.metadata,
        CorrelationModelLimits::from_mebibytes(config.corr.max_memory_mb)?,
        &Fence::never(),
    )?;
    let planned = inputs.prepare_checked(
        &config,
        None,
        ModelPreparation::Planned(&plan),
        &Fence::never(),
    )?;
    let ordinary = correlation_request(&matrix, &sheet, &config, None, &Fence::never())?;
    assert_eq!(planned.correlation_design(), ordinary.correlation_design());
    assert_eq!(planned.request.digest()?, ordinary.request.digest()?);
    let mut changed = config.clone();
    changed.corr.method = "spearman".parse()?;
    let error = inputs
        .prepare_checked(
            &changed,
            None,
            ModelPreparation::Planned(&plan),
            &Fence::never(),
        )
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    let mut schema = config.metadata.clone();
    schema.minimum_replicates = 3;
    fs::remove_file(&matrix)?;
    let error = plan
        .admitted_limits(&config.corr.model, &schema, &Fence::never())
        .unwrap_err();
    assert_eq!(
        condition(&error),
        Some(Condition::InputChanged),
        "{error:#}"
    );
    assert!(
        inputs
            .prepare_checked(
                &config,
                None,
                ModelPreparation::Planned(&plan),
                &Fence::never()
            )
            .is_err()
    );
    Ok(())
}

#[test]
fn cache_model_proof_requires_exact_consumed_sources_schema_and_sealed_descriptor_bytes()
-> Result<()> {
    let root = tempfile::tempdir()?;
    let (matrix, sheet, mut config) = fixture(root.path())?;
    let original = correlation_request(&matrix, &sheet, &config, None, &Fence::never())?;
    let path = root.path().join("request.json");
    original.write_descriptor(&path, None, &Fence::never())?;
    let witness = ManifestArtifact::snapshot("SEALED_DESCRIPTOR", &path)?;
    let capture = |config: &ProjectConfig| {
        CorrelationRequestInputs::capture_checked(
            &matrix,
            &sheet,
            None,
            config,
            None,
            &Fence::never(),
        )
    };
    let inputs = capture(&config)?;
    let (cached, recorded) = inputs
        .cached_request_checked(&witness, witness.bytes, &config, None, &Fence::never())?
        .unwrap();
    assert_eq!(cached.request.digest()?, original.request.digest()?);
    assert_eq!(recorded.request, serde_json::to_value(&original.request)?);
    assert_eq!(recorded.inputs, original.inputs);
    assert!(
        inputs
            .cached_request_checked(&witness, witness.bytes - 1, &config, None, &Fence::never())?
            .is_none()
    );
    config.corr.threads += 1;
    let (operational, _) = capture(&config)?
        .cached_request_checked(&witness, witness.bytes, &config, None, &Fence::never())?
        .unwrap();
    assert_eq!(operational.request.digest()?, original.request.digest()?);
    config.metadata.minimum_replicates = 3;
    assert!(
        capture(&config)?
            .cached_request_checked(&witness, witness.bytes, &config, None, &Fence::never())?
            .is_none()
    );
    config.metadata.minimum_replicates = 2;
    let text = fs::read_to_string(&sheet)?.replace("old", "new");
    fs::write(&sheet, text)?;
    let changed = capture(&config)?;
    assert!(
        changed
            .cached_request_checked(&witness, witness.bytes, &config, None, &Fence::never())?
            .is_none()
    );
    // A semantic rebuild can still reuse results after unrelated metadata changes.
    assert_eq!(
        changed
            .prepare_checked(&config, None, ModelPreparation::Configured, &Fence::never())?
            .request
            .digest()?,
        original.request.digest()?
    );
    let mut edited: serde_json::Value = serde_json::from_slice(&fs::read(&path)?)?;
    edited["input_witnesses"][1]["checksum"] =
        serde_json::to_value(ManifestArtifact::snapshot("METADATA", &sheet)?.checksum)?;
    rnaa_storage::util::write_json_pretty(&path, &edited)?;
    // Trust the expected committed bytes, never a new capture of altered evidence.
    assert!(
        changed
            .cached_request_checked(&witness, witness.bytes, &config, None, &Fence::never())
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
    let mut request = correlation_request(&matrix, &sheet, &config, None, &Fence::never())?;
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
    design.metadata.columns.insert(
        "codec_only".into(),
        FrozenColumn::Numeric {
            values: values.to_vec(),
        },
    );
    design.offsets = values.to_vec();
    let before = serde_json::to_vec(&request)?;
    let public = root.path().join("public.json");
    request.write_descriptor(&public, None, &Fence::never())?;
    let original_public = fs::read(&public)?;
    let work = root.path().join("private.json");
    let frozen = request.freeze_checked(&work, 1024 * 1024, &rnaa_storage::Fence::never())?;
    let loaded = frozen.load_checked(&rnaa_storage::Fence::never())?;
    assert_eq!(serde_json::to_vec(&loaded)?, before);
    assert_eq!(loaded.request.digest()?, frozen.digest());
    loaded.write_descriptor(&public, None, &Fence::never())?;
    assert_eq!(fs::read(&public)?, original_public);
    fs::write(&observed, b"change")?;
    assert!(loaded.verify_inputs(&Fence::never()).is_err());
    frozen.remove_checked(&rnaa_storage::Fence::never())?;
    assert!(!work.exists());
    Ok(())
}

#[test]
fn frozen_limits_corruption_and_cancellation_preserve_previous_work() -> Result<()> {
    use rnaa_storage::{error::condition, manifest::with_uncached_digests};
    let root = tempfile::tempdir()?;
    let (matrix, sheet, config) = fixture(root.path())?;
    let request = correlation_request(&matrix, &sheet, &config, None, &Fence::never())?;
    let path = root.path().join("private.json");
    fs::write(&path, "old")?;
    assert!(
        request
            .clone()
            .freeze_checked(&path, 1, &rnaa_storage::Fence::never())
            .is_err()
    );
    assert_eq!(fs::read(&path)?, b"old");
    let original_entries = fs::read_dir(root.path())?.count();
    let probe = || {
        if fs::read_dir(root.path())?.count() != original_entries {
            return Err(Condition::Cancelled.into());
        }
        Ok(())
    };
    let fence = Fence::with_interval(&probe, Duration::from_secs(3600));
    fence.poll()?;
    let Err(error) = request.clone().freeze_checked(&path, 1024 * 1024, &fence) else {
        bail!("cancelled request replaced the previous private file");
    };
    assert_eq!(condition(&error), Some(Condition::Cancelled), "{error:#}");
    assert_eq!(fs::read(&path)?, b"old");
    assert_eq!(fs::read_dir(root.path())?.count(), original_entries);
    let frozen = request.freeze_checked(&path, 1024 * 1024, &rnaa_storage::Fence::never())?;
    let error = frozen
        .load_checked(&Fence::new(&|| Err(Condition::Cancelled.into())))
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    let original = fs::read(&path)?;
    // Reject both syntactically invalid bytes and a valid edit that leaves the
    // decoded request unchanged. The cache may be unavailable on coarse volumes.
    for (index, replacement) in [(0, b'x'), (original.len() - 1, b' ')] {
        let mut changed = original.clone();
        changed[index] = replacement;
        assert_ne!(changed, original);
        fs::write(&path, changed)?;
        let error = with_uncached_digests(|| frozen.load_checked(&Fence::never())).unwrap_err();
        assert_eq!(condition(&error), Some(Condition::InputChanged));
    }
    let mut changed = original.clone();
    changed.push(b' ');
    fs::write(&path, changed)?;
    assert!(frozen.load_checked(&rnaa_storage::Fence::never()).is_err());
    let error = frozen.remove_checked(&Fence::never()).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    fs::write(&path, &original)?;
    let cancelled = AtomicBool::new(false);
    let probe = || {
        if cancelled.load(Ordering::Relaxed) {
            return Err(Condition::Cancelled.into());
        }
        Ok(())
    };
    let fence = Fence::with_interval(&probe, Duration::from_secs(3600));
    fence.poll()?;
    cancelled.store(true, Ordering::Relaxed);
    assert_eq!(
        condition(&frozen.remove_checked(&fence).unwrap_err()),
        Some(Condition::Cancelled)
    );
    assert_eq!(fs::read(&path)?, original);
    frozen.remove_checked(&Fence::never())?;
    Ok(())
}

#[test]
fn a_single_cancelled_cache_read_returns_the_probe_error() -> Result<()> {
    use rnaa_storage::error::{Condition, condition, tag};
    use std::cell::Cell;
    thread_local! {
        static DECODING: Cell<bool> = const { Cell::new(false) };
    }
    #[derive(Debug)]
    struct Cached;
    impl<'de> Deserialize<'de> for Cached {
        fn deserialize<D: serde::Deserializer<'de>>(
            input: D,
        ) -> std::result::Result<Self, D::Error> {
            DECODING.set(true);
            serde_json::Value::deserialize(input).map(|_| Self)
        }
    }
    let root = tempfile::tempdir()?;
    let path = root.path().join("cache.json");
    fs::write(&path, br#"{"valid": true}"#)?;
    let witness = ManifestArtifact::snapshot("CACHE", &path)?;
    let probe = || {
        if DECODING.replace(false) {
            return Err(tag(
                anyhow::anyhow!("cancelled during cache decoding"),
                Condition::Cancelled,
            ));
        }
        Ok(())
    };
    let fence = Fence::with_interval(&probe, Duration::ZERO);
    let error = witness.read_json_checked::<Cached>(&fence).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    fence.check_now()?;
    Ok(())
}

#[test]
fn exponential_interactions_are_rejected_before_native_request_construction() -> Result<()> {
    use crate::analysis_request::correlation_request;
    use rnaa_storage::metadata::{ColumnSpec, ColumnType};
    use std::fs;

    let root = tempfile::tempdir()?;
    let matrix = root.path().join("matrix.tsv");
    let sheet = root.path().join("metadata.tsv");
    fs::write(
        &matrix,
        "gene_id\tS0\tS1\tS2\tS3\ng1\t1\t2\t3\t4\ng2\t4\t3\t2\t1\n",
    )?;
    let names = (0..40).map(|i| format!("x{i}")).collect::<Vec<_>>();
    let mut config = ProjectConfig::default();
    config.corr.adjust = rnaa_storage::config::Adjustment::Residualize;
    config.corr.model = format!("~ {}", names.join("*"));
    for name in &names {
        config
            .metadata
            .columns
            .insert(name.clone(), ColumnSpec::new(ColumnType::Numeric));
    }
    let mut text = format!("sample_id\t{}\n", names.join("\t"));
    for i in 0..4 {
        text.push_str(&format!("S{i}{}\n", "\t1".repeat(40)));
    }
    fs::write(&sheet, text)?;
    let error = correlation_request(&matrix, &sheet, &config, None, &Fence::never()).unwrap_err();
    assert_eq!(
        condition(&error),
        Some(Condition::ResourceRefused),
        "{error:#}"
    );
    assert_eq!(fs::read_dir(root.path())?.count(), 2);
    Ok(())
}
