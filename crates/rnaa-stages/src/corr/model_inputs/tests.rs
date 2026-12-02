//! Bound consumed bytes and preserve the existing typed design for valid inputs.
use super::*;
use crate::analysis_request::correlation_request;
use anyhow::Result;
use rnaa_analysis::design::{CorrelationModelLimits, DesignFit, PreparedDesign};
use rnaa_storage::{
    Fence, ProjectConfig,
    error::{Condition, condition},
    metadata::MetadataConfig,
};
use std::{
    fs,
    io::{self, Read},
    path::{Path, PathBuf},
    sync::atomic::{AtomicUsize, Ordering},
    time::Duration,
};

const MATRIX: &str = "gene_id\tS0\tS1\tS2\tS3\ng1\t1000000000\t2\t3\t4\ng2\t4\t3\t2\t1\n";
const SHEET: &str = "sample_id\tcondition\tunused\nS0\tA\tpaddinglong\nS1\tA\tpaddinglong\nS2\tB\tpaddinglong\nS3\tB\tpaddinglong\n";

fn inputs(root: &Path) -> Result<(PathBuf, PathBuf)> {
    let matrix = root.join("matrix.tsv");
    let sheet = root.join("sheet.tsv");
    fs::write(&matrix, MATRIX)?;
    fs::write(&sheet, SHEET)?;
    Ok((matrix, sheet))
}

fn condition_design(
    plan: &CorrelationModelInputPlan,
    limits: CorrelationModelLimits,
) -> Result<PreparedDesign> {
    prepare_residualization(
        plan,
        "~ condition",
        &MetadataConfig::default(),
        limits,
        &Fence::never(),
    )
}

#[test]
fn planned_inputs_match_the_original_design_and_request_witnesses() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (matrix, sheet) = inputs(root.path())?;
    let plan = preflight_model_inputs(&matrix, &sheet, &Fence::never())?;
    let schema = MetadataConfig::default();
    let prepared = condition_design(&plan, Default::default())?;
    let headers = ["sample_id", "condition", "unused"].map(str::to_owned);
    let rows = (0..4)
        .map(|i| {
            vec![
                format!("S{i}"),
                if i < 2 { "A" } else { "B" }.into(),
                "paddinglong".into(),
            ]
        })
        .collect::<Vec<_>>();
    let samples = (0..4).map(|i| format!("S{i}")).collect::<Vec<_>>();
    let original = PreparedDesign::prepare(
        &headers,
        &rows,
        &samples,
        "~ condition",
        &schema,
        DesignFit::Correlation(CorrelationModelLimits::default()),
        &Fence::never(),
    )?;
    assert_eq!(prepared.contract, original.contract);
    let mut config = ProjectConfig::default();
    config.corr.adjust = rnaa_storage::config::Adjustment::Residualize;
    config.corr.model = "~ condition".into();
    config.corr.max_memory_mb = 1;
    let request = correlation_request(&matrix, &sheet, &config, None, &Fence::never())?;
    assert_eq!(
        &request.inputs[..2],
        &[plan.matrix_input().clone(), plan.metadata_input().clone()]
    );
    assert_eq!(request.correlation_design(), Some(&original.contract));
    config.corr.max_memory_mb = 2;
    let larger = correlation_request(&matrix, &sheet, &config, None, &Fence::never())?;
    assert_eq!(request.request.digest()?, larger.request.digest()?);
    Ok(())
}

#[test]
fn header_preparation_hashes_but_does_not_decode_the_numerical_body() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (matrix, sheet) = inputs(root.path())?;
    let mut bytes = b"gene_id\tS0\tS1\tS2\tS3\n".to_vec();
    bytes.extend_from_slice(b"\xff\xfe\x00not-a-numerical-row\n");
    fs::write(&matrix, &bytes)?;
    let plan = preflight_model_inputs(&matrix, &sheet, &Fence::never())?;
    let prepared = condition_design(&plan, Default::default())?;
    assert_eq!(prepared.contract.samples, ["S0", "S1", "S2", "S3"]);
    assert_eq!(plan.matrix_input().bytes, bytes.len() as u64);
    Ok(())
}

#[test]
fn changed_inputs_and_same_size_header_growth_cannot_produce_a_model() -> Result<()> {
    for change in [
        "header-grow",
        "header-replace",
        "metadata",
        "matrix-body",
        "metadata-header",
    ] {
        let root = tempfile::tempdir()?;
        let (matrix, sheet) = inputs(root.path())?;
        let plan = preflight_model_inputs(&matrix, &sheet, &Fence::never())?;
        match change {
            "header-grow" => fs::write(
                &matrix,
                MATRIX
                    .replace("S0", "LONGS0")
                    .replace("1000000000", "100000"),
            )?,
            "header-replace" => fs::write(&matrix, MATRIX.replace("S0", "T0"))?,
            "matrix-body" => fs::write(&matrix, MATRIX.replace("1000000000", "9000000000"))?,
            "metadata-header" => fs::write(
                &sheet,
                SHEET
                    .replace("unused", "unused_long")
                    .replacen("paddinglong", "paddin", 1),
            )?,
            _ => fs::write(&sheet, SHEET.replacen("S0\tA", "S0\tB", 1))?,
        }
        assert_eq!(fs::metadata(&matrix)?.len(), plan.matrix_input().bytes);
        assert_eq!(fs::metadata(&sheet)?.len(), plan.metadata_input().bytes);
        let error = condition_design(&plan, Default::default()).unwrap_err();
        assert_eq!(
            condition(&error),
            Some(Condition::InputChanged),
            "{change}: {error:#}"
        );
    }
    Ok(())
}

#[test]
fn input_allowance_is_checked_before_allocating_or_reopening_sources() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (matrix, sheet) = inputs(root.path())?;
    let plan = preflight_model_inputs(&matrix, &sheet, &Fence::never())?;
    fs::remove_file(matrix)?;
    fs::remove_file(sheet)?;
    let error = condition_design(
        &plan,
        CorrelationModelLimits {
            max_expansion_bytes: plan.input_memory_bytes() - 1,
        },
    )
    .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    Ok(())
}

#[test]
fn custom_header_reading_has_its_own_limit_and_consumed_source_witness() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (matrix, _) = inputs(root.path())?;
    let fence = &Fence::never();
    let header = CorrelationHeaderPlan::capture_checked(&matrix, fence)?;
    assert_eq!(
        header.samples(1024 * 1024, fence)?,
        ["S0", "S1", "S2", "S3"]
    );
    assert_eq!(
        header.source(),
        &rnaa_storage::ManifestArtifact::snapshot("MATRIX", &matrix)?
    );
    fs::write(&matrix, format!("gene_id\t{}\n", "s".repeat(100_000)))?;
    let header = CorrelationHeaderPlan::capture_checked(&matrix, fence)?;
    let error = header.samples(1024 * 1024, fence).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    Ok(())
}

#[test]
fn input_contract_revision_rejects_unproven_history_and_preserves_operational_reuse() -> Result<()>
{
    let root = tempfile::tempdir()?;
    let (matrix, sheet) = inputs(root.path())?;
    for adjust in ["none", "residualize"] {
        let mut config = ProjectConfig::default();
        config.corr.adjust = if adjust == "none" {
            rnaa_storage::config::Adjustment::None
        } else {
            rnaa_storage::config::Adjustment::Residualize
        };
        config.corr.model = "~ condition".into();
        config.corr.geneset = "all".parse().unwrap();
        let current = correlation_request(&matrix, &sheet, &config, None, &Fence::never())?;
        let mut historical = serde_json::to_value(&current.request)?;
        assert_eq!(historical["parameters"]["input_contract_version"], 1);
        historical["parameters"]
            .as_object_mut()
            .unwrap()
            .remove("input_contract_version");
        assert!(
            serde_json::from_value::<
                rnaa_storage::fingerprint::StageRequest<crate::analysis_request::CorrOptions>,
            >(historical)
            .is_err()
        );
        config.corr.max_memory_mb = 2;
        config.corr.threads = 1;
        let operational = correlation_request(&matrix, &sheet, &config, None, &Fence::never())?;
        assert_eq!(current.request.digest()?, operational.request.digest()?);
    }
    Ok(())
}

#[test]
fn metadata_headers_and_sample_identity_contracts_are_explicit() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (matrix, sheet) = inputs(root.path())?;
    for invalid in [
        "sample_id\tcondition\tcondition\nS0\tA\tB\nS1\tA\tB\nS2\tB\tA\nS3\tB\tA\n",
        "sample_id\tcondition\t\nS0\tA\tx\nS1\tA\tx\nS2\tB\tx\nS3\tB\tx\n",
        "sample_id\tcondition\nS0\tA\nS0\tA\nS2\tB\nS3\tB\n",
        "sample_id\tcondition\nS0\tA\nS1\tA\nS2\tB\nS3\tB\nother\tA\nother\tB\n",
    ] {
        fs::write(&sheet, invalid)?;
        let plan = preflight_model_inputs(&matrix, &sheet, &Fence::never())?;
        let error = condition_design(&plan, Default::default()).unwrap_err();
        assert_eq!(
            condition(&error),
            Some(Condition::InvalidInput),
            "{error:#}"
        );
    }
    fs::write(
        &sheet,
        "unused\tsample_id\tcondition\n\tS3\tB\n\tS1\tA\n\tother\t\n\tS2\tB\n\tS0\tA\n",
    )?;
    let plan = preflight_model_inputs(&matrix, &sheet, &Fence::never())?;
    let design = condition_design(&plan, Default::default())?;
    assert_eq!(design.contract.samples, ["S0", "S1", "S2", "S3"]);
    assert_eq!(design.contract.factor_references["condition"], "A");
    assert_eq!(design.contract.coefficient_names.len(), 2);
    Ok(())
}

#[test]
fn long_quoted_metadata_can_cancel_during_consumption() -> Result<()> {
    struct ObservedRead<'a, R> {
        input: R,
        bytes: &'a AtomicUsize,
    }
    impl<R: Read> Read for ObservedRead<'_, R> {
        fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
            let count = self.input.read(buffer)?;
            self.bytes.fetch_add(count, Ordering::Relaxed);
            Ok(count)
        }
    }
    let root = tempfile::tempdir()?;
    let (matrix, sheet) = inputs(root.path())?;
    let long = "x\"\"\t\n".repeat(300_000);
    fs::write(
        &sheet,
        format!("sample_id\tcondition\tunused\nS0\tA\t\"{long}\"\nS1\tA\tx\nS2\tB\tx\nS3\tB\tx\n"),
    )?;
    let plan = preflight_model_inputs(&matrix, &sheet, &Fence::never())?;
    let bytes = AtomicUsize::new(0);
    let header_bytes = "sample_id\tcondition\tunused\n".len();
    let probe = || {
        if bytes.load(Ordering::Relaxed) > header_bytes {
            return Err(Condition::Cancelled.into());
        }
        Ok(())
    };
    let fence = Fence::with_interval(&probe, Duration::ZERO);
    let input = ObservedRead {
        input: plan.metadata.reader_checked(&fence)?,
        bytes: &bytes,
    };
    let mut reader = super::read::metadata_reader(input, plan.table);
    let error = super::read::decode_metadata(&mut reader, &["S0".into()], &fence).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    assert!((header_bytes + 1..=64 * 1024 + header_bytes).contains(&bytes.load(Ordering::Relaxed)));
    condition_design(&plan, Default::default())?;
    Ok(())
}
