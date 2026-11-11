//! Bound consumed bytes and preserve the existing typed design for valid inputs.
use super::*;
use crate::{
    analysis_request::correlation_request_checked,
    design::{CorrelationModelLimits, PreparedDesign, Purpose},
};
use anyhow::{Result, bail};
use rnaa_core::{ProjectConfig, metadata::MetadataConfig};
use std::{
    cell::Cell,
    fs,
    path::{Path, PathBuf},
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

#[test]
fn planned_inputs_match_the_original_design_and_request_witnesses() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (matrix, sheet) = inputs(root.path())?;
    let plan = preflight_model_inputs_checked(&matrix, &sheet, None, &|| Ok(()))?;
    let schema = MetadataConfig::default();
    let prepared = prepare_residualization_with_plan_checked(
        &plan,
        "~ condition",
        &schema,
        Default::default(),
        &|| Ok(()),
    )?;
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
    let original = PreparedDesign::new(
        &headers,
        &rows,
        &samples,
        "~ condition",
        &schema,
        &[],
        Purpose::Correlation,
    )?;
    assert_eq!(prepared.contract, original.contract);
    let mut config = ProjectConfig::default();
    config.corr.adjust = "residualize".into();
    config.corr.model = "~ condition".into();
    config.corr.max_memory_mb = 1;
    let request =
        correlation_request_checked(&matrix, &sheet, None, &config, None, None, &|| Ok(()))?;
    assert_eq!(
        &request.inputs[..2],
        &[plan.matrix_input().clone(), plan.metadata_input().clone()]
    );
    assert_eq!(
        request.correlation_design(),
        Some(&original.contract.scientific())
    );
    config.corr.max_memory_mb = 2;
    let larger =
        correlation_request_checked(&matrix, &sheet, None, &config, None, None, &|| Ok(()))?;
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
    let plan = preflight_model_inputs_checked(&matrix, &sheet, None, &|| Ok(()))?;
    let prepared = prepare_residualization_with_plan_checked(
        &plan,
        "~ condition",
        &MetadataConfig::default(),
        Default::default(),
        &|| Ok(()),
    )?;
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
        let plan = preflight_model_inputs_checked(&matrix, &sheet, None, &|| Ok(()))?;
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
        let error = prepare_residualization_with_plan_checked(
            &plan,
            "~ condition",
            &MetadataConfig::default(),
            Default::default(),
            &|| Ok(()),
        )
        .unwrap_err();
        let message = format!("{error:#}");
        assert!(
            message.contains(if change.contains("grow") || change == "metadata-header" {
                "admitted shape"
            } else {
                "differ"
            }),
            "{change}: {message}"
        );
    }
    Ok(())
}

#[test]
fn input_allowance_is_checked_before_allocating_or_reopening_sources() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (matrix, sheet) = inputs(root.path())?;
    let plan = preflight_model_inputs_checked(&matrix, &sheet, None, &|| Ok(()))?;
    fs::remove_file(matrix)?;
    fs::remove_file(sheet)?;
    let error = prepare_residualization_with_plan_checked(
        &plan,
        "~ condition",
        &MetadataConfig::default(),
        CorrelationModelLimits {
            max_expansion_bytes: plan.input_memory_bytes() - 1,
        },
        &|| Ok(()),
    )
    .unwrap_err();
    assert!(error.to_string().contains("input preparation estimate"));
    Ok(())
}

#[test]
fn custom_header_reading_has_its_own_limit_and_consumed_source_witness() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (matrix, _) = inputs(root.path())?;
    let (samples, witness) =
        read_correlation_samples_checked(&matrix, None, 1024 * 1024, &|| Ok(()))?;
    assert_eq!(samples, ["S0", "S1", "S2", "S3"]);
    assert_eq!(
        witness,
        rnaa_core::ManifestArtifact::snapshot("MATRIX", &matrix)?
    );
    fs::write(&matrix, format!("gene_id\t{}\n", "s".repeat(100_000)))?;
    let error =
        read_correlation_samples_checked(&matrix, None, 1024 * 1024, &|| Ok(())).unwrap_err();
    assert!(error.to_string().contains("header estimate"));
    Ok(())
}

#[test]
fn input_contract_revision_rejects_unproven_history_and_preserves_operational_reuse() -> Result<()>
{
    let root = tempfile::tempdir()?;
    let (matrix, sheet) = inputs(root.path())?;
    for adjust in ["none", "residualize"] {
        let mut config = ProjectConfig::default();
        config.corr.adjust = adjust.into();
        config.corr.model = "~ condition".into();
        config.corr.geneset = "all".into();
        let current =
            correlation_request_checked(&matrix, &sheet, None, &config, None, None, &|| Ok(()))?;
        let mut historical = serde_json::to_value(&current.request)?;
        assert_eq!(historical["parameters"]["input_contract_version"], 1);
        historical["parameters"]
            .as_object_mut()
            .unwrap()
            .remove("input_contract_version");
        let old: rnaa_core::fingerprint::StageRequest<crate::analysis_request::CorrOptions> =
            serde_json::from_value(historical.clone())?;
        assert_eq!(
            serde_json::to_value(&old)?,
            historical,
            "old descriptors remain readable without rewriting them"
        );
        assert_ne!(current.request.digest()?, old.digest()?);
        config.corr.max_memory_mb = 2;
        config.corr.threads = 1;
        let operational =
            correlation_request_checked(&matrix, &sheet, None, &config, None, None, &|| Ok(()))?;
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
    ] {
        fs::write(&sheet, invalid)?;
        let plan = preflight_model_inputs_checked(&matrix, &sheet, None, &|| Ok(()))?;
        let error = prepare_residualization_with_plan_checked(
            &plan,
            "~ condition",
            &MetadataConfig::default(),
            Default::default(),
            &|| Ok(()),
        )
        .unwrap_err();
        assert!(error.to_string().contains("duplicate or empty"));
    }
    fs::write(
        &sheet,
        "unused\tsample_id\tcondition\n\tS0\tA\n\tS1\tA\n\tS2\tB\n\tS3\tB\n",
    )?;
    let plan = preflight_model_inputs_checked(&matrix, &sheet, None, &|| Ok(()))?;
    prepare_residualization_with_plan_checked(
        &plan,
        "~ condition",
        &MetadataConfig::default(),
        Default::default(),
        &|| Ok(()),
    )?;
    Ok(())
}

#[test]
fn long_quoted_metadata_can_cancel_during_consumption() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (matrix, sheet) = inputs(root.path())?;
    let long = "x\"\"\t\n".repeat(300_000);
    fs::write(
        &sheet,
        format!("sample_id\tcondition\tunused\nS0\tA\t\"{long}\"\nS1\tA\tx\nS2\tB\tx\nS3\tB\tx\n"),
    )?;
    let plan = preflight_model_inputs_checked(&matrix, &sheet, None, &|| Ok(()))?;
    let calls = Cell::new(0);
    let error = super::read::read_metadata(&plan.metadata, plan.table, &|| {
        calls.set(calls.get() + 1);
        if calls.get() >= 4 {
            bail!("cancelled while consuming metadata");
        }
        Ok(())
    })
    .unwrap_err();
    assert!(format!("{error:#}").contains("cancelled while consuming metadata"));
    prepare_residualization_with_plan_checked(
        &plan,
        "~ condition",
        &MetadataConfig::default(),
        Default::default(),
        &|| Ok(()),
    )?;
    Ok(())
}
