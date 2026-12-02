use super::*;
use rnaa_storage::{
    ContrastSpec, ManifestArtifact,
    error::condition,
    fingerprint::StageRequest,
    metadata::{ColumnSpec, ColumnType},
};
use std::fs;

fn sheet(path: &Path, decimal: bool, changed_note: bool) -> Result<()> {
    let mut text = "run_accession\tcondition\tage\tnotes\tread1_path\n".to_string();
    for i in 0..8 {
        text.push_str(&format!(
            "RUN{i}\t{}\t{}{}\t{}\t/location/{i}\n",
            if i < 4 { "01" } else { "1" },
            20 + i % 4,
            if decimal { ".0" } else { "" },
            if changed_note { "changed" } else { "original" }
        ));
    }
    fs::write(path, text)?;
    Ok(())
}
fn config() -> ProjectConfig {
    let mut config = ProjectConfig::default();
    config
        .metadata
        .columns
        .insert("age".into(), ColumnSpec::new(ColumnType::Numeric));
    config
}

#[test]
fn scientific_projection_keeps_normalized_used_values_and_effective_factor_coding() -> Result<()> {
    let temp = tempfile::tempdir()?;
    let path = temp.path().join("metadata.tsv");
    let mut config = config();
    let contrasts = vec![ContrastSpec::new(
        None,
        "condition".into(),
        "1".into(),
        "01".into(),
    )];
    sheet(&path, false, false)?;
    let fence = &Fence::never();
    let prepare = |config: &ProjectConfig| {
        let input = MetadataInputPlan::capture_checked(&path, None, fence)?;
        prepare_de(&input, "~ age + condition", &contrasts, config, fence)
            .map(|(plan, prepared)| (plan, prepared.contract))
    };
    let (plan, original) = prepare(&config)?;
    sheet(&path, true, true)?;
    config
        .metadata
        .columns
        .insert("notes".into(), ColumnSpec::new(ColumnType::Ignore));
    config
        .metadata
        .columns
        .insert("unused".into(), ColumnSpec::new(ColumnType::Numeric));
    config.metadata.minimum_replicates = 3;
    config.metadata.missing_values.push("not collected".into());
    let (changed_plan, equivalent) = prepare(&config)?;
    assert!(original.same_model(&equivalent));
    assert_eq!(plan.membership(), changed_plan.membership());
    assert_ne!(
        plan, changed_plan,
        "exact source metadata remains distinct provenance"
    );
    config.metadata.columns.insert(
        "condition".into(),
        ColumnSpec {
            kind: ColumnType::Factor,
            levels: vec!["01".into(), "1".into()],
            reference: Some("1".into()),
        },
    );
    let (_, relevelled) = prepare(&config)?;
    assert_ne!(original, relevelled);
    config.metadata.minimum_replicates = 5;
    assert!(
        prepare(&config).is_err(),
        "a reused request must still pass current replication policy"
    );
    Ok(())
}

#[test]
fn fixed_formulas_ignore_unused_covariates_but_dot_expansion_consumes_them() -> Result<()> {
    let temp = tempfile::tempdir()?;
    let path = temp.path().join("metadata.tsv");
    sheet(&path, false, false)?;
    let config = config();
    let fence = &Fence::never();
    let prepare = |formula: &str| {
        let input = MetadataInputPlan::capture_checked(&path, None, fence)?;
        Ok::<_, anyhow::Error>(prepare_de(&input, formula, &[], &config, fence)?.1.contract)
    };
    let fixed = prepare("~ condition")?;
    let expanded = prepare("~ .")?;
    assert_eq!(fixed.metadata.columns.len(), 1);
    assert_eq!(expanded.metadata.columns.len(), 2);
    let text = fs::read_to_string(&path)?.replace("\t20\t", "\t21\t");
    fs::write(&path, text)?;
    assert_eq!(fixed, prepare("~ condition")?);
    assert_ne!(expanded, prepare("~ .")?);
    Ok(())
}

#[test]
fn raw_witnesses_are_retained_without_changing_scientific_identity_or_overwriting_history()
-> Result<()> {
    for role in ["SAMPLESHEET_SOURCE", "QUANT_PROVENANCE:RUN1"] {
        let temp = tempfile::tempdir()?;
        let path = temp.path().join("samplesheet.tsv");
        fs::write(&path, "original source")?;
        let source = ManifestArtifact::snapshot(role, &path)?;
        let make = |input| AnalysisRequest {
            request: StageRequest::new("test", 1, true)
                .with_inputs(scientific_inputs(std::slice::from_ref(&input))),
            inputs: vec![input],
            policy: None,
            observations: Vec::new(),
        };
        let old = make(source);
        let root = temp.path().join("observations");
        let error = old
            .retain_metadata_witnesses_checked(&root, Some(0), &Fence::never())
            .unwrap_err();
        assert_eq!(condition(&error), Some(Condition::ResourceRefused));
        assert!(!root.exists());
        let retained = old.retain_metadata_witnesses_checked(&root, None, &Fence::never())?;
        fs::write(&path, "a later source with unchanged model values")?;
        let new = make(ManifestArtifact::snapshot(role, &path)?);
        assert_eq!(old.request.digest()?, new.request.digest()?);
        assert!(
            old.verify_inputs(&Fence::never()).is_err(),
            "raw source changes must still fence a running attempt"
        );
        assert!(retained[0].matches_file()?);
        let error = old
            .retain_metadata_witnesses_checked(&root, None, &Fence::never())
            .unwrap_err();
        assert_eq!(condition(&error), Some(Condition::InputChanged));
        let later = new.retain_metadata_witnesses_checked(&root, None, &Fence::never())?;
        assert_ne!(later[0].path, retained[0].path);
        fs::write(&path, "original source")?;
        fs::write(&retained[0].path, "corrupt observation")?;
        let error = old
            .retain_metadata_witnesses_checked(&root, None, &Fence::never())
            .unwrap_err();
        assert_eq!(condition(&error), Some(Condition::InputChanged));
        assert_eq!(
            fs::read_to_string(&retained[0].path)?,
            "corrupt observation"
        );
    }
    Ok(())
}
