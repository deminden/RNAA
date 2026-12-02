use super::*;
use crate::metadata::{ColumnSpec, ColumnType};
use rnaa_runtime::error::condition;

fn condition_contrast() -> ContrastSpec {
    ContrastSpec {
        name: "effect".into(),
        factor: "condition".into(),
        level_a: "1".into(),
        level_b: "2".into(),
    }
}

struct ModelFixture {
    headers: Vec<String>,
    rows: Vec<Vec<String>>,
    ids: Vec<String>,
    schema: MetadataConfig,
}

impl ModelFixture {
    fn prepare(&self, formula: &str, fit: DesignFit<'_>) -> Result<PreparedDesign> {
        PreparedDesign::prepare(
            &self.headers,
            &self.rows,
            &self.ids,
            formula,
            &self.schema,
            fit,
            &Fence::never(),
        )
    }
}

fn inputs() -> ModelFixture {
    let mut schema = MetadataConfig::default();
    schema
        .columns
        .insert("age".into(), ColumnSpec::new(ColumnType::Numeric));
    ModelFixture {
        headers: vec!["condition".into(), "age".into()],
        rows: (0..8)
            .map(|i| {
                vec![
                    if i < 4 { "1".into() } else { "2".into() },
                    (20 + i).to_string(),
                ]
            })
            .collect(),
        ids: (0..8).map(|i| format!("S{i}")).collect(),
        schema,
    }
}

fn correlation() -> DesignFit<'static> {
    DesignFit::Correlation(CorrelationModelLimits::default())
}

#[test]
fn explicit_numeric_and_factor_contracts_share_the_exact_model_and_reference() -> Result<()> {
    let mut model = inputs();
    model.schema.columns.insert(
        "condition".into(),
        ColumnSpec {
            kind: ColumnType::Factor,
            levels: vec!["2".into(), "1".into()],
            reference: Some("2".into()),
        },
    );
    let contrast = condition_contrast();
    let de = model.prepare(
        "~ age + condition",
        DesignFit::DifferentialExpression(std::slice::from_ref(&contrast)),
    )?;
    let corr = model.prepare("~ age + condition", correlation())?;
    assert_eq!(de.contract.matrix, corr.contract.matrix);
    assert_eq!(de.contract.factor_references["condition"], "2");
    assert_eq!(de.contract.rank, 3);
    assert_eq!(de.contract.residual_degrees_of_freedom, 5);
    assert_eq!(de.contract.contrasts[0].weights.len(), 3);
    let intercept = model.prepare("~ 1", DesignFit::DifferentialExpression(&[]))?;
    assert_eq!(intercept.contract.matrix, vec![1.0; 8]);
    Ok(())
}
#[test]
fn rank_replication_and_contrast_fail_before_expression_fitting() -> Result<()> {
    let mut model = inputs();
    for row in &mut model.rows {
        row[1] = row[0].clone();
    }
    let error = model
        .prepare("~ age + condition", DesignFit::DifferentialExpression(&[]))
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InvalidInput));
    let contrast = condition_contrast();
    let mut missing = contrast.clone();
    missing.level_a = "absent".into();
    assert!(
        model
            .prepare("~ condition", DesignFit::DifferentialExpression(&[missing]))
            .is_err()
    );
    model.rows = vec![
        vec!["1".into(), "20".into()],
        vec!["2".into(), "21".into()],
        vec!["2".into(), "22".into()],
    ];
    model.ids.truncate(3);
    assert_eq!(
        condition(
            &model
                .prepare(
                    "~ condition",
                    DesignFit::DifferentialExpression(std::slice::from_ref(&contrast)),
                )
                .unwrap_err()
        ),
        Some(Condition::InvalidInput),
    );
    model.rows.truncate(2);
    model.ids.truncate(2);
    assert_eq!(
        condition(
            &model
                .prepare("~ condition", DesignFit::DifferentialExpression(&[]))
                .unwrap_err()
        ),
        Some(Condition::InvalidInput),
    );
    Ok(())
}
#[test]
fn transforms_and_dot_use_declared_roles_and_offsets_are_not_silently_ignored() -> Result<()> {
    let model = inputs();
    let squared = model.prepare("~ I(age^2) + condition", correlation())?;
    assert_eq!(squared.contract.rank, 3);
    assert!(
        model
            .prepare("~ condition + offset(age)", correlation())
            .is_err()
    );
    let offset = model.prepare(
        "~ condition + offset(age)",
        DesignFit::DifferentialExpression(&[]),
    )?;
    assert_eq!(
        offset.contract.offsets,
        (20..28).map(f64::from).collect::<Vec<_>>()
    );
    assert_eq!(
        model.prepare("~ .", correlation())?.contract.matrix.len(),
        24
    );
    let contrast = condition_contrast();
    let releveled = model.prepare(
        "~ relevel(condition, ref='2')",
        DesignFit::DifferentialExpression(std::slice::from_ref(&contrast)),
    )?;
    assert_eq!(
        releveled.contract.contrasts[0].reference.as_deref(),
        Some("2")
    );
    assert_eq!(releveled.contract.contrasts[0].weights, vec![0.0, 1.0]);
    let indicators = model.prepare(
        "~ 0 + condition",
        DesignFit::DifferentialExpression(std::slice::from_ref(&contrast)),
    )?;
    assert_eq!(indicators.contract.contrasts[0].reference, None);
    assert_eq!(indicators.contract.contrasts[0].weights, vec![1.0, -1.0]);
    Ok(())
}

#[test]
fn correlation_design_preserves_interactions_and_no_intercept_models() -> Result<()> {
    let mut model = inputs();
    model.headers.push("batch".into());
    for (index, row) in model.rows.iter_mut().enumerate() {
        row.push((if index % 2 == 0 { "A" } else { "B" }).into());
    }
    let prepare = |formula| model.prepare(formula, correlation());
    assert_eq!(prepare("~ batch * condition")?.contract.rank, 4);
    assert_eq!(
        prepare("~ 0 + age")?.contract.matrix,
        (20..28).map(f64::from).collect::<Vec<_>>()
    );
    assert!(prepare("~ missing").is_err());
    Ok(())
}
