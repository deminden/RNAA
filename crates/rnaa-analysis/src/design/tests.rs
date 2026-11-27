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

fn inputs() -> (Vec<String>, Vec<Vec<String>>, Vec<String>, MetadataConfig) {
    let mut schema = MetadataConfig::default();
    schema
        .columns
        .insert("age".into(), ColumnSpec::new(ColumnType::Numeric));
    (
        vec!["condition".into(), "age".into()],
        (0..8)
            .map(|i| {
                vec![
                    if i < 4 { "1".into() } else { "2".into() },
                    (20 + i).to_string(),
                ]
            })
            .collect(),
        (0..8).map(|i| format!("S{i}")).collect(),
        schema,
    )
}
#[test]
fn explicit_numeric_and_factor_contracts_share_the_exact_model_and_reference() -> Result<()> {
    let (headers, rows, ids, mut schema) = inputs();
    schema.columns.insert(
        "condition".into(),
        ColumnSpec {
            kind: ColumnType::Factor,
            levels: vec!["2".into(), "1".into()],
            reference: Some("2".into()),
        },
    );
    let contrast = condition_contrast();
    let de = PreparedDesign::prepare(
        &headers,
        &rows,
        &ids,
        "~ age + condition",
        &schema,
        DesignFit::DifferentialExpression(std::slice::from_ref(&contrast)),
        &Fence::never(),
    )?;
    let corr = PreparedDesign::prepare(
        &headers,
        &rows,
        &ids,
        "~ age + condition",
        &schema,
        DesignFit::Correlation(CorrelationModelLimits::default()),
        &Fence::never(),
    )?;
    assert_eq!(de.contract.matrix, corr.contract.matrix);
    assert_eq!(de.contract.factor_references["condition"], "2");
    assert_eq!(de.contract.rank, 3);
    assert_eq!(de.contract.residual_degrees_of_freedom, 5);
    assert_eq!(de.contract.contrasts[0].weights.len(), 3);
    let intercept = PreparedDesign::prepare(
        &headers,
        &rows,
        &ids,
        "~ 1",
        &schema,
        DesignFit::DifferentialExpression(&[]),
        &Fence::never(),
    )?;
    assert_eq!(intercept.contract.matrix, vec![1.0; 8]);
    Ok(())
}
#[test]
fn rank_replication_and_contrast_fail_before_expression_fitting() -> Result<()> {
    let (headers, mut rows, ids, schema) = inputs();
    for row in &mut rows {
        row[1] = row[0].clone();
    }
    let error = PreparedDesign::prepare(
        &headers,
        &rows,
        &ids,
        "~ age + condition",
        &schema,
        DesignFit::DifferentialExpression(&[]),
        &Fence::never(),
    )
    .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InvalidInput));
    let contrast = condition_contrast();
    let few = vec![
        vec!["1".into(), "20".into()],
        vec!["2".into(), "21".into()],
        vec!["2".into(), "22".into()],
    ];
    assert_eq!(
        condition(
            &PreparedDesign::prepare(
                &headers,
                &few,
                &ids[..3],
                "~ condition",
                &schema,
                DesignFit::DifferentialExpression(std::slice::from_ref(&contrast)),
                &Fence::never(),
            )
            .unwrap_err()
        ),
        Some(Condition::InvalidInput),
    );
    let mut missing = contrast;
    missing.level_a = "absent".into();
    assert!(
        PreparedDesign::prepare(
            &headers,
            &rows,
            &ids,
            "~ condition",
            &schema,
            DesignFit::DifferentialExpression(&[missing]),
            &Fence::never(),
        )
        .is_err()
    );
    assert_eq!(
        condition(
            &PreparedDesign::prepare(
                &headers,
                &few[..2],
                &ids[..2],
                "~ condition",
                &schema,
                DesignFit::DifferentialExpression(&[]),
                &Fence::never(),
            )
            .unwrap_err()
        ),
        Some(Condition::InvalidInput),
    );
    Ok(())
}
#[test]
fn transforms_and_dot_use_declared_roles_and_offsets_are_not_silently_ignored() -> Result<()> {
    let (headers, rows, ids, schema) = inputs();
    let squared = PreparedDesign::prepare(
        &headers,
        &rows,
        &ids,
        "~ I(age^2) + condition",
        &schema,
        DesignFit::Correlation(CorrelationModelLimits::default()),
        &Fence::never(),
    )?;
    assert_eq!(squared.contract.rank, 3);
    assert!(
        PreparedDesign::prepare(
            &headers,
            &rows,
            &ids,
            "~ condition + offset(age)",
            &schema,
            DesignFit::Correlation(CorrelationModelLimits::default()),
            &Fence::never(),
        )
        .is_err()
    );
    let offset = PreparedDesign::prepare(
        &headers,
        &rows,
        &ids,
        "~ condition + offset(age)",
        &schema,
        DesignFit::DifferentialExpression(&[]),
        &Fence::never(),
    )?;
    assert_eq!(
        offset.contract.offsets,
        (20..28).map(f64::from).collect::<Vec<_>>()
    );
    assert_eq!(
        PreparedDesign::prepare(
            &headers,
            &rows,
            &ids,
            "~ .",
            &schema,
            DesignFit::Correlation(CorrelationModelLimits::default()),
            &Fence::never(),
        )?
        .contract
        .matrix
        .len(),
        24
    );
    let contrast = condition_contrast();
    let releveled = PreparedDesign::prepare(
        &headers,
        &rows,
        &ids,
        "~ relevel(condition, ref='2')",
        &schema,
        DesignFit::DifferentialExpression(std::slice::from_ref(&contrast)),
        &Fence::never(),
    )?;
    assert_eq!(
        releveled.contract.contrasts[0].reference.as_deref(),
        Some("2")
    );
    assert_eq!(releveled.contract.contrasts[0].weights, vec![0.0, 1.0]);
    let indicators = PreparedDesign::prepare(
        &headers,
        &rows,
        &ids,
        "~ 0 + condition",
        &schema,
        DesignFit::DifferentialExpression(std::slice::from_ref(&contrast)),
        &Fence::never(),
    )?;
    assert_eq!(indicators.contract.contrasts[0].reference, None);
    assert_eq!(indicators.contract.contrasts[0].weights, vec![1.0, -1.0]);
    Ok(())
}

#[test]
fn correlation_design_preserves_interactions_and_no_intercept_models() -> Result<()> {
    let (mut headers, mut rows, ids, schema) = inputs();
    headers.push("batch".into());
    for (index, row) in rows.iter_mut().enumerate() {
        row.push((if index % 2 == 0 { "A" } else { "B" }).into());
    }
    let prepare = |formula| {
        PreparedDesign::prepare(
            &headers,
            &rows,
            &ids,
            formula,
            &schema,
            DesignFit::Correlation(CorrelationModelLimits::default()),
            &Fence::never(),
        )
    };
    assert_eq!(prepare("~ batch * condition")?.contract.rank, 4);
    assert_eq!(
        prepare("~ 0 + age")?.contract.matrix,
        (20..28).map(f64::from).collect::<Vec<_>>()
    );
    assert!(prepare("~ missing").is_err());
    Ok(())
}
