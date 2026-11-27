//! Compare structural bounds against actual pinned native formula expansion.
use super::*;
use crate::{
    design::{DesignFit, PreparedDesign},
    metadata::{ColumnSpec, ColumnType, FrozenColumn, MetadataConfig},
};

fn table() -> (Vec<String>, Vec<Vec<String>>, Vec<String>, MetadataConfig) {
    let headers = ["condition", "batch", "age", "dose"]
        .map(str::to_owned)
        .to_vec();
    let rows = (0..32)
        .map(|i| {
            vec![
                if i % 2 == 0 { "A" } else { "B" }.into(),
                if i % 4 < 2 { "X" } else { "Y" }.into(),
                (i + 1).to_string(),
                (i * i + 2).to_string(),
            ]
        })
        .collect();
    let ids = (0..32).map(|i| format!("S{i}")).collect();
    let mut schema = MetadataConfig::default();
    for name in ["age", "dose"] {
        schema
            .columns
            .insert(name.into(), ColumnSpec::new(ColumnType::Numeric));
    }
    (headers, rows, ids, schema)
}

fn prepare_frame(
    headers: &[String],
    rows: &[Vec<String>],
    ids: &[String],
    schema: &MetadataConfig,
) -> Result<PreparedDesign> {
    PreparedDesign::prepare(
        headers,
        rows,
        ids,
        "~ .",
        schema,
        DesignFit::Correlation(CorrelationModelLimits::default()),
        &Fence::never(),
    )
}

#[test]
fn bounds_cover_native_standard_and_expanded_models_including_transform_dots() -> Result<()> {
    let (headers, rows, ids, schema) = table();
    // The common frame includes every declared variable so the independent
    // native builder and the estimator agree on what dot may reference.
    let prepared = prepare_frame(&headers, &rows, &ids, &schema)?;
    for formula in [
        "~ 1",
        "~ age + condition",
        "~ 0 + condition",
        "~ condition * batch",
        "~ (condition + age) * (batch + dose)",
        "~ condition:batch:age",
        "~ condition / batch / age",
        "~ batch %in% condition",
        "~ (condition + batch + age)^2",
        "~ condition * batch - condition:batch",
        "~ (condition + batch - batch) * age",
        "~ condition -- batch + - age",
        "~ I(age^2) + condition",
        "~ scale(age) + log2(dose)",
        "~ poly(age, 3) + condition",
        "~ poly(age, degree=2, raw=TRUE) * batch",
        "~ relevel(condition, ref='B')",
        "~ factor(condition, levels=c('A','B','unused'))",
        "~ as.ordered(batch) + age",
        "~ .",
        "~ .^2",
        "~ poly(age, 3) + .",
        "~ poly(age, 2) * .",
        "~ . * poly(age, 2)",
        "~ (poly(age, 2) + batch)^2",
        "~ age * condition^2",
        "~ relevel(condition, ref='B') * .",
        "~ poly(age,3) - poly(age,3) + 1",
        "~ factor(condition, levels=c('A','B','unused')) - factor(condition, levels=c('A','B','unused')) + 1",
    ] {
        let estimate = CorrelationModelLimits::default().preflight(
            formula,
            &prepared.contract.metadata,
            ids.len(),
            &Fence::never(),
        )?;
        let actual = rsdeseq2::design::expanded_formula_design_with_offsets_from_model_frame(
            formula,
            &prepared.frame,
        )
        .with_context(|| formula.to_string())?;
        let frame_columns = actual.model_frame.numeric_covariates.len()
            + actual
                .model_frame
                .factors
                .iter()
                .map(|factor| factor.levels.as_ref().map_or(ids.len(), Vec::len))
                .sum::<usize>();
        assert!(
            estimate.columns_bound >= frame_columns as u64,
            "{formula}: native frame has {frame_columns} columns"
        );
        for design in [
            &actual.design.standard_design,
            &actual.design.expanded_design,
        ] {
            for name in design.coefficient_names().context("native names missing")? {
                assert!(
                    name.len() as u64 <= estimate.coefficient_name_bytes_bound,
                    "{formula}: coefficient name exceeds its bound"
                );
            }
            assert!(
                estimate.columns_bound >= design.n_coefficients() as u64,
                "{formula}: estimated {} columns, actual {}",
                estimate.columns_bound,
                design.n_coefficients()
            );
            assert!(
                estimate.memory_bytes >= (design.matrix().len() * 8) as u64,
                "{formula}"
            );
        }
    }
    Ok(())
}

#[test]
fn large_numeric_cohort_is_not_charged_its_whole_table_for_each_coefficient() -> Result<()> {
    let samples = 2048;
    let headers = (0..24).map(|i| format!("x{i}")).collect::<Vec<_>>();
    let ids = (0..samples).map(|i| format!("S{i}")).collect::<Vec<_>>();
    let rows = (0..samples)
        .map(|i| {
            (0..headers.len())
                .map(|j| {
                    ((i + 1) as f64 * (j + 1) as f64 * 0.12345)
                        .sin()
                        .to_string()
                })
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let mut schema = MetadataConfig::default();
    for name in &headers {
        schema
            .columns
            .insert(name.clone(), ColumnSpec::new(ColumnType::Numeric));
    }
    let metadata = FrozenMetadata::resolve(&headers, &rows, "~ .", &schema)?;
    let limits = CorrelationModelLimits {
        max_expansion_bytes: 64 * 1024 * 1024,
    };
    let estimate = limits.preflight("~ .", &metadata, samples, &Fence::never())?;
    let encoded = json_size_checked(&metadata, &rnaa_runtime::Fence::never())?;
    assert!(encoded * estimate.columns_bound * 8 > limits.max_expansion_bytes);
    assert!(estimate.memory_bytes < limits.max_expansion_bytes);
    let actual = PreparedDesign::prepare(
        &headers,
        &rows,
        &ids,
        "~ .",
        &schema,
        DesignFit::Correlation(limits),
        &Fence::never(),
    )?;
    let unchanged = prepare_frame(&headers, &rows, &ids, &schema)?;
    assert_eq!(actual.contract, unchanged.contract);
    assert_eq!(actual.contract.rank, 25);

    let mut doubled = metadata;
    for column in doubled.columns.values_mut() {
        if let FrozenColumn::Numeric { values } = column {
            values.extend_from_within(..);
        }
    }
    let larger = CorrelationModelLimits::default().preflight(
        "~ .",
        &doubled,
        samples * 2,
        &Fence::never(),
    )?;
    assert_eq!(estimate.columns_bound, larger.columns_bound);
    assert_eq!(
        estimate.coefficient_name_bytes_bound,
        larger.coefficient_name_bytes_bound
    );
    assert!(larger.memory_bytes > estimate.memory_bytes);
    Ok(())
}

#[test]
fn frame_name_bound_covers_long_labels_and_nested_native_transform_names() -> Result<()> {
    let (headers, mut rows, ids, schema) = table();
    let a = format!("control_{}", "β\"\\".repeat(300));
    let b = format!("treated_{}", "δ".repeat(700));
    for (index, row) in rows.iter_mut().enumerate() {
        row[0] = if index % 2 == 0 { a.clone() } else { b.clone() };
    }
    let prepared = prepare_frame(&headers, &rows, &ids, &schema)?;
    let reference = serde_json::to_string(&a)?;
    // This test isolates the name bound. The independent column guard purposely
    // overcounts literal transform arguments; long references can therefore
    // exceed the convenience API's ordinary allowance before native execution.
    let limits = CorrelationModelLimits {
        max_expansion_bytes: 1024 * 1024 * 1024 * 1024,
    };
    let mut repeated = prepared.contract.metadata.clone();
    for column in repeated.columns.values_mut() {
        match column {
            FrozenColumn::Numeric { values } => values.extend_from_within(..),
            FrozenColumn::Factor { values, .. } => values.extend_from_within(..),
        }
    }
    let mut verified = 0;
    for formula in [
        "~ condition * batch".into(),
        "~ poly(age, 3) * condition".into(),
        "~ ordered(condition) * batch".into(),
        format!("~ relevel(condition, ref={reference}) * age"),
        format!("~ relevel(as.factor(condition), ref={reference}) * batch"),
        format!("~ relevel(relevel(condition, ref={reference}), ref={reference})"),
    ] {
        let estimate = limits.preflight(
            &formula,
            &prepared.contract.metadata,
            ids.len(),
            &Fence::never(),
        )?;
        let larger = limits.preflight(&formula, &repeated, ids.len() * 2, &Fence::never())?;
        assert_eq!(
            estimate.coefficient_name_bytes_bound,
            larger.coefficient_name_bytes_bound
        );
        let native = rsdeseq2::design::expanded_formula_design_with_offsets_from_model_frame(
            &formula,
            &prepared.frame,
        )
        .with_context(|| formula.clone())?;
        for design in [
            &native.design.standard_design,
            &native.design.expanded_design,
        ] {
            for name in design.coefficient_names().context("native names missing")? {
                assert!(
                    name.len() as u64 <= estimate.coefficient_name_bytes_bound,
                    "{formula}: {} bytes exceeds {}",
                    name.len(),
                    estimate.coefficient_name_bytes_bound
                );
            }
        }
        verified += 1;
    }
    assert_eq!(verified, 6);
    Ok(())
}

#[test]
fn generated_small_operator_combinations_never_undercount_native_columns() -> Result<()> {
    let (headers, rows, ids, schema) = table();
    let prepared = prepare_frame(&headers, &rows, &ids, &schema)?;
    let bases = [
        "age",
        "dose",
        "condition",
        "batch",
        "(condition+age)",
        "poly(age,2)",
    ];
    let mut verified = 0;
    for left in bases {
        for right in bases {
            for operator in ["*", ":", "/", "%in%"] {
                let formula = format!("~ {left} {operator} {right}");
                let estimate = CorrelationModelLimits::default().preflight(
                    &formula,
                    &prepared.contract.metadata,
                    ids.len(),
                    &Fence::never(),
                )?;
                let Ok(actual) =
                    rsdeseq2::design::expanded_formula_design_with_offsets_from_model_frame(
                        &formula,
                        &prepared.frame,
                    )
                else {
                    // This oracle checks bounds for the engine's accepted subset;
                    // unsupported combinations never produce a native matrix.
                    continue;
                };
                assert!(
                    estimate.columns_bound >= actual.design.standard_design.n_coefficients() as u64,
                    "{formula}"
                );
                assert!(
                    estimate.columns_bound >= actual.design.expanded_design.n_coefficients() as u64,
                    "{formula}"
                );
                for design in [
                    &actual.design.standard_design,
                    &actual.design.expanded_design,
                ] {
                    for name in design.coefficient_names().context("native names missing")? {
                        assert!(
                            name.len() as u64 <= estimate.coefficient_name_bytes_bound,
                            "{formula}: coefficient name exceeds its bound"
                        );
                    }
                }
                verified += 1;
            }
        }
    }
    assert!(
        verified >= 40,
        "native accepted only {verified} combinations"
    );
    Ok(())
}

#[test]
fn source_depth_quotes_flat_terms_and_arithmetic_are_bounded_without_recursion_growth() -> Result<()>
{
    let (headers, rows, ids, schema) = table();
    let metadata = FrozenMetadata::resolve(&headers, &rows, "~ .", &schema)?;
    let limits = CorrelationModelLimits::default();
    for source in [
        format!("~ {}age{}", "(".repeat(65), ")".repeat(65)),
        "~ 1 ".repeat(20_000),
    ] {
        assert!(limits.validate_source(&source).is_err());
    }
    assert!(
        limits
            .validate_source("~ relevel(condition, ref='α + ( * / ^')")
            .is_ok()
    );
    assert!(
        limits
            .validate_source("~ relevel(condition, ref='unclosed)")
            .is_err()
    );
    let flat = format!("~ {}", vec!["age"; 1000].join("+"));
    limits.preflight(&flat, &metadata, ids.len(), &Fence::never())?;
    // Arithmetic inside a transform is not a formula interaction power.
    let plain = limits.preflight("~ I(age^16)", &metadata, ids.len(), &Fence::never())?;
    let power = limits.preflight(
        "~ (age + dose + batch)^3",
        &metadata,
        ids.len(),
        &Fence::never(),
    )?;
    assert!(power.columns_bound > plain.columns_bound);
    assert!(
        limits
            .preflight(
                "~ (age+dose)^9999999999999999999999999999999999999999",
                &metadata,
                ids.len(),
                &Fence::never()
            )
            .is_err()
    );
    Ok(())
}

#[test]
fn insufficient_limits_overflow_and_cancellation_are_explicit_and_do_not_change_science()
-> Result<()> {
    let (headers, rows, ids, schema) = table();
    let formula = "~ age + condition";
    let fit = |engine| {
        PreparedDesign::prepare(
            &headers,
            &rows,
            &ids,
            formula,
            &schema,
            engine,
            &Fence::never(),
        )
    };
    let reference = fit(DesignFit::DifferentialExpression(&[]))?;
    let actual = fit(DesignFit::Correlation(CorrelationModelLimits {
        max_expansion_bytes: 1024 * 1024,
    }))?;
    assert_eq!(reference.contract.matrix, actual.contract.matrix);
    assert_eq!(
        reference.contract.coefficient_names,
        actual.contract.coefficient_names
    );
    assert!(
        fit(DesignFit::Correlation(CorrelationModelLimits {
            max_expansion_bytes: 1,
        }))
        .is_err()
    );
    let metadata = &actual.contract.metadata;
    assert!(
        CorrelationModelLimits::default()
            .preflight(formula, metadata, usize::MAX, &Fence::never())
            .is_err()
    );
    let error = CorrelationModelLimits::default()
        .preflight(
            formula,
            metadata,
            ids.len(),
            &Fence::new(&|| Err(Condition::Cancelled.with_message("cancelled formula planning"))),
        )
        .unwrap_err();
    assert_eq!(
        rnaa_runtime::error::condition(&error),
        Some(Condition::Cancelled)
    );
    Ok(())
}

#[test]
fn malformed_adjacent_calls_and_quoted_syntax_never_panic_in_preflight() -> Result<()> {
    let (headers, rows, ids, schema) = table();
    let metadata = FrozenMetadata::resolve(&headers, &rows, "~ .", &schema)?;
    let atoms = [
        "age",
        "(age)(dose)",
        "poly(age)(dose)",
        "poly(age,2)(dose)",
        "poly(age,2)age",
        "poly('(')",
        "poly(`)`)",
        "'('",
        "`age)`",
    ];
    for left in atoms {
        for right in atoms {
            for operator in ["+", "*", ":", "/", "%in%"] {
                let formula = format!("~ {left} {operator} {right}");
                let result = std::panic::catch_unwind(|| {
                    CorrelationModelLimits::default().preflight(
                        &formula,
                        &metadata,
                        ids.len(),
                        &Fence::never(),
                    )
                });
                assert!(
                    result.is_ok(),
                    "guard panicked for malformed source: {formula}"
                );
                // Resource inspection may defer unsupported grammar to the native
                // validator; it must never crash while doing so.
            }
        }
    }
    Ok(())
}
