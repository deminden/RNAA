use super::super::matrix_input::{Rows, check_destination, expression_plan};
use super::plan::AdjustmentPlan;
use crate::design::DesignContract;
use anyhow::Result;
use nalgebra::DMatrix;
use rnaa_analysis::residual::ResidualProjection;
use rnaa_formats::matrix_h5::MatrixWriter;
use rnaa_storage::Fence;
use rnaa_storage::{
    ProjectPaths,
    error::Condition,
    metadata::MetadataConfig,
    util::{publish_file, write_json_pretty_fenced},
};
use std::{collections::BTreeSet, path::PathBuf};

pub fn adjust_matrix(
    plan: &AdjustmentPlan,
    model: Option<&DesignContract>,
    schema: &MetadataConfig,
    paths: &ProjectPaths,
    fence: &Fence<'_>,
) -> Result<PathBuf> {
    fence.poll()?;
    plan.verify_model(model, schema, fence)?;
    let output = paths.corr_dir.join("adjusted_matrix.h5");
    let model_output = paths.corr_dir.join("model_design.json");
    for path in std::iter::once(&output).chain(model.map(|_| &model_output)) {
        check_destination(
            path,
            std::iter::once(&plan.matrix).chain(plan.metadata.iter()),
            "adjustment",
        )?;
    }
    if let Some(metadata) = &plan.metadata {
        metadata.require_current(fence, "adjustment metadata changed after admission")?;
    }
    let mut reader = Rows::open(&plan.matrix, plan.shape, false, fence)?;
    let samples = reader.samples();
    if samples.len() != plan.shape.samples {
        return Err(Condition::InputChanged
            .with_message("matrix sample count differs from its admitted shape"));
    }
    let mut basis = model
        .map(|model| {
            if samples != model.samples.as_slice() {
                return Err(Condition::InvalidInput.with_message(
                    "adjustment model sample identities/order differ from its matrix",
                ));
            }
            schema.validate()?;
            let design = DMatrix::from_row_slice(
                samples.len(),
                model.coefficient_names.len(),
                &model.matrix,
            );
            fence.poll()?;
            let basis = ResidualProjection::new(&design)?;
            fence.poll()?;
            if basis.rank() != model.rank {
                return Err(Condition::InvalidInput
                    .with_message("adjustment model rank differs from its frozen contract"));
            }
            Ok(basis)
        })
        .transpose()?;
    let mut genes = Vec::new();
    let mut seen = BTreeSet::new();
    publish_file(
        &output,
        |staged| {
            let binary = expression_plan(plan.shape, plan.shape.genes as u128)?;
            let mut writer = MatrixWriter::create(staged, binary, plan.matrix_output_bytes, fence)?;
            let mut values = Vec::with_capacity(plan.shape.samples);
            while let Some(gene) = reader.next_into(&mut values)? {
                fence.check()?;
                if gene.trim().is_empty() || !seen.insert(gene.to_owned()) {
                    return Err(Condition::InvalidInput
                        .with_message("matrix contains duplicate or empty gene IDs"));
                }
                if let Some(basis) = &mut basis {
                    basis.apply(&mut values)?;
                }
                if values.iter().any(|value| !value.is_finite()) {
                    return Err(Condition::InvalidInput
                        .with_message("adjusted matrix values must be finite"));
                }
                writer.push_f64(&values, fence)?;
                genes.push(gene);
                values.clear();
            }
            if genes.len() != plan.shape.genes {
                return Err(
                    Condition::InputChanged.with_message("matrix shape changed during adjustment")
                );
            }
            writer.finish(&genes, reader.samples(), None, fence)?;
            reader.finish()?;
            plan.verify_sources(fence)?;
            if let Some(model) = model {
                write_json_pretty_fenced(
                    &model_output,
                    &model.contract_view(schema),
                    Some(plan.model_output_bytes()),
                    fence,
                )?;
            }
            Ok(())
        },
        fence,
    )?;
    Ok(output)
}
