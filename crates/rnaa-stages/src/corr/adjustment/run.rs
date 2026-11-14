use super::super::{
    matrix_input::Rows,
    residualize::{residual_basis, residualize_row},
};
use super::plan::AdjustmentPlan;
use crate::design::ScientificDesign;
use crate::matrix_source::MatrixSource;
use anyhow::{Context, Result, bail};
use nalgebra::DMatrix;
use rnaa_core::{
    AdjustedMatrix, ProjectPaths,
    metadata::MetadataConfig,
    util::{publish_file_checked, write_json_pretty_checked},
};
use rnaa_formats::matrix_h5::MatrixWriter;
use std::{
    collections::BTreeSet,
    fs::{self},
    path::{Path, PathBuf},
};

fn destination(path: &Path) -> Result<PathBuf> {
    match fs::canonicalize(path) {
        Ok(path) => Ok(path),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => {
            let parent = path
                .parent()
                .filter(|parent| !parent.as_os_str().is_empty())
                .unwrap_or(Path::new("."));
            Ok(fs::canonicalize(parent)?.join(
                path.file_name()
                    .context("adjustment output has no file name")?,
            ))
        }
        Err(error) => Err(error.into()),
    }
}

/// The caller owns shared admission and publishes the complete output generation.
/// Each file is replaced only after its bounded writer and source checks succeed.
pub fn adjust_matrix_with_plan_checked(
    plan: &AdjustmentPlan,
    model: Option<&ScientificDesign>,
    schema: &MetadataConfig,
    paths: &ProjectPaths,
    check: &impl Fn() -> Result<()>,
) -> Result<AdjustedMatrix> {
    adjust_matrix_read_source_with_plan_checked(
        plan,
        MatrixSource::Original(&plan.matrix),
        model,
        schema,
        paths,
        check,
    )
}

pub fn adjust_matrix_read_source_with_plan_checked(
    plan: &AdjustmentPlan,
    source: MatrixSource<'_>,
    model: Option<&ScientificDesign>,
    schema: &MetadataConfig,
    paths: &ProjectPaths,
    check: &impl Fn() -> Result<()>,
) -> Result<AdjustedMatrix> {
    check()?;
    plan.verify_read_source(source)?;
    source.validate_work(plan.execution_request(paths)?)?;
    plan.verify_model(model, schema, check)?;
    let output = paths.corr_dir.join("adjusted_matrix.h5");
    let model_output = paths.corr_dir.join("model_design.json");
    for path in std::iter::once(&output).chain(model.map(|_| &model_output)) {
        let target = destination(path)?;
        for input in std::iter::once(&plan.matrix).chain(plan.metadata.iter()) {
            if fs::canonicalize(&input.path)? == target {
                bail!("adjustment output cannot replace an input file");
            }
        }
        if let Some(physical) = source.representation().map(|plan| plan.physical())
            && fs::canonicalize(&physical.path)? == target
        {
            bail!("adjustment output cannot replace a converted input file");
        }
    }
    if let Some(metadata) = &plan.metadata
        && !metadata.matches_file_checked(check)?
    {
        bail!("adjustment metadata changed after admission");
    }
    let mut reader = Rows::open_source(source, plan.shape, false, check)?;
    let samples = reader.samples().to_vec();
    if samples.len() != plan.estimate.samples
        || samples.iter().any(|id| id.trim().is_empty())
        || samples.iter().collect::<BTreeSet<_>>().len() != samples.len()
    {
        bail!("matrix contains duplicate or empty sample IDs");
    }
    let basis = model
        .map(|model| {
            if samples != model.samples {
                bail!("adjustment model sample identities/order differ from its matrix");
            }
            schema.validate()?;
            let design = DMatrix::from_row_slice(
                samples.len(),
                model.coefficient_names.len(),
                &model.matrix,
            );
            check()?;
            let basis = residual_basis(&design)?;
            check()?;
            if basis.as_ref().map_or(0, |(_, rank)| *rank) != model.rank {
                bail!("adjustment model rank differs from its frozen contract");
            }
            Ok(basis)
        })
        .transpose()?
        .flatten();
    let mut genes = Vec::new();
    let mut seen = BTreeSet::new();
    publish_file_checked(
        &output,
        |staged| {
            let binary = super::super::matrix_input::expression_plan(plan.shape)?;
            let mut writer = MatrixWriter::create(staged, binary, plan.matrix_output_bytes, check)?;
            while let Some((gene, values)) = reader.next()? {
                if genes.len().is_multiple_of(256) {
                    check()?;
                }
                if gene.trim().is_empty() || !seen.insert(gene.to_owned()) {
                    bail!("matrix contains duplicate or empty gene IDs");
                }
                let adjusted = residualize_row(&values, basis.as_ref());
                if adjusted.iter().any(|value| !value.is_finite()) {
                    bail!("adjusted matrix values must be finite");
                }
                writer.push_f64(&adjusted, check)?;
                genes.push(gene.to_owned());
            }
            if genes.len() != plan.estimate.genes {
                bail!("matrix shape changed during adjustment");
            }
            writer.finish(&genes, &samples, None, check)?;
            reader.finish()?;
            plan.verify_sources(check)?;
            if let Some(model) = model {
                write_json_pretty_checked(
                    &model_output,
                    &model.contract_view(schema),
                    Some(plan.model_output_bytes()),
                    check,
                )?;
            }
            Ok(())
        },
        check,
    )?;
    Ok(AdjustedMatrix {
        matrix_path: output,
        genes,
        samples,
    })
}
