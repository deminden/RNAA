use super::super::{
    io_budget::OutputBudget,
    limits::BoundedMatrixReader,
    residualize::{residual_basis, residualize_row},
};
use super::plan::AdjustmentPlan;
use crate::design::ScientificDesign;
use anyhow::{Context, Result, bail};
use nalgebra::DMatrix;
use rnaa_core::{
    AdjustedMatrix, ProjectPaths,
    metadata::MetadataConfig,
    util::{publish_file_checked, write_json_pretty_checked},
};
use std::{
    collections::BTreeSet,
    fs::{self, File},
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
    check()?;
    plan.verify_model(model, schema, check)?;
    let output = paths.corr_dir.join("adjusted_matrix.tsv");
    let model_output = paths.corr_dir.join("model_design.json");
    for path in std::iter::once(&output).chain(model.map(|_| &model_output)) {
        let target = destination(path)?;
        for input in std::iter::once(&plan.matrix).chain(plan.metadata.iter()) {
            if fs::canonicalize(&input.path)? == target {
                bail!("adjustment output cannot replace an input file");
            }
        }
    }
    if let Some(metadata) = &plan.metadata
        && !metadata.matches_file_checked(check)?
    {
        bail!("adjustment metadata changed after admission");
    }
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .buffer_capacity(64 * 1024)
        .from_reader(BoundedMatrixReader::for_adjustment(
            plan.matrix.reader_checked(check)?,
            plan.shape,
        ));
    let samples = reader
        .headers()?
        .iter()
        .skip(1)
        .map(str::to_owned)
        .collect::<Vec<_>>();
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
    let mut record = csv::StringRecord::new();
    publish_file_checked(
        &output,
        |staged| {
            let budget = OutputBudget::new(plan.matrix_output_bytes, "adjustment matrix");
            let mut writer = csv::WriterBuilder::new()
                .delimiter(b'\t')
                .from_writer(budget.writer(File::create(staged)?, check));
            writer.write_record(
                std::iter::once("gene_id").chain(samples.iter().map(String::as_str)),
            )?;
            while reader.read_record(&mut record)? {
                if genes.len().is_multiple_of(256) {
                    check()?;
                }
                if record.is_empty() {
                    continue;
                }
                let gene = record.get(0).unwrap_or_default();
                if gene.trim().is_empty() || !seen.insert(gene.to_owned()) {
                    bail!("matrix contains duplicate or empty gene IDs");
                }
                let values = record
                    .iter()
                    .skip(1)
                    .map(|field| {
                        field
                            .parse::<f64>()
                            .with_context(|| format!("failed to parse float '{field}'"))
                    })
                    .collect::<Result<Vec<_>>>()?;
                if values.len() != samples.len() || values.iter().any(|value| !value.is_finite()) {
                    bail!("matrix values must be finite and match sample dimensions");
                }
                let adjusted = residualize_row(&values, basis.as_ref());
                if adjusted.iter().any(|value| !value.is_finite()) {
                    bail!("adjusted matrix values must be finite");
                }
                let mut fields = Vec::with_capacity(adjusted.len() + 1);
                fields.push(gene.to_owned());
                fields.extend(adjusted.iter().map(|value| value.to_string()));
                writer.write_record(&fields)?;
                genes.push(gene.to_owned());
            }
            if genes.len() != plan.estimate.genes {
                bail!("matrix shape changed during adjustment");
            }
            writer.flush()?;
            reader.into_inner().into_inner().finish()?;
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
