use super::super::{
    limits::{BoundedMatrixReader, Shape},
    residualize::build_design_with_limits,
};
use super::{
    CorrelationModelInputPlan,
    plan::{input_memory, inspect_metadata},
};
use crate::design::{CorrelationModelLimits, PreparedDesign};
use crate::matrix_source::MatrixSource;
use anyhow::{Context, Result, bail};
use rnaa_core::{ManifestArtifact, metadata::MetadataConfig};
use std::{
    collections::{BTreeMap, BTreeSet},
    path::Path,
};

type Rows = BTreeMap<String, BTreeMap<String, String>>;

pub(super) fn read_samples_source(
    source: MatrixSource<'_>,
    header: Shape,
    check: &impl Fn() -> Result<()>,
) -> Result<Vec<String>> {
    let rows = super::super::matrix_input::Rows::open_source(source, header, true, check)?;
    let samples = rows.samples().to_vec();
    rows.finish()?;
    Ok(samples)
}

/// Bound an external matrix header before custom-cohort selection allocates it.
pub fn read_correlation_samples_checked(
    matrix: &Path,
    admitted_bytes: Option<u64>,
    maximum_bytes: u64,
    check: &impl Fn() -> Result<()>,
) -> Result<(Vec<String>, ManifestArtifact)> {
    let plan = super::CorrelationHeaderPlan::capture_checked(matrix, admitted_bytes, check)?;
    let estimated = plan.memory_bytes();
    if estimated > maximum_bytes {
        bail!(
            "correlation matrix header estimate {estimated} bytes exceeds its {maximum_bytes} byte allowance"
        );
    }
    let samples = plan.samples_checked(check)?;
    Ok((samples, plan.source().clone()))
}

pub(super) fn read_metadata(
    source: &ManifestArtifact,
    shape: Shape,
    check: &impl Fn() -> Result<()>,
) -> Result<Rows> {
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .buffer_capacity(64 * 1024)
        .from_reader(BoundedMatrixReader::for_model_metadata(
            source.reader_checked(check)?,
            shape,
        ));
    let headers = reader
        .headers()?
        .iter()
        .map(str::to_owned)
        .collect::<Vec<_>>();
    if headers.iter().any(|name| name.trim().is_empty())
        || headers.iter().collect::<BTreeSet<_>>().len() != headers.len()
    {
        bail!("samplesheet contains duplicate or empty column names");
    }
    let run_index = headers
        .iter()
        .position(|name| name == "sample_id")
        .or_else(|| headers.iter().position(|name| name == "run_accession"))
        .context("samplesheet missing sample_id or run_accession column")?;
    let mut records = BTreeMap::new();
    for (row_index, row) in reader.records().enumerate() {
        if row_index.is_multiple_of(256) {
            check()?;
        }
        let row = row?;
        let run = row
            .get(run_index)
            .context("invalid samplesheet row: missing sample identifier")?;
        if run.trim().is_empty() || records.contains_key(run) {
            bail!("duplicate or empty samplesheet run identifier '{run}'");
        }
        let mut values = BTreeMap::new();
        for (index, name) in headers.iter().enumerate() {
            if index > 0 && index.is_multiple_of(1024) {
                check()?;
            }
            values.insert(
                name.clone(),
                row.get(index)
                    .context("invalid samplesheet row width")?
                    .to_owned(),
            );
        }
        records.insert(run.to_owned(), values);
    }
    reader.into_inner().into_inner().finish()?;
    Ok(records)
}

pub(crate) fn load_samplesheet(path: &Path) -> Result<Rows> {
    let check = || Ok(());
    let (source, shape) = inspect_metadata(path, &check)?;
    let header = Shape {
        genes: 0,
        samples: 0,
        max_id: 0,
        id_bytes: 0,
        header_bytes: 0,
        max_record_bytes: 0,
    };
    let bytes = input_memory(header, &source, shape)?;
    if bytes >= CorrelationModelLimits::default().max_expansion_bytes {
        bail!("correlation metadata input estimate exceeds its default memory allowance");
    }
    read_metadata(&source, shape, &check)
}

/// The caller supplies admission and keeps the returned design's memory owned.
/// The declared allowance covers input preparation plus native expansion.
pub fn prepare_residualization_with_plan_checked(
    plan: &CorrelationModelInputPlan,
    formula: &str,
    schema: &MetadataConfig,
    limits: CorrelationModelLimits,
    check: &impl Fn() -> Result<()>,
) -> Result<PreparedDesign> {
    prepare_residualization_read_source_with_plan_checked(
        plan,
        MatrixSource::Original(&plan.matrix),
        formula,
        schema,
        limits,
        check,
    )
}

pub fn prepare_residualization_read_source_with_plan_checked(
    plan: &CorrelationModelInputPlan,
    source: MatrixSource<'_>,
    formula: &str,
    schema: &MetadataConfig,
    limits: CorrelationModelLimits,
    check: &impl Fn() -> Result<()>,
) -> Result<PreparedDesign> {
    plan.verify_read_source(source)?;
    let mut work = source.inspection_request()?;
    work.memory_bytes = work
        .memory_bytes
        .checked_add(limits.max_expansion_bytes)
        .context("correlation decoder and native model memory overflow")?;
    source.validate_work(work)?;
    limits.validate_source(formula)?;
    check()?;
    let expansion_bytes = limits
        .max_expansion_bytes
        .checked_sub(plan.input_memory_bytes())
        .filter(|remaining| *remaining > 0)
        .with_context(|| format!("correlation model input preparation estimate {} bytes does not fit within corr.max_memory_mb={} bytes with space for native expansion", plan.input_memory_bytes(), limits.max_expansion_bytes))?;
    let samples = read_samples_source(source, plan.header, check)?;
    let metadata = read_metadata(&plan.metadata, plan.table, check)?;
    check()?;
    let prepared = build_design_with_limits(
        &samples,
        &metadata,
        formula,
        schema,
        CorrelationModelLimits {
            max_expansion_bytes: expansion_bytes,
        },
    )?;
    check()?;
    plan.verify_sources_checked(check)?;
    source.verify(check)?;
    Ok(prepared)
}
