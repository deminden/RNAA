use super::super::limits::{BoundedMatrixReader, Shape};
use super::CorrelationModelInputPlan;
use anyhow::{Context, Result};
use rnaa_analysis::design::{CorrelationModelLimits, DesignFit, PreparedDesign};
use rnaa_storage::Fence;
use rnaa_storage::{ManifestArtifact, error::Condition, metadata::MetadataConfig};
use std::{
    collections::{BTreeMap, BTreeSet},
    io::Read,
};

pub(super) struct ModelTable {
    pub samples: Vec<String>,
    pub headers: Vec<String>,
    pub rows: Vec<Vec<String>>,
}

pub(super) fn read_samples(
    source: &ManifestArtifact,
    header: Shape,
    fence: &Fence<'_>,
) -> Result<Vec<String>> {
    super::super::matrix_input::Rows::open(source, header, true, fence)?.finish()
}

pub(super) fn read_model(
    plan: &CorrelationModelInputPlan,
    fence: &Fence<'_>,
) -> Result<ModelTable> {
    let samples = read_samples(&plan.matrix, plan.header, fence)?;
    let mut reader = metadata_reader(plan.metadata.reader_checked(fence)?, plan.table);
    let (headers, rows) = decode_metadata(&mut reader, &samples, fence)?;
    reader.into_inner().into_inner().finish()?;
    Ok(ModelTable {
        samples,
        headers,
        rows,
    })
}

pub(super) fn metadata_reader<R: Read>(
    input: R,
    shape: Shape,
) -> csv::Reader<BoundedMatrixReader<R>> {
    csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .buffer_capacity(64 * 1024)
        .from_reader(BoundedMatrixReader::new(
            input,
            shape,
            "correlation model metadata",
        ))
}

pub(super) fn decode_metadata(
    reader: &mut csv::Reader<impl Read>,
    samples: &[String],
    fence: &Fence<'_>,
) -> Result<(Vec<String>, Vec<Vec<String>>)> {
    let header = reader.headers()?;
    let mut columns: Vec<_> = header.iter().enumerate().collect();
    columns.sort_unstable_by_key(|&(_, name)| name);
    if columns.iter().any(|(_, name)| name.trim().is_empty())
        || columns.windows(2).any(|pair| pair[0].1 == pair[1].1)
    {
        return Err(Condition::InvalidInput
            .with_message("samplesheet contains duplicate or empty column names"));
    }
    let run_index = header
        .iter()
        .position(|name| name == "sample_id")
        .or_else(|| header.iter().position(|name| name == "run_accession"))
        .ok_or_else(|| {
            Condition::InvalidInput
                .with_message("samplesheet missing sample_id or run_accession column")
        })?;
    let (indices, headers): (Vec<_>, Vec<_>) = columns
        .into_iter()
        .map(|(index, name)| (index, name.to_owned()))
        .unzip();
    let sample_indices: BTreeMap<_, _> = samples
        .iter()
        .enumerate()
        .map(|(position, sample)| (sample.as_str(), position))
        .collect();
    let mut seen = BTreeSet::new();
    let mut metadata = vec![None; samples.len()];
    let mut row = csv::StringRecord::new();
    while reader.read_record(&mut row)? {
        fence.check()?;
        let run = row
            .get(run_index)
            .context("invalid samplesheet row: missing sample identifier")?;
        if run.trim().is_empty() || !seen.insert(run.to_owned()) {
            return Err(Condition::InvalidInput.with_message(format_args!(
                "duplicate or empty samplesheet run identifier '{run}'"
            )));
        }
        if let Some(&index) = sample_indices.get(run) {
            let fields = indices
                .iter()
                .map(|&index| {
                    fence.check()?;
                    Ok(row
                        .get(index)
                        .context("invalid samplesheet row width")?
                        .to_owned())
                })
                .collect::<Result<_>>()?;
            metadata[index] = Some(fields);
        }
    }
    let rows = metadata
        .into_iter()
        .zip(samples)
        .map(|(row, sample)| {
            row.with_context(|| format!("sample '{sample}' missing from metadata"))
        })
        .collect::<Result<_>>()?;
    Ok((headers, rows))
}

pub fn prepare_residualization(
    plan: &CorrelationModelInputPlan,
    formula: &str,
    schema: &MetadataConfig,
    limits: CorrelationModelLimits,
    fence: &Fence<'_>,
) -> Result<PreparedDesign> {
    limits.validate_source(formula)?;
    fence.poll()?;
    let expansion_bytes = limits
        .max_expansion_bytes
        .checked_sub(plan.input_memory_bytes())
        .filter(|remaining| *remaining > 0)
        .ok_or_else(|| {
            Condition::ResourceRefused.with_message(format!(
                "correlation model input preparation estimate {} bytes does not fit within \
                 corr.max_memory_mb={} bytes with space for native expansion",
                plan.input_memory_bytes(),
                limits.max_expansion_bytes
            ))
        })?;
    let ModelTable {
        samples,
        headers,
        rows,
    } = read_model(plan, fence)?;
    let prepared = PreparedDesign::prepare(
        &headers,
        &rows,
        &samples,
        formula,
        schema,
        DesignFit::Correlation(CorrelationModelLimits {
            max_expansion_bytes: expansion_bytes,
        }),
        fence,
    )?;
    fence.poll()?;
    plan.verify_sources_checked(fence)?;
    Ok(prepared)
}
