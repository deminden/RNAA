//! One statistical unit per biological sample, with complete run membership.
use anyhow::{Context, Result, bail};
use rnaa_analysis::metadata::{self, MetadataConfig};
use rnaa_storage::{ContrastSpec, Fence, cohorts::IdentitySource, error::Condition, util};
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, BTreeSet},
    path::Path,
};

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct AnalysisSample {
    pub sample_id: String,
    pub identity_source: IdentitySource,
    pub runs: Vec<String>,
    pub metadata: BTreeMap<String, String>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SamplePlan {
    pub schema_version: u32,
    pub samples: Vec<AnalysisSample>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SampleMembership {
    pub sample_id: String,
    pub identity_source: IdentitySource,
    pub runs: Vec<String>,
}
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SampleMembershipPlan {
    pub schema_version: u32,
    pub samples: Vec<SampleMembership>,
}

struct SourceRun {
    run: String,
    identity_source: IdentitySource,
    metadata: BTreeMap<String, String>,
}

struct SampleColumns {
    headers: csv::StringRecord,
    required: BTreeSet<String>,
    run: usize,
    sample: Option<usize>,
    declared: Option<usize>,
    identity_source: Option<usize>,
}

impl SampleColumns {
    fn parse(
        headers: csv::StringRecord,
        design: &str,
        contrasts: &[ContrastSpec],
        schema: &MetadataConfig,
    ) -> Result<Self> {
        if headers.iter().any(|name| name.trim().is_empty())
            || headers.iter().collect::<BTreeSet<_>>().len() != headers.len()
        {
            bail!("sample metadata columns must be unique and nonempty");
        }
        let run_col = headers
            .iter()
            .position(|name| name == "run_accession")
            .context("sample metadata missing run_accession")?;
        let sample_col = headers.iter().position(|name| name == "sample_accession");
        let declared_col = headers
            .iter()
            .position(|name| name == "biological_sample_id");
        let source_col = headers.iter().position(|name| name == "identity_source");
        let header_names = headers.iter().map(str::to_string).collect::<Vec<_>>();
        let mut required = metadata::variables(design, &header_names, schema)?;
        for contrast in contrasts {
            if !headers.iter().any(|name| name == contrast.factor) {
                bail!(
                    "contrast factor '{}' is missing from sample metadata",
                    contrast.factor
                );
            }
            required.insert(contrast.factor.clone());
        }
        Ok(Self {
            headers,
            required,
            run: run_col,
            sample: sample_col,
            declared: declared_col,
            identity_source: source_col,
        })
    }
}

type SampleGroups = BTreeMap<String, Vec<SourceRun>>;

fn read_sample_runs(
    reader: &mut csv::Reader<impl std::io::Read>,
    columns: &SampleColumns,
    schema: &MetadataConfig,
    fence: &Fence<'_>,
) -> Result<SampleGroups> {
    let mut groups: SampleGroups = BTreeMap::new();
    let mut seen = BTreeSet::new();
    for record in reader.records() {
        fence.check()?;
        let record = record?;
        let value = |column: Option<usize>| {
            column
                .and_then(|i| record.get(i))
                .map(str::trim)
                .filter(|value| !value.is_empty())
        };
        let run = record.get(columns.run).unwrap_or_default().trim();
        if run.is_empty() || !seen.insert(run.to_string()) {
            bail!("duplicate or empty run ID '{run}' in sample metadata");
        }
        let (id, mut source) = if let Some(id) = value(columns.declared) {
            (id.to_string(), IdentitySource::Declared)
        } else if let Some(id) = value(columns.sample) {
            (id.to_ascii_uppercase(), IdentitySource::SampleAccession)
        } else {
            (run.to_string(), IdentitySource::RunFallback)
        };
        if let Some(declared_source) = value(columns.identity_source) {
            source = serde_json::from_value(serde_json::Value::String(declared_source.into()))
                .context("invalid biological identity_source")?;
        }
        let metadata = columns
            .headers
            .iter()
            .enumerate()
            .filter(|(_, name)| !reserved(name))
            .map(|(i, name)| {
                fence.check()?;
                let raw = record.get(i).unwrap_or_default();
                let value = if columns.required.contains(name) {
                    schema.normalize(name, raw)?
                } else {
                    raw.to_string()
                };
                Ok((name.to_string(), value))
            })
            .collect::<Result<BTreeMap<_, _>>>()?;
        groups.entry(id).or_default().push(SourceRun {
            run: run.into(),
            identity_source: source,
            metadata,
        });
    }
    Ok(groups)
}

fn group_samples(
    groups: SampleGroups,
    required: &BTreeSet<String>,
    fence: &Fence<'_>,
) -> Result<Vec<AnalysisSample>> {
    let mut samples = Vec::new();
    for (sample_id, mut rows) in groups {
        fence.check()?;
        rows.sort_by(|a, b| a.run.cmp(&b.run));
        let source = rows[0].identity_source.clone();
        if rows.iter().any(|row| row.identity_source != source) {
            return Err(Condition::InvalidInput.with_message(format!(
                "biological sample '{sample_id}' has conflicting identity sources"
            )));
        }
        let mut metadata = std::mem::take(&mut rows[0].metadata);
        for (column, value) in &mut metadata {
            fence.check()?;
            let agrees = rows[1..]
                .iter()
                .all(|row| row.metadata.get(column).is_some_and(|other| other == value));
            if required.contains(column) && (!agrees || value.trim().is_empty()) {
                return Err(Condition::InvalidInput.with_message(format!(
                    "biological sample '{sample_id}' has conflicting or missing '{column}' values across contributing runs; cannot assign one model row"
                )));
            }
            if !agrees {
                value.clear();
            }
        }
        samples.push(AnalysisSample {
            sample_id,
            identity_source: source,
            runs: rows.into_iter().map(|row| row.run).collect(),
            metadata,
        });
    }
    Ok(samples)
}

impl SamplePlan {
    pub fn membership(&self) -> SampleMembershipPlan {
        SampleMembershipPlan {
            schema_version: 1,
            samples: self
                .samples
                .iter()
                .map(|sample| SampleMembership {
                    sample_id: sample.sample_id.clone(),
                    identity_source: sample.identity_source.clone(),
                    runs: sample.runs.clone(),
                })
                .collect(),
        }
    }
    /// The caller supplies a shape/byte-bounded reader, admits decoded memory,
    /// and finishes its consumed witness before using the returned plan.
    pub fn from_reader_with_metadata_checked(
        input: impl std::io::Read,
        design: &str,
        contrasts: &[ContrastSpec],
        schema: &MetadataConfig,
        fence: &Fence<'_>,
    ) -> Result<Self> {
        fence.poll()?;
        schema.validate()?;
        let mut reader = csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .from_reader(input);
        let columns = SampleColumns::parse(reader.headers()?.clone(), design, contrasts, schema)?;
        let groups = read_sample_runs(&mut reader, &columns, schema, fence)?;
        let samples = group_samples(groups, &columns.required, fence)?;
        if samples.len() < 2 {
            return Err(Condition::InvalidInput.with_message(format_args!(
                "need at least two biological samples for analysis; found {}",
                samples.len()
            )));
        }
        Ok(Self {
            schema_version: 1,
            samples,
        })
    }

    pub fn sample_ids(&self) -> Vec<String> {
        self.samples
            .iter()
            .map(|sample| sample.sample_id.clone())
            .collect()
    }

    pub fn model_table_checked(
        &self,
        fence: &Fence<'_>,
    ) -> Result<(Vec<String>, Vec<Vec<String>>)> {
        let (columns, header) = self.model_columns(fence)?;
        let rows = self
            .samples
            .iter()
            .map(|sample| model_row(sample, &columns, fence))
            .collect::<Result<_>>()?;
        Ok((header, rows))
    }

    fn model_columns(&self, fence: &Fence<'_>) -> Result<(BTreeSet<String>, Vec<String>)> {
        let mut columns = BTreeSet::new();
        for sample in &self.samples {
            fence.check()?;
            for name in sample.metadata.keys() {
                fence.check()?;
                columns.insert(name.clone());
            }
        }
        let mut header = vec![
            "sample_id".into(),
            "biological_sample_id".into(),
            "identity_source".into(),
            "run_accessions".into(),
        ];
        header.extend(columns.iter().cloned());
        Ok((columns, header))
    }

    /// Stream rows under one byte cap and publish only a complete checked table.
    pub fn write_sheet_checked(
        &self,
        path: &Path,
        maximum: Option<u64>,
        fence: &Fence<'_>,
    ) -> Result<()> {
        let (columns, header) = self.model_columns(fence)?;
        let budget = util::OutputBudget::new(maximum.unwrap_or(u64::MAX), "sample metadata");
        util::publish_file(
            path,
            |staged| {
                let mut writer = csv::WriterBuilder::new()
                    .delimiter(b'\t')
                    .from_writer(budget.writer_fenced(std::fs::File::create(staged)?, fence));
                writer.write_record(&header)?;
                for sample in &self.samples {
                    writer.write_record(model_row(sample, &columns, fence)?)?;
                }
                writer.flush()?;
                Ok(())
            },
            fence,
        )
    }
}

fn model_row(
    sample: &AnalysisSample,
    columns: &BTreeSet<String>,
    fence: &Fence<'_>,
) -> Result<Vec<String>> {
    fence.check()?;
    let mut row = vec![
        sample.sample_id.clone(),
        sample.sample_id.clone(),
        sample.identity_source.as_str().into(),
        util::serialize_json_checked(&sample.runs, None, fence)?,
    ];
    for name in columns {
        fence.check()?;
        row.push(sample.metadata.get(name).cloned().unwrap_or_default());
    }
    Ok(row)
}

fn reserved(name: &str) -> bool {
    matches!(
        name,
        "run_accession"
            | "sample_id"
            | "biological_sample_id"
            | "identity_source"
            | "run_accessions"
    )
}

#[cfg(test)]
mod tests;
