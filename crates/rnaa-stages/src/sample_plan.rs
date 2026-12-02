//! One statistical unit per biological sample, with complete run membership.
use anyhow::{Context, Result, bail};
use rnaa_analysis::metadata::{self, MetadataConfig};
use rnaa_storage::{
    ContrastSpec, Fence,
    cohorts::{BiologicalSample, IdentitySource},
    error::Condition,
    util,
};
use serde::{Deserialize, Serialize, de::value::StrDeserializer};
use std::{
    borrow::Cow,
    collections::{BTreeMap, BTreeSet, btree_map::Entry},
    path::Path,
};

const MODEL_ID_COLUMNS: [&str; 4] = [
    "sample_id",
    "biological_sample_id",
    "identity_source",
    "run_accessions",
];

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

struct SampleColumns {
    metadata: Vec<(usize, String, bool)>,
    run: usize,
    sample: Option<usize>,
    declared: Option<usize>,
    identity_source: Option<usize>,
}

impl SampleColumns {
    fn parse(
        headers: &csv::StringRecord,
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
        let metadata = header_names
            .into_iter()
            .enumerate()
            .filter(|(_, name)| !reserved(name))
            .map(|(index, name)| {
                let model_field = required.contains(&name);
                (index, name, model_field)
            })
            .collect();
        Ok(Self {
            metadata,
            run: run_col,
            sample: sample_col,
            declared: declared_col,
            identity_source: source_col,
        })
    }
}

fn read_samples(
    reader: &mut csv::Reader<impl std::io::Read>,
    columns: &SampleColumns,
    schema: &MetadataConfig,
    fence: &Fence<'_>,
) -> Result<Vec<AnalysisSample>> {
    let mut groups = BTreeMap::new();
    let mut seen = BTreeSet::new();
    let mut record = csv::StringRecord::new();
    while reader.read_record(&mut record)? {
        fence.check()?;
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
        let BiologicalSample { id, mut source } =
            BiologicalSample::from_fields(run, value(columns.sample), value(columns.declared))?;
        if let Some(source_label) = value(columns.identity_source) {
            source = IdentitySource::deserialize(StrDeserializer::<serde::de::value::Error>::new(
                source_label,
            ))
            .context("invalid biological identity_source")?;
        }
        let sample = match groups.entry(id) {
            Entry::Occupied(entry) => entry.into_mut(),
            Entry::Vacant(entry) => {
                let sample_id = entry.key().clone();
                entry.insert(AnalysisSample {
                    sample_id,
                    identity_source: source,
                    runs: Vec::new(),
                    metadata: BTreeMap::new(),
                })
            }
        };
        let sample_id = &sample.sample_id;
        if sample.identity_source != source {
            return Err(Condition::InvalidInput.with_message(format_args!(
                "biological sample '{sample_id}' has conflicting identity sources"
            )));
        }
        for (index, column, model_field) in &columns.metadata {
            fence.check()?;
            let raw = record.get(*index).unwrap_or_default();
            let value = if *model_field {
                Cow::Owned(schema.normalize(column, raw)?)
            } else {
                Cow::Borrowed(raw)
            };
            let prior = sample.metadata.get_mut(column);
            let differs = prior
                .as_ref()
                .is_some_and(|prior| prior.as_str() != value.as_ref());
            if *model_field && (differs || value.trim().is_empty()) {
                return Err(Condition::InvalidInput.with_message(format_args!(
                    "biological sample '{sample_id}' has conflicting or missing '{column}' values across contributing runs; cannot assign one model row"
                )));
            }
            match prior {
                Some(prior) if differs => prior.clear(),
                Some(_) => (),
                None => {
                    sample.metadata.insert(column.clone(), value.into_owned());
                }
            }
        }
        sample.runs.push(run.into());
    }
    groups
        .into_values()
        .map(|mut sample| {
            fence.check()?;
            sample.runs.sort_unstable();
            Ok(sample)
        })
        .collect()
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
                    identity_source: sample.identity_source,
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
        let columns = SampleColumns::parse(reader.headers()?, design, contrasts, schema)?;
        let samples = read_samples(&mut reader, &columns, schema, fence)?;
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
        let header = self.model_header(fence)?;
        let columns = &header[MODEL_ID_COLUMNS.len()..];
        let rows = self
            .samples
            .iter()
            .map(|sample| model_row(sample, columns, fence))
            .collect::<Result<_>>()?;
        Ok((header, rows))
    }

    fn model_header(&self, fence: &Fence<'_>) -> Result<Vec<String>> {
        let mut columns = BTreeSet::new();
        for sample in &self.samples {
            fence.check()?;
            for name in sample.metadata.keys() {
                fence.check()?;
                columns.insert(name);
            }
        }
        let mut header = Vec::from(MODEL_ID_COLUMNS.map(str::to_owned));
        header.extend(columns.into_iter().cloned());
        Ok(header)
    }

    /// Stream rows under one byte cap and publish only a complete checked table.
    pub fn write_sheet_checked(
        &self,
        path: &Path,
        maximum: Option<u64>,
        fence: &Fence<'_>,
    ) -> Result<()> {
        let header = self.model_header(fence)?;
        let columns = &header[MODEL_ID_COLUMNS.len()..];
        let budget = util::OutputBudget::new(maximum.unwrap_or(u64::MAX), "sample metadata");
        util::publish_file(
            path,
            |staged| {
                let mut writer = csv::WriterBuilder::new()
                    .delimiter(b'\t')
                    .from_writer(budget.writer_fenced(staged.as_file_mut(), fence));
                writer.write_record(&header)?;
                for sample in &self.samples {
                    writer.write_record(model_row(sample, columns, fence)?)?;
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
    columns: &[String],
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
    name == "run_accession" || MODEL_ID_COLUMNS.contains(&name)
}

#[cfg(test)]
mod tests;
