use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::path::Path;

use anyhow::{Context, Result};
use csv::{ReaderBuilder, WriterBuilder};
use serde::Serialize;

use crate::model::{ArtifactKind, ArtifactRecord, RunRecord};

pub mod publication;
mod table;
pub use table::RunSheet;

const STABLE_COLUMNS: &[&str] = &[
    "project_id",
    "study_accession",
    "run_accession",
    "sample_accession",
    "experiment_accession",
    "library_layout",
    "instrument_platform",
    "instrument_model",
    "read1_path",
    "read2_path",
    "condition",
    "batch",
];

#[derive(Debug, Clone, Serialize)]
struct SamplesheetSchema {
    schema_version: u32,
    format: &'static str,
    stable_columns: Vec<&'static str>,
    notes: Vec<&'static str>,
}

#[derive(Debug, Clone)]
pub struct ColumnMap {
    pub source_to_canonical: BTreeMap<String, String>,
}

pub fn load_or_init_column_map(path: &Path, metadata_columns: &[String]) -> Result<ColumnMap> {
    if !path.exists() {
        let mut writer = WriterBuilder::new()
            .delimiter(b'\t')
            .from_path(path)
            .with_context(|| format!("failed to create {}", path.display()))?;
        writer.write_record(["source_column", "canonical_field", "suggestion", "notes"])?;
        let mut sorted = metadata_columns.to_vec();
        sorted.sort();
        for column in sorted {
            let suggestion = suggest_canonical_field(&column).unwrap_or_default();
            let note = if suggestion.is_empty() {
                "edit canonical_field to map this column into RNAA"
            } else {
                "suggested from column name"
            };
            writer.write_record([column.as_str(), "", suggestion, note])?;
        }
        writer.flush()?;
    }

    let mut source_to_canonical = BTreeMap::new();
    let mut reader = ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(path)
        .with_context(|| format!("failed to read {}", path.display()))?;
    for row in reader.records() {
        let row = row?;
        let source = row.get(0).unwrap_or("").trim();
        let canonical = row.get(1).unwrap_or("").trim();
        if !source.is_empty() && !canonical.is_empty() {
            source_to_canonical.insert(source.to_string(), canonical.to_string());
        }
    }
    Ok(ColumnMap {
        source_to_canonical,
    })
}

pub fn write_samplesheet_schema(path: &Path, fence: &crate::Fence<'_>) -> Result<()> {
    let schema = SamplesheetSchema {
        schema_version: 1,
        format: "tsv",
        stable_columns: STABLE_COLUMNS.to_vec(),
        notes: vec![
            "Rows are keyed by run_accession.",
            "Additional metadata columns are preserved verbatim after the stable columns.",
            "condition and batch may be supplied directly or derived through metadata/column_map.tsv.",
        ],
    };
    crate::util::write_json_pretty_fenced(path, &schema, None, fence)
}

fn render_samplesheet(
    project_id: &str,
    runs: &[RunRecord],
    artifacts: &[ArtifactRecord],
    column_map: &ColumnMap,
) -> Result<Vec<u8>> {
    let mut reads = HashMap::<&str, [Option<&str>; 2]>::new();
    for artifact in artifacts {
        let mate = match artifact.kind {
            ArtifactKind::FastqSingle | ArtifactKind::FastqR1 => 0,
            ArtifactKind::FastqR2 => 1,
            _ => continue,
        };
        if let Some(run) = artifact.run_accession.as_deref() {
            reads.entry(run).or_default()[mate].get_or_insert(&artifact.path);
        }
    }

    let mut rows: Vec<_> = runs
        .iter()
        .map(|run| project_row(run, column_map))
        .collect();
    rows.sort_by_key(|row| row.run.run_accession.as_str());
    let extra: BTreeSet<_> = rows
        .iter()
        .flat_map(|row| row.metadata.keys().copied())
        .collect();
    let mut writer = WriterBuilder::new()
        .delimiter(b'\t')
        .from_writer(Vec::new());
    writer.write_record(STABLE_COLUMNS.iter().copied().chain(extra.iter().copied()))?;
    for row in rows {
        let run = row.run;
        let [read1, read2] = reads
            .get(run.run_accession.as_str())
            .copied()
            .unwrap_or_default();
        let record = [
            project_id,
            &run.study_accession,
            &run.run_accession,
            run.sample_accession.as_deref().unwrap_or_default(),
            run.experiment_accession.as_deref().unwrap_or_default(),
            run.library_layout.as_str(),
            run.instrument_platform.as_deref().unwrap_or_default(),
            run.instrument_model.as_deref().unwrap_or_default(),
            read1.unwrap_or_default(),
            read2.unwrap_or_default(),
            row.condition,
            row.batch,
        ];
        writer.write_record(
            record.into_iter().chain(
                extra
                    .iter()
                    .map(|column| row.metadata.get(column).copied().unwrap_or_default()),
            ),
        )?;
    }
    Ok(writer.into_inner()?)
}

struct SamplesheetRow<'a> {
    run: &'a RunRecord,
    condition: &'a str,
    batch: &'a str,
    metadata: BTreeMap<&'a str, &'a str>,
}

fn project_row<'a>(run: &'a RunRecord, column_map: &ColumnMap) -> SamplesheetRow<'a> {
    let mut metadata: BTreeMap<_, _> = run
        .metadata
        .iter()
        .map(|(name, value)| (name.as_str(), value.as_str()))
        .collect();
    let mut condition = metadata.remove("condition");
    let mut batch = metadata.remove("batch");
    for (source, canonical) in &column_map.source_to_canonical {
        if let Some(&value) = metadata.get(source.as_str()) {
            match canonical.as_str() {
                "condition" if condition.is_none() => condition = Some(value),
                "batch" if batch.is_none() => batch = Some(value),
                _ => {}
            }
        }
    }
    // Provider overrides must not add another canonical identity column.
    metadata.retain(|name, _| !STABLE_COLUMNS.contains(name));
    SamplesheetRow {
        run,
        condition: condition.unwrap_or_default(),
        batch: batch.unwrap_or_default(),
        metadata,
    }
}

fn suggest_canonical_field(column: &str) -> Option<&'static str> {
    let normalized = column.to_ascii_lowercase();
    if normalized == "condition"
        || normalized.contains("condition")
        || normalized.contains("group")
        || normalized.contains("treatment")
    {
        return Some("condition");
    }
    if normalized == "batch"
        || normalized.contains("batch")
        || normalized.contains("lane")
        || normalized.contains("center")
    {
        return Some("batch");
    }
    None
}
