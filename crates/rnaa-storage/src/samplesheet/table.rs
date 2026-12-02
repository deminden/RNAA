//! Deterministic run-keyed three-way merging of editable sample metadata.
use super::publication::ConflictPolicy;
use crate::{
    Fence, ManifestArtifact, RunRecord,
    cohorts::BiologicalSample,
    error::{Condition, tag},
};
use anyhow::{Context, Result, bail};
use std::{
    collections::BTreeMap,
    io::{Read, Write},
    rc::Rc,
};

/// A run-keyed sample sheet. Overlays share immutable rows with their sources.
pub struct RunSheet {
    headers: Vec<String>,
    rows: BTreeMap<String, Rc<Row>>,
}

struct Row {
    columns: Rc<BTreeMap<String, usize>>,
    values: csv::StringRecord,
}

impl Row {
    fn get(&self, name: &str) -> Option<&str> {
        self.values.get(*self.columns.get(name)?)
    }
}

impl RunSheet {
    pub fn from_reader(input: impl Read, fence: &Fence<'_>) -> Result<Self> {
        Self::parse_keyed(input, fence, false)
    }

    fn parse_keyed(input: impl Read, fence: &Fence<'_>, strict_names: bool) -> Result<Self> {
        let label = if strict_names {
            "sample metadata"
        } else {
            "samplesheet"
        };
        let mut reader = csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .from_reader(input);
        let headers = reader
            .headers()?
            .iter()
            .map(str::to_string)
            .collect::<Vec<_>>();
        let columns: BTreeMap<_, _> = headers.iter().cloned().zip(0..).collect();
        if (strict_names
            && headers
                .iter()
                .any(|name| name.is_empty() || name.trim() != name))
            || columns.len() != headers.len()
        {
            bail!(if strict_names {
                "sample metadata columns must be unique, trimmed and nonempty"
            } else {
                "samplesheet contains duplicate column names"
            });
        }
        let &key = columns
            .get("run_accession")
            .with_context(|| format!("{label} missing run_accession"))?;
        let columns = Rc::new(columns);
        let mut rows = BTreeMap::new();
        for row in reader.records() {
            fence.check()?;
            let row = row?;
            let id = row[key].trim();
            if id.is_empty() || rows.contains_key(id) {
                bail!("{label} has duplicate or empty run ID '{id}'");
            }
            rows.insert(
                id.into(),
                Rc::new(Row {
                    columns: Rc::clone(&columns),
                    values: row,
                }),
            );
        }
        Ok(Self { headers, rows })
    }

    /// Render the active runs in cohort order, with their catalog identities.
    pub fn write_selected(
        mut self,
        runs: &[RunRecord],
        output: impl Write,
        fence: &Fence<'_>,
    ) -> Result<()> {
        let [biological, identity_source] =
            ["biological_sample_id", "identity_source"].map(|field| {
                self.headers
                    .iter()
                    .position(|name| name == field)
                    .unwrap_or_else(|| {
                        self.headers.push(field.into());
                        self.headers.len() - 1
                    })
            });
        let mut writer = tsv_writer(output, &self.headers)?;
        for run in runs {
            fence.check()?;
            let row = self.rows.remove(&run.run_accession).with_context(|| {
                format!(
                    "active run '{}' is missing from samplesheet; resolve or refresh its metadata",
                    run.run_accession
                )
            })?;
            let identity = BiologicalSample::for_run(run)?;
            let previous = row.values.get(biological).unwrap_or_default().trim();
            if !previous.is_empty() && previous != identity.id {
                bail!(
                    "samplesheet biological identity for {} differs from its registered identity; update metadata and resolve again",
                    run.run_accession
                );
            }
            writer.write_record((0..self.headers.len()).map(|column| {
                if column == biological {
                    identity.id.as_str()
                } else if column == identity_source {
                    identity.source.as_str()
                } else {
                    row.values.get(column).unwrap_or_default()
                }
            }))?;
        }
        Ok(writer.flush()?)
    }

    pub(super) fn overlay(&self, newer: &Self) -> Self {
        let mut rows = self.rows.clone();
        rows.extend(newer.rows.clone());
        Self {
            headers: self.union_headers(newer),
            rows,
        }
    }
    fn union_headers(&self, other: &Self) -> Vec<String> {
        self.headers
            .iter()
            .chain(
                other
                    .headers
                    .iter()
                    .filter(|name| !self.headers.contains(name)),
            )
            .cloned()
            .collect()
    }
    pub(super) fn render(&self, output: impl Write) -> Result<()> {
        let mut writer = tsv_writer(output, &self.headers)?;
        for row in self.rows.values() {
            writer.write_record(
                self.headers
                    .iter()
                    .map(|name| row.get(name).unwrap_or_default()),
            )?;
        }
        Ok(writer.flush()?)
    }
    pub(super) fn read(artifact: &ManifestArtifact, fence: &Fence<'_>) -> Result<Self> {
        let mut input = artifact.reader_checked(fence)?;
        let sheet = Self::parse(&mut input, fence);
        input.finish_prefix()?;
        sheet
    }

    pub(super) fn parse(input: impl Read, fence: &Fence<'_>) -> Result<Self> {
        Self::parse_keyed(input, fence, true).map_err(|error| tag(error, Condition::InvalidInput))
    }
    pub(super) fn merge(
        base: &Self,
        local: &Self,
        remote: &Self,
        policy: ConflictPolicy,
        output: impl Write,
        active_view: Option<(&Self, &mut dyn Write)>,
    ) -> Result<()> {
        let headers = remote.union_headers(local);
        let mut writer = tsv_writer(output, &headers)?;
        let mut active_view = active_view
            .map(|(active, output)| Ok::<_, anyhow::Error>((active, tsv_writer(output, &headers)?)))
            .transpose()?;
        let mut conflicts = Vec::new();
        let mut row = Vec::with_capacity(headers.len());
        for (run, fresh) in &remote.rows {
            let previous = base.rows.get(run);
            let edited = local.rows.get(run);
            row.clear();
            for name in &headers {
                let old = previous.and_then(|row| row.get(name));
                let ours = edited.and_then(|row| row.get(name));
                let theirs = fresh.get(name);
                let chosen = if operational(name) || ours.is_none() {
                    theirs
                } else if protected(name) {
                    if ours != old && ours != theirs {
                        return Err(Condition::InvalidInput.with_message(format_args!(
                            "sample metadata identity '{name}' for {run} was edited; use a registered override and resolve again"
                        )));
                    }
                    theirs
                } else if ours == old || ours == theirs {
                    theirs
                } else if theirs == old {
                    ours
                } else {
                    match policy {
                        ConflictPolicy::Fail => {
                            conflicts.push(format!("{run}/{name}"));
                            ours
                        }
                        ConflictPolicy::KeepLocal => ours,
                        ConflictPolicy::UseSource => theirs,
                    }
                };
                row.push(chosen.unwrap_or_default());
            }
            writer.write_record(&row)?;
            if let Some((active, projected)) = &mut active_view
                && active.rows.contains_key(run)
            {
                projected.write_record(&row)?;
            }
        }
        if !conflicts.is_empty() {
            return Err(Condition::InputChanged.with_message(format!(
                "metadata refresh conflicts in {}; samplesheet and catalog are unchanged. Review retained versions; retry resolve with --metadata-conflicts keep-local/use-source, or metadata refresh with --conflicts keep-local/use-source",
                conflicts.join(", ")
            )));
        }
        if let Some((_, mut projected)) = active_view {
            projected.flush()?;
        }
        Ok(writer.flush()?)
    }
}
fn tsv_writer<W: Write>(output: W, headers: &[String]) -> Result<csv::Writer<W>> {
    let mut writer = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_writer(output);
    writer.write_record(headers)?;
    Ok(writer)
}
fn operational(name: &str) -> bool {
    matches!(name, "read1_path" | "read2_path")
}
fn protected(name: &str) -> bool {
    matches!(
        name,
        "project_id"
            | "run_accession"
            | "study_accession"
            | "sample_accession"
            | "experiment_accession"
            | "library_layout"
            | "instrument_platform"
            | "instrument_model"
            | "biological_sample_id"
            | "identity_source"
    )
}
