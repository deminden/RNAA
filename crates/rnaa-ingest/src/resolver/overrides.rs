use super::*;

#[derive(Debug, Clone)]
pub(super) struct OverrideRow {
    /// The registered table that this row is from.
    table: i64,
    run_accession: Option<String>,
    sample_accession: Option<String>,
    values: BTreeMap<String, String>,
    merge_strategy: MetadataMergeStrategy,
}

pub(super) fn load_override_tables(
    overrides: &[MetadataOverrideRecord],
    fence: &Fence<'_>,
) -> Result<Vec<OverrideRow>> {
    let mut rows = Vec::new();
    for override_record in overrides {
        require_table(override_record)?;
        rows.extend(load_override_table(
            Path::new(&override_record.stored_path),
            override_record.id,
            override_record.merge_strategy,
            fence,
        )?);
    }
    Ok(rows)
}

/// A table that is gone is an error: without it, runs would silently get other
/// conditions or library layouts.
pub(super) fn require_table(table: &MetadataOverrideRecord) -> Result<()> {
    if Path::new(&table.stored_path).try_exists()? {
        return Ok(());
    }
    Err(Condition::InvalidInput.with_message(format_args!(
        "the project's copy of the metadata table {} is gone ({}). Restore it, or forget this table with `rnaa remove --metadata {}`; to replace it, add the new table with `rnaa add --metadata` too",
        table.source_path, table.stored_path, table.id
    )))
}

/// Check a metadata table before a project takes it.
pub fn check_metadata_table(path: &Path) -> Result<()> {
    let rows = load_override_table(path, 0, MetadataMergeStrategy::PreferLocal, &Fence::never())?;
    if rows.is_empty() {
        return Err(Condition::InvalidInput.with_message(format_args!(
            "the metadata table {} has no rows",
            path.display()
        )));
    }
    for row in &rows {
        if let Some(layout) = row.values.get(LAYOUT_COLUMN) {
            let name = row.run_accession.as_ref().or(row.sample_accession.as_ref());
            parse_layout(layout, name.map_or("a row", String::as_str))
                .with_context(|| format!("invalid metadata table {}", path.display()))?;
        }
    }
    Ok(())
}

/// Tables without a row for any of these runs.
pub(super) fn unused_tables<'a>(
    tables: &'a [MetadataOverrideRecord],
    rows: &[OverrideRow],
    runs: &[RunRecord],
) -> Vec<&'a MetadataOverrideRecord> {
    let used = |table: &&MetadataOverrideRecord| {
        rows.iter()
            .filter(|row| row.table == table.id)
            .any(|row| runs.iter().any(|run| row.applies_to(run)))
    };
    tables.iter().filter(|table| !used(table)).collect()
}

/// Columns that have a value in one of the tables.
pub(super) fn table_columns(rows: &[OverrideRow]) -> BTreeSet<String> {
    let names = rows.iter().flat_map(|row| row.values.keys());
    names.map(|name| name.to_ascii_lowercase()).collect()
}

fn load_override_table(
    path: &Path,
    table: i64,
    merge_strategy: MetadataMergeStrategy,
    fence: &Fence<'_>,
) -> Result<Vec<OverrideRow>> {
    fence.poll()?;
    let content =
        fs::read_to_string(path).with_context(|| format!("failed to read {}", path.display()))?;
    let delimiter = if path.extension().and_then(|ext| ext.to_str()) == Some("csv") {
        b','
    } else if content
        .lines()
        .next()
        .is_some_and(|line| line.contains('\t'))
    {
        b'\t'
    } else {
        b','
    };

    let mut reader = ReaderBuilder::new()
        .delimiter(delimiter)
        .from_reader(content.as_bytes());
    let headers = reader.headers()?.clone();
    let run_idx = headers.iter().position(|name| name == "run_accession");
    let sample_idx = headers.iter().position(|name| name == "sample_accession");
    if run_idx.is_none() && sample_idx.is_none() {
        let similar =
            headers
                .iter()
                .find_map(|name| match name.trim().to_ascii_lowercase().as_str() {
                    "run" | "run_id" | "srr" | "run_accession" => Some((name, "run_accession")),
                    "sample" | "sample_id" | "biosample" | "sample_accession" => {
                        Some((name, "sample_accession"))
                    }
                    _ => None,
                });
        let hint = similar.map_or_else(String::new, |(name, wanted)| {
            format!("; if its column {name:?} has these accessions, rename it to {wanted}")
        });
        return Err(Condition::InvalidInput.with_message(format_args!(
            "the metadata table {} needs a column run_accession or sample_accession{hint}",
            path.display()
        )));
    }
    let mut names = BTreeSet::new();
    if let Some(twice) = headers.iter().find(|name| !names.insert(*name)) {
        return Err(Condition::InvalidInput.with_message(format_args!(
            "the metadata table {} has the column {twice:?} twice",
            path.display()
        )));
    }

    let mut overrides = Vec::new();
    for record in reader.records() {
        fence.check()?;
        let record = record?;
        let mut values = BTreeMap::new();
        for (index, field) in record.iter().enumerate() {
            let header = headers.get(index).unwrap_or_default();
            if field.trim().is_empty() || header == "run_accession" || header == "sample_accession"
            {
                continue;
            }
            values.insert(header.to_string(), field.to_string());
        }
        overrides.push(OverrideRow {
            table,
            run_accession: run_idx
                .and_then(|index| record.get(index))
                .map(ToString::to_string),
            sample_accession: sample_idx
                .and_then(|index| record.get(index))
                .map(ToString::to_string),
            values,
            merge_strategy,
        });
    }
    Ok(overrides)
}

impl OverrideRow {
    fn applies_to(&self, run: &RunRecord) -> bool {
        self.run_accession.as_deref() == Some(run.run_accession.as_str())
            || self.sample_accession.is_some() && self.sample_accession == run.sample_accession
    }
}

/// Whether a metadata table of the project gives the layout of this run.
pub(crate) fn layout_is_set(db: &Database, run: &RunRecord) -> Result<bool> {
    let tables = load_override_tables(&db.list_metadata_overrides()?, &db.job_fence())?;
    Ok(tables
        .iter()
        .any(|row| row.values.contains_key(LAYOUT_COLUMN) && row.applies_to(run)))
}

pub(super) fn apply_overrides(
    run: &mut RunRecord,
    overrides: &[OverrideRow],
    fence: &Fence<'_>,
) -> Result<()> {
    for override_row in overrides {
        fence.check()?;
        if override_row.applies_to(run) {
            let mut values = override_row.values.clone();
            if let Some(layout) = values.remove(LAYOUT_COLUMN) {
                override_layout(run, &layout)?;
            }
            merge_metadata(&mut run.metadata, &values, override_row.merge_strategy);
        }
    }
    Ok(())
}

const LAYOUT_COLUMN: &str = "library_layout";

fn parse_layout(value: &str, name: &str) -> Result<LibraryLayout> {
    match value.trim().to_ascii_uppercase().as_str() {
        "SINGLE" => Ok(LibraryLayout::Single),
        "PAIRED" => Ok(LibraryLayout::Paired),
        "PAIRED_JOINED" => Ok(LibraryLayout::PairedJoined),
        _ => Err(Condition::InvalidInput.with_message(format_args!(
            "{LAYOUT_COLUMN} for {name} must be SINGLE, PAIRED or PAIRED_JOINED, not {value}"
        ))),
    }
}

/// A deliberate correction of an archive's declared layout. File roles follow
/// from the layout, so they are assigned again.
fn override_layout(run: &mut RunRecord, value: &str) -> Result<()> {
    let layout = parse_layout(value, &run.run_accession)?;
    if layout != run.library_layout {
        tracing::info!(
            run = %run.run_accession,
            declared = %run.library_layout,
            used = %layout,
            "library layout corrected by a metadata table"
        );
        run.metadata
            .entry(RunRecord::DECLARED_LAYOUT.into())
            .or_insert_with(|| run.library_layout.to_string());
        run.library_layout = layout;
        for file in &mut run.remote_files {
            if file.kind.is_fastq() {
                file.kind = super::rows::remote_file_kind(&file.basename, layout, false);
            }
        }
    }
    Ok(())
}

pub fn merge_metadata(
    target: &mut BTreeMap<String, String>,
    incoming: &BTreeMap<String, String>,
    strategy: MetadataMergeStrategy,
) {
    for (key, value) in incoming {
        match strategy {
            MetadataMergeStrategy::PreferLocal => {
                target.insert(key.clone(), value.clone());
            }
            MetadataMergeStrategy::PreferRemote => {
                target.entry(key.clone()).or_insert_with(|| value.clone());
            }
            MetadataMergeStrategy::UnionWithPrefix => {
                if let Some(existing) = target.get(key).cloned() {
                    if existing != *value {
                        target.insert(format!("remote_{key}"), existing);
                        target.insert(format!("local_{key}"), value.clone());
                    }
                } else {
                    target.insert(key.clone(), value.clone());
                }
            }
        }
    }
}
