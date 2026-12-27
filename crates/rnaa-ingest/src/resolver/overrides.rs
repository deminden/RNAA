use super::*;

#[derive(Debug, Clone)]
pub(super) struct OverrideRow {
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
        let path = Path::new(&override_record.stored_path);
        rows.extend(load_override_table(
            path,
            override_record.merge_strategy,
            fence,
        )?);
    }
    Ok(rows)
}

fn load_override_table(
    path: &Path,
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
        bail!(
            "metadata override {} must contain run_accession or sample_accession",
            path.display()
        );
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

/// A deliberate correction of an archive's declared layout. File roles follow
/// from the layout, so they are assigned again.
fn override_layout(run: &mut RunRecord, value: &str) -> Result<()> {
    let layout = match value.trim().to_ascii_uppercase().as_str() {
        "SINGLE" => LibraryLayout::Single,
        "PAIRED" => LibraryLayout::Paired,
        "PAIRED_JOINED" => LibraryLayout::PairedJoined,
        _ => {
            return Err(Condition::InvalidInput.with_message(format_args!(
                "{LAYOUT_COLUMN} for {} must be SINGLE, PAIRED or PAIRED_JOINED, not {value}",
                run.run_accession
            )));
        }
    };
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
