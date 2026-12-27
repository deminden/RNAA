use super::*;

pub(super) fn parse_row_map(project_id: &str, row: Map<String, Value>) -> Result<RunRecord> {
    let run_accession = required_string(&row, "run_accession")?;
    let primary_study = opt_string(&row, "study_accession");
    let secondary_study = opt_string(&row, "secondary_study_accession");
    let study_accession = secondary_study
        .clone()
        .or(primary_study.clone())
        .ok_or_else(|| anyhow!("ENA row missing study accession for {}", run_accession))?;
    let source_study_accession = match (&primary_study, &secondary_study) {
        (Some(primary), Some(_)) => Some(primary.clone()),
        _ => None,
    };
    let library_layout = opt_string(&row, "library_layout")
        .as_deref()
        .map(LibraryLayout::from_str)
        .transpose()?
        .unwrap_or_default();
    let remote_files = parse_remote_files(&row, &run_accession, library_layout)?;
    let metadata = parse_metadata(&row, primary_study, secondary_study);

    Ok(RunRecord {
        source_study_accession,
        sample_accession: opt_string(&row, "sample_accession")
            .or_else(|| opt_string(&row, "secondary_sample_accession")),
        experiment_accession: opt_string(&row, "experiment_accession"),
        instrument_platform: opt_string(&row, "instrument_platform"),
        instrument_model: opt_string(&row, "instrument_model"),
        remote_files,
        metadata,
        ..RunRecord::new(
            project_id,
            study_accession,
            run_accession,
            library_layout,
            rnaa_storage::state::RunState::Resolved,
        )
    })
}

fn parse_remote_files(
    row: &Map<String, Value>,
    run_accession: &str,
    library_layout: LibraryLayout,
) -> Result<Vec<RemoteFile>> {
    let fastq_files = expand_remote_files(
        row,
        ["fastq_ftp", "fastq_md5", "fastq_bytes"],
        library_layout,
        false,
    );
    let submitted_files = expand_remote_files(
        row,
        ["submitted_ftp", "submitted_md5", "submitted_bytes"],
        library_layout,
        true,
    );
    let archives = expand_remote_files(
        row,
        ["sra_ftp", "sra_md5", "sra_bytes"],
        library_layout,
        true,
    )
    .into_iter()
    .map(|mut file| {
        file.kind = RemoteFileKind::Sra;
        file
    });
    let mut remote_files = fastq_files
        .into_iter()
        .chain(submitted_files)
        .collect::<Vec<_>>();
    for file in archives {
        if let Some(existing) = remote_files
            .iter_mut()
            .find(|existing| existing.kind == RemoteFileKind::Sra && existing.url == file.url)
        {
            if existing
                .md5
                .as_ref()
                .zip(file.md5.as_ref())
                .is_some_and(|(a, b)| !a.eq_ignore_ascii_case(b))
                || existing.bytes.zip(file.bytes).is_some_and(|(a, b)| a != b)
            {
                bail!("ENA returned conflicting archive checksums or sizes for {run_accession}");
            }
            if existing.md5.is_none() {
                existing.md5.clone_from(&file.md5);
            }
            if existing.bytes.is_none() {
                existing.bytes = file.bytes;
            }
        } else {
            remote_files.push(file);
        }
    }

    Ok(remote_files)
}

fn parse_metadata(
    row: &Map<String, Value>,
    primary_study: Option<String>,
    secondary_study: Option<String>,
) -> BTreeMap<String, String> {
    row.iter()
        .filter_map(|(key, value)| {
            if matches!(
                key.as_str(),
                "run_accession"
                    | "study_accession"
                    | "secondary_study_accession"
                    | "sample_accession"
                    | "experiment_accession"
                    | "library_layout"
                    | "instrument_platform"
                    | "instrument_model"
                    | "fastq_ftp"
                    | "fastq_md5"
                    | "fastq_bytes"
                    | "submitted_ftp"
                    | "submitted_md5"
                    | "submitted_bytes"
                    | "sra_ftp"
                    | "sra_md5"
                    | "sra_bytes"
            ) {
                return None;
            }
            let stringified = json_value_to_string(value);
            (!stringified.is_empty()).then(|| (format!("ena_{key}"), stringified))
        })
        .chain(
            primary_study
                .iter()
                .map(|value| ("ena_primary_study_accession".to_string(), value.to_string())),
        )
        .chain(secondary_study.iter().map(|value| {
            (
                "ena_secondary_study_accession".to_string(),
                value.to_string(),
            )
        }))
        .collect()
}

fn expand_remote_files(
    row: &Map<String, Value>,
    [urls, md5s, sizes]: [&str; 3],
    layout: LibraryLayout,
    submitted: bool,
) -> Vec<RemoteFile> {
    let urls = opt_string(row, urls).unwrap_or_default();
    let md5s = opt_string(row, md5s).unwrap_or_default();
    let sizes = opt_string(row, sizes).unwrap_or_default();
    let mut md5s = md5s.split(';').map(str::trim);
    let mut sizes = sizes.split(';').map(str::trim);

    // Each list uses the same slots, including empty optional fields.
    urls.split(';')
        .map(str::trim)
        .enumerate()
        .filter_map(|(index, url)| {
            let md5 = md5s.next().filter(|value| !value.is_empty());
            let bytes = sizes.next().and_then(|value| value.parse::<u64>().ok());
            if url.is_empty() {
                return None;
            }
            let normalized = normalize_url(url);
            let basename = normalized
                .rsplit('/')
                .next()
                .map(sanitize_basename)
                .unwrap_or_else(|| format!("file_{index}"));
            Some(RemoteFile {
                url: normalized,
                md5: md5.map(str::to_owned),
                bytes,
                kind: remote_file_kind(&basename, layout, submitted),
                basename,
                layout_change: None,
            })
        })
        .collect()
}

pub(crate) fn remote_file_kind(
    basename: &str,
    layout: LibraryLayout,
    submitted: bool,
) -> RemoteFileKind {
    if submitted && basename.ends_with(".sra") {
        RemoteFileKind::Sra
    } else if layout == LibraryLayout::PairedJoined && !submitted {
        RemoteFileKind::FastqJoined
    } else if layout == LibraryLayout::Paired {
        // Accessions such as SRR15179029 contain "R1" as well.
        let labelled = |mate| {
            basename
                .split(|c: char| !c.is_ascii_alphanumeric())
                .any(|part| part.ends_with(mate))
        };
        if labelled("R1") {
            RemoteFileKind::FastqR1
        } else if labelled("R2") {
            RemoteFileKind::FastqR2
        } else if basename.contains("_1.") {
            RemoteFileKind::FastqR1
        } else if basename.contains("_2.") {
            RemoteFileKind::FastqR2
        } else if submitted {
            RemoteFileKind::Submitted
        } else {
            RemoteFileKind::Fastq
        }
    } else {
        RemoteFileKind::Fastq
    }
}

fn required_string(row: &Map<String, Value>, key: &str) -> Result<String> {
    opt_string(row, key).ok_or_else(|| anyhow!("ENA row missing required field {key}"))
}

fn opt_string(row: &Map<String, Value>, key: &str) -> Option<String> {
    row.get(key)
        .map(json_value_to_string)
        .filter(|value| !value.is_empty())
}

fn json_value_to_string(value: &Value) -> String {
    match value {
        Value::Null => String::new(),
        Value::String(text) => text.trim().to_string(),
        Value::Number(number) => number.to_string(),
        Value::Bool(boolean) => boolean.to_string(),
        other => other.to_string(),
    }
}
