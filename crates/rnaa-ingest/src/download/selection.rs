//! Which files of a run are fetched, and in which order the runs.
use super::*;

pub(super) fn complete_fastq_group(
    layout: rnaa_storage::LibraryLayout,
    files: &[&RemoteFile],
) -> bool {
    if layout == rnaa_storage::LibraryLayout::PairedJoined {
        return matches!(files, [file] if file.kind == RemoteFileKind::FastqJoined);
    }
    ArtifactKind::raw_fastq_layout(files.iter().map(|file| artifact_kind(file).as_str()))
        == Some(layout)
}

pub fn fastq_recovery_available(run: &RunRecord, preference: DownloadPreference) -> bool {
    let files = select_remote_files(run, preference);
    complete_fastq_group(run.library_layout, &files)
}

/// Whether the reads come out of one downloaded file: an SRA archive, or a FASTQ
/// file with joined mates. This holds for unsupported layouts too, so that callers
/// report them instead of silently skipping the run.
pub fn sra_selected(run: &RunRecord, preference: DownloadPreference) -> bool {
    matches!(
        select_remote_files(run, preference).as_slice(),
        [file] if matches!(file.kind, RemoteFileKind::Sra | RemoteFileKind::FastqJoined)
    )
}

/// Whether the selected file is a FASTQ file with joined mates.
pub(crate) fn joined_fastq_selected(run: &RunRecord, preference: DownloadPreference) -> bool {
    matches!(
        select_remote_files(run, preference).as_slice(),
        [file] if file.kind == RemoteFileKind::FastqJoined
    )
}

pub fn sra_recovery_available(run: &RunRecord, preference: DownloadPreference) -> bool {
    matches!(
        run.library_layout,
        rnaa_storage::LibraryLayout::Single
            | rnaa_storage::LibraryLayout::Paired
            | rnaa_storage::LibraryLayout::PairedJoined
    ) && sra_selected(run, preference)
}

pub fn source_request_digest(run: &RunRecord, preference: DownloadPreference) -> Result<String> {
    download_request(run, preference).digest()
}

/// The preference that the run was downloaded with, if it is not `configured`.
pub fn other_preference(
    db: &Database,
    run: &RunRecord,
    configured: DownloadPreference,
) -> Result<Option<DownloadPreference>> {
    let Some(head) = db.generation_head(OutputGroup::Download, &run.run_accession)? else {
        return Ok(None);
    };
    let other = match configured {
        DownloadPreference::Fastq => DownloadPreference::Sra,
        DownloadPreference::Sra => DownloadPreference::Fastq,
    };
    Ok(
        (source_request_digest(run, configured)? != head.request_sha256
            && source_request_digest(run, other)? == head.request_sha256)
            .then_some(other),
    )
}

pub(crate) fn same_source_request(
    expected: &RunRecord,
    current: &RunRecord,
    preference: DownloadPreference,
) -> bool {
    expected.library_layout == current.library_layout
        && (expected.remote_files == current.remote_files
            || download_request(expected, preference).parameters
                == download_request(current, preference).parameters)
}

/// The kind of source that a run's reads come from, and why it is not the
/// preferred one.
#[derive(Clone, Debug, PartialEq, Eq, serde::Serialize)]
pub struct SourceChoice {
    pub preferred: DownloadPreference,
    pub used: DownloadPreference,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reason: Option<String>,
}

impl SourceChoice {
    /// The choice with what an earlier decoding of the archive found.
    pub(super) fn recorded(
        db: &Database,
        run: &RunRecord,
        preferred: DownloadPreference,
    ) -> Result<Self> {
        let mut choice = Self::of(run, preferred);
        if let Some(reason) = incomplete::replacement_reason(db, run)? {
            choice.reason = Some(reason);
        } else if choice.reason.is_some()
            && preferred == DownloadPreference::Sra
            && let Some(lookup) = incomplete::failed_lookup(db, run)?
        {
            choice.reason = Some(format!(
                "using the FASTQ files from ENA, although the SRA archive is preferred: {}",
                lookup.reason
            ));
        }
        Ok(choice)
    }

    pub fn of(run: &RunRecord, preferred: DownloadPreference) -> Self {
        let files = select_remote_files(run, preferred);
        let used = if files.iter().any(|file| file.kind == RemoteFileKind::Sra) {
            DownloadPreference::Sra
        } else {
            DownloadPreference::Fastq
        };
        let reason = (used != preferred && !files.is_empty()).then(|| match preferred {
            DownloadPreference::Fastq => format!(
                "using the SRA archive, although FASTQ is preferred: {}",
                fastq_problem(run)
            ),
            DownloadPreference::Sra => "using FASTQ files, although the SRA archive is preferred: no public archive with full base qualities is listed".into(),
        });
        Self {
            preferred,
            used,
            reason,
        }
    }
}

/// Why the FASTQ files that ENA lists cannot be used for the run's layout.
pub(super) fn fastq_problem(run: &RunRecord) -> String {
    let layout = run.library_layout;
    let count = run
        .remote_files
        .iter()
        .filter(|file| file.kind.is_fastq())
        .count();
    match count {
        0 => "ENA lists no FASTQ file".into(),
        1 => format!(
            "ENA lists one FASTQ file, which does not fit the layout {layout}{}",
            joined_hint(run)
        ),
        3 if layout == rnaa_storage::LibraryLayout::Paired => {
            "ENA lists three FASTQ files: two with mates and one with reads that lost their mate"
                .into()
        }
        _ => format!("ENA lists {count} FASTQ files, which do not fit the layout {layout}"),
    }
}

/// One FASTQ file for a run that is declared paired can hold joined mates.
pub(super) fn joined_hint(run: &RunRecord) -> &'static str {
    let mut fastqs = run.remote_files.iter().filter(|file| file.kind.is_fastq());
    if run.library_layout == rnaa_storage::LibraryLayout::Paired
        && fastqs
            .next()
            .is_some_and(|file| file.kind == RemoteFileKind::Fastq)
        && fastqs.next().is_none()
    {
        ". One FASTQ file is listed for this paired run. If it has all reads of one mate and then all of the other (joined mates), set library_layout to PAIRED_JOINED in a metadata table to use it"
    } else {
        ""
    }
}

/// The remote files selected by this downloader for the run and preference.
pub fn select_remote_files(run: &RunRecord, preference: DownloadPreference) -> Vec<&RemoteFile> {
    let fastqs = run
        .remote_files
        .iter()
        .filter(|file| file.kind.is_fastq())
        .collect::<Vec<_>>();
    let sras = run
        .remote_files
        .iter()
        .filter(|file| file.kind == RemoteFileKind::Sra)
        .collect::<Vec<_>>();

    match preference {
        DownloadPreference::Fastq if complete_fastq_group(run.library_layout, &fastqs) => fastqs,
        DownloadPreference::Sra if !sras.is_empty() => sras,
        DownloadPreference::Fastq if !sras.is_empty() => sras,
        _ if !fastqs.is_empty() => fastqs,
        _ => run.remote_files.iter().collect(),
    }
}

/// Download and quantify runs in this order.
pub fn sort_runs(runs: &mut [RunRecord], config: &ProjectConfig) {
    if config.download.order == rnaa_storage::config::RunOrder::Largest {
        runs.sort_by_cached_key(|run| {
            (
                std::cmp::Reverse(expected_bytes(run, config.download.prefer)),
                run.run_accession.clone(),
            )
        });
    }
}

/// The size of the files that this run needs, as far as the archive lists it.
pub(super) fn expected_bytes(run: &RunRecord, preference: DownloadPreference) -> u64 {
    select_remote_files(run, preference)
        .iter()
        .filter_map(|file| file.bytes)
        .sum()
}
