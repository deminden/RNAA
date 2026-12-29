//! Conditional public archive discovery; ordinary complete FASTQ stays independent.
use super::*;
use rnaa_storage::{
    config::DownloadPreference,
    resources::{ExecutionResources, ResourceRequest},
};
use std::{io::Read, time::Duration};
mod response;
#[cfg(test)]
mod tests;

pub(super) const ENDPOINT: &str = "https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve";
const MAX_BODY: usize = 1024 * 1024;

fn accession(value: &str) -> Result<()> {
    if value.len() < 4
        || value.len() > 23
        || !["SRR", "ERR", "DRR"]
            .iter()
            .any(|prefix| value.starts_with(prefix))
        || !value.as_bytes()[3..].iter().all(u8::is_ascii_digit)
    {
        return Err(Condition::InvalidInput
            .with_message("public SRA discovery requires a canonical run accession"));
    }
    Ok(())
}

/// Keep the sources of runs that were already extracted from their archive, when the
/// same FASTQ files are listed as before. A change in how those files are
/// recognised must not outdate finished counts. `archived` returns the stored
/// record of such a run.
pub(super) fn keep_downloaded(
    runs: &mut [RunRecord],
    archived: impl Fn(&str) -> Result<Option<RunRecord>>,
) -> Result<()> {
    fn fastqs(run: &RunRecord) -> Vec<(&str, Option<&str>)> {
        run.remote_files
            .iter()
            .filter(|file| file.kind.is_fastq())
            .map(|file| (file.url.as_str(), file.md5.as_deref()))
            .collect()
    }
    for run in runs {
        if let Some(stored) = archived(&run.run_accession)?
            && stored.library_layout == run.library_layout
            && !fastqs(&stored).is_empty()
            && fastqs(&stored) == fastqs(run)
        {
            run.remote_files = stored.remote_files;
        }
    }
    Ok(())
}

/// Finds the archives of runs.
pub(super) trait Lookup {
    /// Runs that `find` will be asked for next.
    fn ask_ahead(&self, _runs: &[&str]) -> Result<()> {
        Ok(())
    }

    fn find(&self, run: &str) -> Result<Option<RemoteFile>>;
}

impl<F: Fn(&str) -> Result<Option<RemoteFile>>> Lookup for F {
    fn find(&self, run: &str) -> Result<Option<RemoteFile>> {
        self(run)
    }
}

/// Whether the known files of a run may not be enough.
fn is_wanted(run: &RunRecord, preference: DownloadPreference) -> bool {
    use crate::download::fastq_recovery_available;
    // Local runs have no remote source.
    run.state != rnaa_storage::RunState::Verified
        && !run
            .remote_files
            .iter()
            .any(|file| file.kind == RemoteFileKind::Sra)
        && !(preference == DownloadPreference::Fastq
            && fastq_recovery_available(run, DownloadPreference::Fastq))
        && matches!(
            run.library_layout,
            LibraryLayout::Single | LibraryLayout::Paired | LibraryLayout::PairedJoined
        )
}

pub(super) fn extend(
    runs: &mut [RunRecord],
    preference: DownloadPreference,
    lookup: &impl Lookup,
    fence: &Fence<'_>,
) -> Result<Vec<(String, anyhow::Error)>> {
    let mut failures = Vec::new();
    let wanted: Vec<_> = runs
        .iter()
        .filter(|run| is_wanted(run, preference))
        .map(|run| run.run_accession.as_str())
        .collect();
    wanted.iter().try_for_each(|run| accession(run))?;
    if wanted.len() > 1 {
        lookup.ask_ahead(&wanted)?;
    }
    for run in runs {
        fence.check()?;
        if !is_wanted(run, preference) {
            continue;
        }
        let archive = match lookup.find(&run.run_accession) {
            Ok(archive) => archive,
            Err(error) => {
                fence.check_now()?;
                // Memory for the answer concerns all runs, everything else this one.
                if rnaa_storage::error::condition(&error) == Some(Condition::ResourceRefused) {
                    return Err(error);
                }
                failures.push((run.run_accession.clone(), error));
                continue;
            }
        };
        fence.poll()?;
        if let Some(archive) = archive {
            if archive.kind != RemoteFileKind::Sra {
                return Err(Condition::InvalidInput
                    .with_message("archive discovery returned a non-SRA source"));
            }
            run.remote_files.push(archive);
        } else {
            tracing::info!(run=%run.run_accession, "no public full-quality SRA archive available; retaining declared sources");
        }
    }
    Ok(failures)
}

/// Compare the archives with those that the project already has. A run that was
/// downloaded keeps its address if NCBI lists the same file at another one, so
/// that finished counts stay valid, and its archive if it could not be looked up.
pub(super) fn keep_archives(
    runs: &mut [RunRecord],
    failures: &mut Vec<(String, anyhow::Error)>,
    stored: impl Fn(&str) -> Result<Option<(RunRecord, bool)>>,
) -> Result<()> {
    let archive = |run: &RunRecord| {
        let mut files = run.remote_files.iter();
        files.position(|file| file.kind == RemoteFileKind::Sra)
    };
    for run in runs {
        let failed = failures.iter().position(|(id, _)| *id == run.run_accession);
        let listed = archive(run);
        if failed.is_none() && listed.is_none() {
            continue;
        }
        let Some((stored, downloaded)) = stored(&run.run_accession)? else {
            continue;
        };
        let Some(known) = archive(&stored).map(|index| &stored.remote_files[index]) else {
            continue;
        };
        if let Some(listed) = listed {
            let listed = &mut run.remote_files[listed];
            if downloaded && known.md5.is_some() && known.md5 == listed.md5 {
                listed.url.clone_from(&known.url);
            }
        } else if let Some(failed) = failed {
            run.remote_files.push(RemoteFile {
                layout_change: None,
                ..known.clone()
            });
            failures.remove(failed);
        }
    }
    Ok(())
}

pub(super) fn lookup(
    client: &Client,
    resources: &ExecutionResources,
    run: &str,
    endpoint: &str,
    fence: &Fence<'_>,
) -> Result<Option<RemoteFile>> {
    accession(run)?;
    // One bounded response plus decoded JSON. No response is fetched or parsed
    // before complete admission; return the allowance with the compact descriptor.
    let _admission = resources
        .reserve(
            "archive-lookup",
            ResourceRequest::compute(1, 64 * MAX_BODY as u64 + 64 * 1024),
            fence,
        )
        .context("SRA archive discovery admission failed")?;
    fetch(client, run, endpoint, fence)
}

fn fetch(
    client: &Client,
    run: &str,
    endpoint: &str,
    fence: &Fence<'_>,
) -> Result<Option<RemoteFile>> {
    let mut url = reqwest::Url::parse(endpoint)?;
    url.query_pairs_mut()
        .append_pair("acc", run)
        .append_pair("filetype", "sra")
        .append_pair("capability", "zqa:r")
        .append_pair("accept-alternate-locations", "yes");
    // Never send accept-charges, authorization or cloud identity credentials.
    retry::operation(
        &format!("NCBI SRA {run}"),
        || {
            let response = client
                .get(url.clone())
                .header(USER_AGENT, concat!("RNAA/", env!("CARGO_PKG_VERSION")))
                .header(ACCEPT, "application/json")
                .timeout(Duration::from_secs(30))
                .send()?
                .error_for_status()?;
            let exceeds_limit = || {
                Condition::ResourceRefused
                    .with_message("SRA archive descriptor exceeds the response limit")
            };
            if response
                .content_length()
                .is_some_and(|n| n > MAX_BODY as u64)
            {
                return Err(exceeds_limit());
            }
            let mut response = response.take(MAX_BODY as u64 + 1);
            let mut body = Vec::new();
            let mut buffer = [0u8; 16 * 1024];
            loop {
                fence.poll()?;
                let count = response.read(&mut buffer)?;
                if count == 0 {
                    break;
                }
                if body.len() + count > MAX_BODY {
                    return Err(exceeds_limit());
                }
                body.extend_from_slice(&buffer[..count]);
            }
            fence.poll()?;
            response::parse(&body, run)
        },
        fence,
    )
    .context("NCBI public SRA archive discovery failed")
}
