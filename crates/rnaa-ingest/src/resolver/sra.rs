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

pub(super) fn extend(
    runs: &mut [RunRecord],
    preference: DownloadPreference,
    lookup: &impl Fn(&str) -> Result<Option<RemoteFile>>,
    fence: &Fence<'_>,
) -> Result<()> {
    use crate::download;
    for run in runs {
        fence.check()?;
        // Local runs have no remote source.
        if run.state == rnaa_storage::RunState::Verified
            || run
                .remote_files
                .iter()
                .any(|f| f.kind == RemoteFileKind::Sra)
            || preference == DownloadPreference::Fastq
                && download::fastq_recovery_available(run, DownloadPreference::Fastq)
            || !matches!(
                run.library_layout,
                LibraryLayout::Single | LibraryLayout::Paired | LibraryLayout::PairedJoined
            )
        {
            continue;
        }
        accession(&run.run_accession)?;
        let archive = lookup(&run.run_accession)?;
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
