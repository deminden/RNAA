//! Conditional public archive discovery; ordinary complete FASTQ stays independent.
use super::*;
use rnaa_core::{
    config::DownloadPreference,
    resources::{ExecutionResources, ResourceRequest},
};
use std::{io::Read, time::Duration};
mod response;
#[cfg(test)]
mod tests;

const ENDPOINT: &str = "https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve";
const MAX_BODY: usize = 1024 * 1024;

fn accession(value: &str) -> Result<()> {
    if value.len() < 4
        || value.len() > 23
        || !["SRR", "ERR", "DRR"]
            .iter()
            .any(|prefix| value.starts_with(prefix))
        || !value.as_bytes()[3..].iter().all(u8::is_ascii_digit)
    {
        bail!("public SRA discovery requires a canonical run accession");
    }
    Ok(())
}

pub(super) fn extend(
    runs: &mut [RunRecord],
    preference: DownloadPreference,
    lookup: &impl Fn(&str) -> Result<Option<RemoteFile>>,
    check: &impl Fn() -> Result<()>,
) -> Result<()> {
    use crate::download::ReqwestDownloader;
    for run in runs {
        check()?;
        if run
            .remote_files
            .iter()
            .any(|f| f.kind == RemoteFileKind::Sra)
            || preference == DownloadPreference::Fastq
                && ReqwestDownloader.fastq_recovery_available(run, DownloadPreference::Fastq)
            || !matches!(
                run.library_layout,
                LibraryLayout::Single | LibraryLayout::Paired
            )
        {
            continue;
        }
        accession(&run.run_accession)?;
        let archive = lookup(&run.run_accession)?;
        check()?;
        if let Some(archive) = archive {
            if archive.kind != RemoteFileKind::Sra {
                bail!("archive discovery returned a non-SRA source");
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
    check: &impl Fn() -> Result<()>,
) -> Result<Option<RemoteFile>> {
    accession(run)?;
    // One bounded response plus decoded JSON. No response is fetched or parsed
    // before complete admission; return the allowance with the compact descriptor.
    let _admission = resources
        .reserve(
            "archive-lookup",
            ResourceRequest {
                cpu_threads: 1,
                memory_bytes: 64 * MAX_BODY as u64 + 64 * 1024,
                ..Default::default()
            },
            check,
        )
        .context("SRA archive discovery admission failed")?;
    fetch(client, run, ENDPOINT, check)
}

fn fetch(
    client: &Client,
    run: &str,
    endpoint: &str,
    check: &impl Fn() -> Result<()>,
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
            let mut response = client
                .get(url.clone())
                .header(USER_AGENT, concat!("RNAA/", env!("CARGO_PKG_VERSION")))
                .header(ACCEPT, "application/json")
                .timeout(Duration::from_secs(30))
                .send()?
                .error_for_status()?;
            if response
                .content_length()
                .is_some_and(|n| n > MAX_BODY as u64)
            {
                bail!("SRA archive descriptor exceeds the response limit");
            }
            let mut body = Vec::new();
            let mut buffer = [0u8; 16 * 1024];
            loop {
                check()?;
                let count = response.read(&mut buffer)?;
                if count == 0 {
                    break;
                }
                if body.len().checked_add(count).is_none_or(|n| n > MAX_BODY) {
                    bail!("SRA archive descriptor exceeds the response limit");
                }
                body.extend_from_slice(&buffer[..count]);
            }
            check()?;
            response::parse(&body, run)
        },
        check,
    )
    .context("NCBI public SRA archive discovery failed")
}
