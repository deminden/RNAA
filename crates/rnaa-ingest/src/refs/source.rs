//! Source resolution, provider checksums, durable transfers and source snapshots.
use crate::http_transfer::{self, Target};
use anyhow::{Context, Result, bail};
use regex::Regex;
use reqwest::blocking::Client;
use reqwest::header::USER_AGENT;
use rnaa_storage::config::{GencodeOrganism, ProjectConfig, RefsConfig};
use rnaa_storage::error::Condition;
use rnaa_storage::generations::GenerationMetadataPlan;
use rnaa_storage::manifest::ManifestArtifact;
use rnaa_storage::paths::ProjectPaths;
use rnaa_storage::{ArtifactKind, Fence};
use serde_json::json;
use std::fs;
use std::path::{Path, PathBuf};
#[cfg(test)]
mod tests;

pub(super) fn verify_originals_checked(spec: &ReferenceSpec, fence: &Fence<'_>) -> Result<()> {
    for source in [&spec.transcript_source, &spec.gtf_source] {
        if let Some(input) = source.local_witness("REFERENCE_ORIGINAL") {
            input.require_current(
                fence,
                format_args!(
                    "reference source changed during preparation: {}",
                    source.location
                ),
            )?;
        }
    }
    Ok(())
}
pub(super) fn transfer_path(
    paths: &ProjectPaths,
    source: &SourceSpec,
    subject: &str,
) -> Result<PathBuf> {
    use rnaa_runtime::sha256::{Digest, Sha256};
    let key = hex::encode(Sha256::digest(serde_json::to_vec(&(
        &source.location,
        &source.md5,
        subject,
    ))?));
    Ok(paths.transfers_dir.join("refs").join(key).join("source"))
}
pub(super) struct MaterializedSource {
    pub(super) input: ManifestArtifact,
    pub(super) http: Option<crate::http_transfer::Checkpoint>,
    transfer: Option<PathBuf>,
    /// A file derived from the transfer, which `input` then refers to.
    derived: Option<PathBuf>,
    pub(super) execution: Option<crate::http_transfer::TransferExecution>,
}
impl MaterializedSource {
    /// The build holds the reference writer lock through post-commit cleanup.
    pub(super) fn discard_transfer(&self) -> Result<()> {
        if let Some(path) = &self.derived {
            fs::remove_file(path)?;
        }
        if let Some(path) = &self.transfer {
            fs::remove_file(path)?;
            crate::http_transfer::remove_checkpoint(path, &Fence::never())?;
        }
        Ok(())
    }

    pub(super) fn replace(&mut self, input: ManifestArtifact, path: PathBuf) {
        self.input = input;
        self.derived = Some(path);
    }
}
pub(super) fn acquire_source(
    source: &SourceSpec,
    kind: rnaa_storage::ArtifactKind,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    subject: &str,
    admission: &rnaa_storage::resources::ExecutionResources,
    fence: &Fence<'_>,
) -> Result<MaterializedSource> {
    fence.poll()?;
    // Planning authenticates the original bytes while decoding and copying.
    if let Some(input) = source.local_witness(kind.as_str()) {
        return Ok(MaterializedSource {
            input,
            http: None,
            transfer: None,
            derived: None,
            execution: None,
        });
    }
    let verification = admission.reserve(
        "source_verify",
        rnaa_storage::resources::ResourceRequest::compute(
            1,
            GenerationMetadataPlan::PROCESS_MEMORY_BYTES,
        ),
        fence,
    )?;
    let kind = kind.as_str();
    let path = transfer_path(paths, source, subject)?;
    // Authenticate the publisher digest and capture the planning witness from the same bytes.
    let cached = if let Some(md5) = &source.md5 {
        match ManifestArtifact::snapshot_matching_md5_checked(kind, &path, None, md5, fence) {
            Ok(witness) => witness,
            Err(error) if error.is::<std::io::Error>() => {
                fence.check_now()?;
                None
            }
            Err(error) => return Err(error),
        }
    } else {
        None
    };
    let (input, http, execution) = if let Some(input) = cached {
        (input, http_transfer::receipt(&path).ok(), None)
    } else {
        drop(verification);
        let transfer = http_transfer::download(
            Target::new(&source.location, &path, source.md5.as_deref(), None),
            &config.download,
            admission,
            fence,
        )?;
        (
            transfer.artifact(kind, &path),
            Some(transfer.receipt().clone()),
            Some(transfer.execution),
        )
    };
    fence.poll()?;
    Ok(MaterializedSource {
        input,
        http,
        transfer: Some(path),
        derived: None,
        execution,
    })
}
#[derive(Debug, Clone)]
pub(super) struct ReferenceSpec {
    pub(super) reference_id: String,
    pub(super) provider: String,
    pub(super) organism: String,
    pub(super) release: String,
    /// The transcript selection of a preset reference.
    pub(super) transcripts: Option<&'static str>,
    pub(super) transcript_source: SourceSpec,
    pub(super) gtf_source: SourceSpec,
    pub(super) checksum_catalog: Option<serde_json::Value>,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
enum SourceKind {
    RemoteUrl,
    LocalFile,
}

#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub(super) struct SourceSpec {
    kind: SourceKind,
    location: String,
    pub(super) gzip: bool,
    pub(super) sha256: Option<String>,
    pub(super) md5: Option<String>,
    #[serde(skip)]
    local_size: Option<u64>,
}

impl SourceSpec {
    fn local_witness(&self, kind: &str) -> Option<ManifestArtifact> {
        Some(ManifestArtifact::from_sha256(
            kind,
            Path::new(&self.location),
            self.sha256.clone()?,
            self.local_size?,
        ))
    }

    fn remote(location: impl Into<String>, gzip: bool, md5: Option<String>) -> Self {
        Self {
            kind: SourceKind::RemoteUrl,
            location: location.into(),
            gzip,
            sha256: None,
            md5,
            local_size: None,
        }
    }
}

/// The transcripts that a preset reference includes. Its name is part of the
/// reference ID, so a changed selection never reuses an earlier reference.
pub(super) fn preset_transcripts(config: &RefsConfig) -> &'static str {
    if config.include_alt {
        "annotated_with_alt_v1"
    } else {
        "annotated_v1"
    }
}

const GENCODE: &str = "https://ftp.ebi.ac.uk/pub/databases/gencode";

#[cfg(test)]
thread_local! {
    pub(super) static TEST_GENCODE: std::cell::RefCell<Option<String>> =
        const { std::cell::RefCell::new(None) };
}

fn gencode_root() -> String {
    #[cfg(test)]
    if let Some(root) = TEST_GENCODE.with_borrow(Clone::clone) {
        return root;
    }
    GENCODE.into()
}

pub(super) fn resolve_reference_spec(
    config: &ProjectConfig,
    fence: &Fence<'_>,
) -> Result<ReferenceSpec> {
    if !config.refs.custom_cdna.is_empty() || !config.refs.custom_gtf.is_empty() {
        let cdna = PathBuf::from(&config.refs.custom_cdna);
        let gtf = PathBuf::from(&config.refs.custom_gtf);
        if let Some(missing) = [&cdna, &gtf].into_iter().find(|path| !path.exists()) {
            return Err(Condition::InvalidConfiguration.with_message(format_args!(
                "custom reference file not found: {}",
                missing.display()
            )));
        }
        let snapshot = |kind: ArtifactKind, path: &Path| {
            ManifestArtifact::snapshot_prefix_checked(kind.as_str(), path, fence)
        };
        let (cdna, cdna_magic) = snapshot(ArtifactKind::ReferenceCdna, &cdna)?;
        let (gtf, gtf_magic) = snapshot(ArtifactKind::ReferenceGtf, &gtf)?;
        let reference_id = format!("custom_{}_{}", &cdna.checksum[..12], &gtf.checksum[..12],);
        let local = |source: ManifestArtifact, magic: [u8; 2]| SourceSpec {
            kind: SourceKind::LocalFile,
            location: source.path,
            gzip: magic == [0x1f, 0x8b],
            sha256: Some(source.checksum),
            md5: None,
            local_size: Some(source.bytes),
        };
        return Ok(ReferenceSpec {
            reference_id,
            provider: "custom".to_string(),
            organism: config.refs.organism.clone(),
            release: "custom".to_string(),
            transcripts: None,
            transcript_source: local(cdna, cdna_magic),
            gtf_source: local(gtf, gtf_magic),
            checksum_catalog: None,
        });
    }

    let (organism, requested_release) = config.refs.gencode_source()?;
    let (directory, prefix) = match organism {
        GencodeOrganism::Human => ("Gencode_human", "gencode.v"),
        GencodeOrganism::Mouse => ("Gencode_mouse", "gencode.vM"),
    };
    let folder = requested_release
        .as_ref()
        .map(|release| format!("release_{}", release.trim_start_matches('v')))
        .unwrap_or_else(|| "latest_release".into());
    let root = gencode_root();
    let base = format!("{root}/{directory}/{folder}/");
    fence.poll()?;
    let client = crate::metadata_http_client()?;
    let listing = fetch_listing(&client, &base)?;
    let (transcript_file, gtf_file, release) = matching_release_files(
        &listing,
        prefix,
        requested_release.as_deref(),
        config.refs.include_alt,
    )?;
    // Resolve latest to a concrete release before fetching either source/checksum.
    let base = format!(
        "{root}/{directory}/release_{}/",
        release.trim_start_matches('v')
    );
    let catalog_url = format!("{base}MD5SUMS");
    fence.poll()?;
    let catalog = fetch_listing(&client, &catalog_url)?;
    let remote = |file: &str| -> Result<_> {
        Ok(SourceSpec::remote(
            format!("{base}{file}"),
            true,
            Some(provider_md5(&catalog, file)?),
        ))
    };
    let transcript_source = remote(&transcript_file)?;
    let gtf_source = remote(&gtf_file)?;
    Ok(ReferenceSpec {
        reference_id: format!(
            "{}_gencode_{}_{}",
            config.refs.organism,
            sanitize_release_id(&release),
            preset_transcripts(&config.refs)
        ),
        provider: "gencode".into(),
        organism: config.refs.organism.clone(),
        release,
        transcripts: Some(preset_transcripts(&config.refs)),
        transcript_source,
        gtf_source,
        checksum_catalog: Some(json!({"url":catalog_url,"contents":catalog})),
    })
}
pub(super) fn matching_release_files(
    listing: &str,
    prefix: &str,
    requested: Option<&str>,
    include_alt: bool,
) -> Result<(String, String, String)> {
    let regex = Regex::new(&format!(r#"href="(({prefix}\d+)\.transcripts\.fa\.gz)""#))?;
    let mut files = regex
        .captures_iter(listing)
        .filter_map(|capture| capture.get(1).map(|value| value.as_str().to_string()))
        .filter_map(|name| extract_gencode_release(&name).map(|release| (name, release)))
        .filter(|(_, release)| {
            requested.is_none_or(|value| {
                value.trim_start_matches('v') == release.trim_start_matches('v')
            })
        })
        .collect::<Vec<_>>();
    files.sort_by_key(|(_, release)| {
        release
            .trim_start_matches('v')
            .trim_start_matches('M')
            .parse::<u32>()
            .unwrap_or(0)
    });
    let (transcript, release) = files
        .pop()
        .context("reference listing does not contain the requested transcript release")?;
    let gtf = format!(
        "{prefix}{}.{}annotation.gtf.gz",
        release.trim_start_matches('v').trim_start_matches('M'),
        if include_alt {
            "chr_patch_hapl_scaff."
        } else {
            ""
        }
    );
    if !listing.contains(&format!("href=\"{gtf}\"")) {
        bail!("reference FASTA and GTF do not belong to the same release");
    }
    Ok((transcript, gtf, release))
}
pub(super) fn provider_md5(catalog: &str, name: &str) -> Result<String> {
    let mut result = None;
    for line in catalog.lines() {
        let fields = line.split_whitespace().collect::<Vec<_>>();
        if fields.len() == 2 && fields[1].trim_start_matches('*').trim_start_matches("./") == name {
            if result.is_some()
                || fields[0].len() != 32
                || !fields[0].bytes().all(|value| value.is_ascii_hexdigit())
            {
                bail!("invalid or duplicate provider checksum for {name}");
            }
            result = Some(fields[0].to_ascii_lowercase());
        }
    }
    result.with_context(|| format!("provider checksum missing for {name}"))
}
pub(super) fn fetch_listing(client: &Client, url: &str) -> Result<String> {
    use std::io::Read;
    let response = client
        .get(url)
        .header(USER_AGENT, concat!("RNAA/", env!("CARGO_PKG_VERSION")))
        .send()
        .and_then(reqwest::blocking::Response::error_for_status)
        .with_context(|| format!("failed to fetch {url}"))?;
    let mut text = String::new();
    response.take(1024 * 1024 + 1).read_to_string(&mut text)?;
    if text.len() > 1024 * 1024 {
        bail!("reference provider listing/checksum catalog exceeds 1 MiB");
    }
    Ok(text)
}

pub(super) fn extract_gencode_release(file_name: &str) -> Option<String> {
    Regex::new(r"(vM?\d+)")
        .ok()
        .and_then(|regex| regex.captures(file_name))
        .and_then(|captures| captures.get(1).map(|value| value.as_str().to_string()))
}

pub(super) fn sanitize_release_id(release: &str) -> String {
    release.replace('.', "_")
}
