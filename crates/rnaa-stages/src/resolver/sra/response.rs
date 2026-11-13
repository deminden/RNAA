//! Validate the publisher descriptor rather than constructing archive URLs.
use super::*;
use serde::Deserialize;

#[derive(Deserialize)]
#[serde(untagged)]
enum Response {
    Envelope {
        version: String,
        result: Vec<Bundle>,
    },
    Errors(Vec<Bundle>),
}
#[derive(Deserialize)]
struct Bundle {
    #[serde(alias = "accession")]
    bundle: String,
    status: u16,
    #[serde(default)]
    files: Vec<Archive>,
}
#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct Archive {
    accession: String,
    #[serde(rename = "type")]
    kind: String,
    name: String,
    size: Option<u64>,
    md5: Option<String>,
    #[serde(default)]
    noqual: bool,
    #[serde(default)]
    ce_required: bool,
    #[serde(default)]
    pay_required: bool,
    #[serde(default)]
    rehydration_required: bool,
    encrypted_for_project_id: Option<u64>,
    #[serde(default)]
    locations: Vec<Location>,
}
#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct Location {
    link: String,
    #[serde(default)]
    region: String,
    #[serde(default)]
    ce_required: bool,
    #[serde(default)]
    pay_required: bool,
    #[serde(default)]
    rehydration_required: bool,
    encrypted_for_project_id: Option<u64>,
    expiration_date: Option<String>,
}

pub(super) fn parse(body: &[u8], run: &str) -> Result<Option<RemoteFile>> {
    let bundles = match serde_json::from_slice::<Response>(body)? {
        Response::Envelope { version, result } if version == "2" => result,
        Response::Errors(errors) if errors.iter().all(|entry| entry.status != 200) => errors,
        _ => bail!("unsupported SRA archive descriptor version"),
    };
    if bundles.len() != 1 || bundles[0].bundle != run {
        bail!("SRA archive descriptor does not identify exactly the requested run");
    }
    let bundle = bundles.into_iter().next().unwrap();
    match bundle.status {
        403 | 404 => return Ok(None),
        200 => {}
        code => return Err(retry::RemoteStatus(code).into()),
    }
    let mut selected: Option<RemoteFile> = None;
    for file in bundle.files {
        if file.kind != "sra" {
            continue;
        }
        if file.accession != run {
            bail!("SRA archive belongs to a different run");
        }
        if ![run.to_owned(), format!("{run}.sra"), format!("{run}.sra.1")].contains(&file.name)
            || file.noqual
            || file.ce_required
            || file.pay_required
            || file.rehydration_required
            || file.encrypted_for_project_id.is_some()
        {
            continue;
        }
        let mut urls = file
            .locations
            .into_iter()
            .filter_map(|location| {
                if location.ce_required
                    || location.pay_required
                    || location.rehydration_required
                    || location.encrypted_for_project_id.is_some()
                    || location.region == "dbgap"
                    || location.expiration_date.is_some()
                {
                    return None;
                }
                let url = reqwest::Url::parse(&location.link).ok()?;
                (location.link.len() <= 16 * 1024
                    && url.scheme() == "https"
                    && url.host_str().is_some()
                    && url.username().is_empty()
                    && url.password().is_none()
                    && url.query().is_none()
                    && url.fragment().is_none())
                .then(|| url.to_string())
            })
            .collect::<Vec<_>>();
        urls.sort();
        urls.dedup();
        let Some(url) = urls.into_iter().next() else {
            continue;
        };
        let size = file
            .size
            .filter(|n| *n > 0 && *n <= i64::MAX as u64)
            .context("SRA archive descriptor lacks a positive representable size")?;
        let md5 = file.md5.context("SRA archive descriptor lacks its MD5")?;
        if md5.len() != 32 || !md5.bytes().all(|b| b.is_ascii_hexdigit()) {
            bail!("SRA archive descriptor has an invalid MD5");
        }
        let candidate = RemoteFile {
            url,
            md5: Some(md5.to_ascii_lowercase()),
            bytes: Some(size),
            kind: RemoteFileKind::Sra,
            basename: format!("{run}.sra"),
        };
        if let Some(previous) = &selected {
            if previous.md5 != candidate.md5 || previous.bytes != candidate.bytes {
                bail!("SRA archive descriptor contains ambiguous full-quality archives");
            }
            if previous.url <= candidate.url {
                continue;
            }
        }
        selected = Some(candidate);
    }
    Ok(selected)
}
