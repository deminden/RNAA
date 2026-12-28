//! Validate the publisher descriptor rather than constructing archive URLs.
use super::*;
use serde::{Deserialize, Deserializer, de};

#[derive(Deserialize)]
struct Response {
    version: String,
    result: [Bundle; 1],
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
    #[serde(rename = "locations", default, deserialize_with = "preferred_location")]
    location: Option<String>,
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

/// NCBI's own servers refuse some of the archives that its public copy on AWS has.
fn rank(url: &str) -> (bool, &str) {
    (!url.contains(".amazonaws.com/"), url)
}

impl Location {
    fn public_url(self) -> Option<String> {
        if self.ce_required
            || self.pay_required
            || self.rehydration_required
            || self.encrypted_for_project_id.is_some()
            || self.region == "dbgap"
            || self.expiration_date.is_some()
            || self.link.len() > 16 * 1024
        {
            return None;
        }
        let url = reqwest::Url::parse(&self.link).ok()?;
        (url.scheme() == "https"
            && url.host_str().is_some()
            && url.username().is_empty()
            && url.password().is_none()
            && url.query().is_none()
            && url.fragment().is_none())
        .then(|| url.to_string())
    }
}

fn preferred_location<'de, D: Deserializer<'de>>(
    deserializer: D,
) -> Result<Option<String>, D::Error> {
    struct Preferred;

    impl<'de> de::Visitor<'de> for Preferred {
        type Value = Option<String>;

        fn expecting(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
            f.write_str("an array of archive locations")
        }

        fn visit_seq<S: de::SeqAccess<'de>>(
            self,
            mut sequence: S,
        ) -> Result<Self::Value, S::Error> {
            let mut best: Option<String> = None;
            while let Some(location) = sequence.next_element::<Location>()? {
                if let Some(url) = location.public_url()
                    && best
                        .as_ref()
                        .is_none_or(|current| rank(&url) < rank(current))
                {
                    best = Some(url);
                }
            }
            Ok(best)
        }
    }

    deserializer.deserialize_seq(Preferred)
}

pub(super) fn parse(body: &[u8], run: &str) -> Result<Option<RemoteFile>> {
    // Dispatch by JSON shape so unknown fields can be skipped as they arrive.
    let first = body
        .iter()
        .copied()
        .find(|byte| !byte.is_ascii_whitespace());
    let bundle = if first == Some(b'[') {
        let [error]: [Bundle; 1] = serde_json::from_slice(body)?;
        if error.status == 200 {
            bail!("archive descriptor success requires a versioned response");
        }
        error
    } else {
        let Response {
            version,
            result: [bundle],
        } = serde_json::from_slice(body)?;
        if version != "2" {
            bail!("unsupported SRA archive descriptor version");
        }
        bundle
    };
    if bundle.bundle != run {
        bail!("SRA archive descriptor does not identify exactly the requested run");
    }
    match bundle.status {
        403 | 404 => return Ok(None),
        200 => {}
        code => return Err(retry::RemoteStatus(code).into()),
    }
    let mut selected: Option<RemoteFile> = None;
    let mut other = None;
    for file in bundle.files {
        if file.kind != "sra" {
            continue;
        }
        if file.accession != run {
            other = Some(file.accession);
            continue;
        }
        if !matches!(file.name.strip_prefix(run), Some("" | ".sra" | ".sra.1"))
            || file.noqual
            || file.ce_required
            || file.pay_required
            || file.rehydration_required
            || file.encrypted_for_project_id.is_some()
        {
            continue;
        }
        let Some(url) = file.location else {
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
            layout_change: None,
        };
        if let Some(previous) = &selected {
            if previous.md5 != candidate.md5 || previous.bytes != candidate.bytes {
                bail!("SRA archive descriptor contains ambiguous full-quality archives");
            }
            if rank(&previous.url) <= rank(&candidate.url) {
                continue;
            }
        }
        selected = Some(candidate);
    }
    if let (None, Some(other)) = (&selected, other) {
        // Studies that reuse older data register its runs again.
        return Err(Condition::InvalidInput.with_message(format_args!(
            "NCBI has no archive of its own for {run} and names that of {other}; {run} is probably a second registration of the same reads"
        )));
    }
    Ok(selected)
}
