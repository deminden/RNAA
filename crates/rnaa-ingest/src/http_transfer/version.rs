//! Advisory current-version checks for a historical snapshot without a checksum.
use super::{Checkpoint, DownloadConfig, Result, identity_client};
use anyhow::Context;
use reqwest::{
    StatusCode,
    header::{ACCEPT_ENCODING, CONTENT_ENCODING, CONTENT_LENGTH, ETAG, IF_NONE_MATCH},
};
use rnaa_storage::{Fence, ManifestArtifact, RemoteFile};
use serde_json::{Value, json};
use std::time::Duration;

fn strong_etag(tag: &str) -> bool {
    let bytes = tag.as_bytes();
    bytes.len() >= 2
        && bytes.first() == Some(&b'"')
        && bytes.last() == Some(&b'"')
        && bytes[1..bytes.len() - 1]
            .iter()
            .all(|byte| *byte == 0x21 || (0x23..=0x7e).contains(byte))
}

pub(crate) fn validate_saved_version(
    source: &RemoteFile,
    artifact: &ManifestArtifact,
    saved: &Checkpoint,
    config: &DownloadConfig,
    fence: &Fence<'_>,
) -> Result<Option<Value>> {
    fence.poll()?;
    let Some(etag) = saved.etag.as_deref().filter(|tag| strong_etag(tag)) else {
        return Ok(None);
    };
    if source.md5.is_some() || !saved.matches_completed(source, artifact) {
        return Ok(None);
    }
    let (url, bytes) = (source.url.as_str(), artifact.bytes);
    config.validate()?;
    let timeout = Duration::from_secs(config.read_timeout_seconds.min(config.max_transfer_seconds));
    let _ = std::time::Instant::now()
        .checked_add(timeout)
        .context("HTTP origin validation timeout is too large")?;
    let client = identity_client(config, timeout)?;
    let response = client
        .head(url)
        .header(ACCEPT_ENCODING, "identity")
        .header(IF_NONE_MATCH, etag)
        .send();
    fence.poll()?;
    let Ok(response) = response else {
        return Ok(None);
    };
    if !matches!(response.status(), StatusCode::OK | StatusCode::NOT_MODIFIED)
        || response.url().as_str() != saved.effective_url
        || response
            .headers()
            .get(ETAG)
            .and_then(|value| value.to_str().ok())
            != Some(etag)
        || response
            .headers()
            .get(CONTENT_ENCODING)
            .is_some_and(|value| value.as_bytes() != b"identity")
    {
        return Ok(None);
    }
    if let Some(length) = response.headers().get(CONTENT_LENGTH)
        && length
            .to_str()
            .ok()
            .and_then(|value| value.parse::<u64>().ok())
            != Some(bytes)
    {
        return Ok(None);
    }
    Ok(Some(
        json!({"schema_version":1,"kind":"http_strong_etag","method":"HEAD","url":url,
        "effective_url":response.url().as_str(),"etag":etag,"bytes":bytes,"sha256":artifact.checksum,
        "status":response.status().as_u16(),"checked_at":rnaa_storage::util::now_rfc3339()}),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::test_http::{accept, respond, serve};
    use rnaa_storage::error::{Condition, condition};
    use serde::Deserialize;
    use std::thread::JoinHandle;

    fn serve_head(status: &'static str, headers: String) -> (String, JoinHandle<()>) {
        serve("/reads.fastq", move |listener| {
            let (mut stream, request) = accept(&listener, 5);
            assert!(request.starts_with("HEAD /reads.fastq "), "{request}");
            assert!(
                request
                    .to_ascii_lowercase()
                    .lines()
                    .skip(1)
                    .any(|line| { line.starts_with("if-none-match: \"v1\"") })
            );
            respond(&mut stream, status, &headers);
        })
        .unwrap()
    }
    fn saved(url: &str) -> Value {
        json!({"schema_version":1,"url":url,"expected_md5":null,"expected_bytes":4,"effective_url":url,
            "etag":"\"v1\"","last_modified":null,"total_bytes":4,"committed_bytes":4,"prefix_sha256":"a".repeat(64)})
    }

    fn validate(url: &str, receipt: &Value, fence: &Fence<'_>) -> Result<Option<Value>> {
        let source = RemoteFile {
            url: url.into(),
            md5: None,
            bytes: Some(4),
            kind: rnaa_storage::RemoteFileKind::Fastq,
            basename: "reads.fastq".into(),
        };
        let artifact = ManifestArtifact::from_sha256(
            "FASTQ_SINGLE",
            std::path::Path::new("reads.fastq"),
            "a".repeat(64),
            4,
        );
        let Ok(checkpoint) = Checkpoint::deserialize(receipt) else {
            return Ok(None);
        };
        validate_saved_version(
            &source,
            &artifact,
            &checkpoint,
            &DownloadConfig::default(),
            fence,
        )
    }

    #[test]
    fn strong_origin_checks_require_matching_representation_not_just_success_or_304() -> Result<()>
    {
        for (status, etag, length, encoding, accepted) in [
            ("200 OK", Some("\"v1\""), Some("4"), None, true),
            ("304 Not Modified", Some("\"v1\""), None, None, true),
            ("304 Not Modified", None, None, None, false),
            ("304 Not Modified", Some("W/\"v1\""), None, None, false),
            ("200 OK", Some("\"v2\""), Some("4"), None, false),
            ("200 OK", Some("\"v1\""), Some("5"), None, false),
            ("200 OK", Some("\"v1\""), Some("4"), Some("gzip"), false),
            (
                "405 Method Not Allowed",
                Some("\"v1\""),
                Some("4"),
                None,
                false,
            ),
        ] {
            let mut headers = String::new();
            if let Some(etag) = etag {
                headers.push_str(&format!("ETag: {etag}\r\n"));
            }
            if let Some(length) = length {
                headers.push_str(&format!("Content-Length: {length}\r\n"));
            }
            if let Some(encoding) = encoding {
                headers.push_str(&format!("Content-Encoding: {encoding}\r\n"));
            }
            let (url, handle) = serve_head(status, headers);
            let result = validate(&url, &saved(&url), &Fence::never())?;
            handle.join().unwrap();
            assert_eq!(result.is_some(), accepted, "status={status} etag={etag:?}");
        }
        Ok(())
    }
    #[test]
    fn invalid_saved_validators_and_mismatched_witnesses_cannot_prove_current_content() -> Result<()>
    {
        for tag in ["W/\"v1\"", "v1", "\"a\",\"b\"", "\"space tag\"", "\"a\n\""] {
            assert!(!strong_etag(tag));
        }
        assert!(strong_etag("\"v1\""));
        assert!(strong_etag("\"a,b\""));
        let url = "http://127.0.0.1:1/reads.fastq";
        for (field, value) in [
            ("prefix_sha256", json!("b".repeat(64))),
            ("committed_bytes", json!(3)),
            ("expected_bytes", json!(5)),
            ("unknown", json!(true)),
            ("etag", json!("W/\"v1\"")),
        ] {
            let mut receipt = saved(url);
            receipt[field] = value;
            assert!(
                validate(url, &receipt, &Fence::never())?.is_none(),
                "{field}"
            );
        }
        Ok(())
    }
    #[test]
    fn cancellation_after_origin_validation_propagates_instead_of_becoming_a_cache_miss() {
        let (url, handle) = serve_head("304 Not Modified", "ETag: \"v1\"\r\n".into());
        let calls = std::sync::atomic::AtomicUsize::new(0);
        let result = validate(
            &url,
            &saved(&url),
            &Fence::with_interval(
                &|| {
                    if calls.fetch_add(1, std::sync::atomic::Ordering::SeqCst) > 0 {
                        return Err(Condition::Cancelled.with_message("cancelled"));
                    }
                    Ok(())
                },
                Duration::ZERO,
            ),
        );
        handle.join().unwrap();
        assert_eq!(condition(&result.unwrap_err()), Some(Condition::Cancelled));
    }
}
