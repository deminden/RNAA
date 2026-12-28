use super::checkpoint::hash_prefix;
use super::*;
use crate::test_http::{accept, respond, serve};
use rnaa_runtime::test_wait::{spawn_ready, test_command};
mod admission;
use rnaa_storage::error::{Condition, condition};
use rnaa_storage::util::write_json_pretty;
use std::{
    io::Write,
    sync::{
        Arc,
        atomic::{AtomicBool, AtomicUsize, Ordering},
    },
    thread,
};

fn download_part(
    url: &str,
    part: &Path,
    md5: Option<&str>,
    expected_bytes: Option<u64>,
    config: &DownloadConfig,
    fence: &Fence<'_>,
) -> Result<CompletedTransfer> {
    download_with_test_pool(Target::new(url, part, md5, expected_bytes), config, fence)
}

fn download_with_test_pool(
    target: Target<'_>,
    config: &DownloadConfig,
    fence: &Fence<'_>,
) -> Result<CompletedTransfer> {
    let resources = admission::context(target.part.parent().context("fixture has no parent")?)?;
    download(target, config, &resources, fence)
}

struct Reply {
    status: &'static str,
    headers: String,
    body: Vec<u8>,
    expect: Vec<&'static str>,
    absent: Vec<&'static str>,
    resume: bool,
    before_send: Option<Box<dyn FnOnce() + Send>>,
}
fn reply(status: &'static str, headers: &str, body: &[u8]) -> Reply {
    Reply {
        status,
        headers: headers.into(),
        body: body.into(),
        expect: vec![],
        absent: vec![],
        resume: false,
        before_send: None,
    }
}
fn range_start(request: &str) -> Option<usize> {
    request
        .lines()
        .find_map(|line| line.strip_prefix("range: bytes="))?
        .trim()
        .strip_suffix('-')?
        .parse()
        .ok()
}

fn range_headers(start: usize, size: usize, total: usize) -> String {
    format!(
        "Content-Length: {size}\r\nContent-Range: bytes {start}-{}/{total}\r\nETag: \"v1\"\r\n",
        start + size - 1
    )
}

fn partial_reply(start: usize, total: usize, body: &[u8]) -> Reply {
    reply(
        "206 Partial Content",
        &range_headers(start, body.len(), total),
        body,
    )
}

fn full_reply(body: &[u8], tag: &str) -> Reply {
    reply(
        "200 OK",
        &format!("Content-Length: {}\r\nETag: \"{tag}\"\r\n", body.len()),
        body,
    )
}

fn server(replies: Vec<Reply>) -> (String, thread::JoinHandle<()>) {
    serve("/file", move |listener| {
        for mut reply in replies {
            let (mut stream, request) = accept(&listener, 8);
            let headers = request.to_ascii_lowercase();
            if reply.resume {
                let start = range_start(&headers).unwrap();
                assert!(start > 0 && start < reply.body.len());
                reply.headers = range_headers(start, reply.body.len() - start, reply.body.len());
                reply.body = reply.body[start..].to_vec();
            }
            assert!(headers.contains("accept-encoding: identity"));
            for required in reply.expect {
                assert!(headers.contains(required), "missing {required}: {headers}");
            }
            for forbidden in reply.absent {
                assert!(
                    !headers.contains(forbidden),
                    "unexpected {forbidden}: {headers}"
                );
            }
            if let Some(before_send) = reply.before_send {
                before_send();
            }
            respond(&mut stream, reply.status, &reply.headers);
            // A cancellation test may deliberately close while data is sent.
            let _ = stream.write_all(&reply.body);
        }
    })
    .unwrap()
}

pub(crate) fn serve_download(body: &[u8]) -> (String, thread::JoinHandle<()>) {
    server(vec![reply(
        "200 OK",
        &format!("Content-Length: {}\r\n", body.len()),
        body,
    )])
}

/// Answer one request with an error status.
pub(crate) fn refuse_download(status: &'static str) -> (String, thread::JoinHandle<()>) {
    server(vec![reply(status, "Content-Length: 0\r\n", b"")])
}

fn config() -> DownloadConfig {
    DownloadConfig {
        retries: 0,
        backoff_seconds: vec![0],
        read_timeout_seconds: 5,
        max_transfer_seconds: 10,
        ..Default::default()
    }
}
fn prefix(url: &str, path: &Path, bytes: &[u8], total: u64, etag: Option<&str>) {
    fs::write(path, bytes).unwrap();
    let hash = hash_prefix(path, bytes.len() as u64).unwrap();
    write_json_pretty(
        &sidecar(path),
        &Checkpoint {
            schema_version: 1,
            url: url.into(),
            expected_md5: None,
            expected_bytes: Some(total),
            effective_url: url.into(),
            etag: etag.map(str::to_owned),
            last_modified: None,
            total_bytes: Some(total),
            committed_bytes: bytes.len() as u64,
            prefix_sha256: digest(&hash),
        },
    )
    .unwrap();
}

fn resumable_part(url: &str, bytes: &[u8]) -> Result<(tempfile::TempDir, PathBuf)> {
    let temp = tempfile::tempdir()?;
    let part = temp.path().join("part");
    prefix(url, &part, bytes, 8, Some("\"v1\""));
    Ok((temp, part))
}

#[test]
fn resumes_exact_ranges_and_restarts_when_the_server_sends_a_full_representation() -> Result<()> {
    for full in [false, true] {
        let mut response = if full {
            full_reply(b"newbytes", "v2")
        } else {
            partial_reply(4, 8, b"efgh")
        };
        response.expect = vec!["range: bytes=4-", "if-range: \"v1\""];
        let (url, server) = server(vec![response]);
        let (_temp, part) = resumable_part(&url, b"abcd")?;
        download_part(&url, &part, None, Some(8), &config(), &Fence::never())?;
        assert_eq!(
            fs::read(&part)?,
            if full { b"newbytes" } else { b"abcdefgh" }
        );
        server.join().unwrap();
    }
    Ok(())
}

#[test]
fn malformed_partial_headers_never_append_to_the_verified_prefix() -> Result<()> {
    for headers in [
        "Content-Length: 4\r\nETag: \"v1\"\r\n",
        "Content-Length: 4\r\nContent-Range: bytes 3-6/8\r\nETag: \"v1\"\r\n",
        "Content-Length: 3\r\nContent-Range: bytes 4-7/8\r\nETag: \"v1\"\r\n",
        "Content-Length: 4\r\nContent-Range: bytes 4-7/*\r\nETag: \"v1\"\r\n",
    ] {
        let (url, server) = server(vec![reply("206 Partial Content", headers, b"efgh")]);
        let (_temp, part) = resumable_part(&url, b"abcd")?;
        assert!(download_part(&url, &part, None, Some(8), &config(), &Fence::never()).is_err());
        assert_eq!(fs::read(&part)?, b"abcd");
        server.join().unwrap();
    }
    Ok(())
}

#[test]
fn changed_entities_and_inconsistent_totals_restart_instead_of_mixing_versions() -> Result<()> {
    for bad in [
        "Content-Length: 4\r\nContent-Range: bytes 4-7/8\r\nETag: \"v2\"\r\n",
        "Content-Length: 4\r\nContent-Range: bytes 4-7/9\r\nETag: \"v1\"\r\n",
    ] {
        let mut full = full_reply(b"newbytes", "v2");
        full.absent = vec!["range:"];
        let (url, server) = server(vec![reply("206 Partial Content", bad, b"efgh"), full]);
        let (_temp, part) = resumable_part(&url, b"abcd")?;
        let mut config = config();
        config.retries = 1;
        download_part(&url, &part, None, Some(8), &config, &Fence::never())?;
        assert_eq!(fs::read(&part)?, b"newbytes");
        server.join().unwrap();
    }
    Ok(())
}

#[test]
fn truncated_bodies_resume_from_the_durable_checkpoint() -> Result<()> {
    for private_output in [false, true] {
        let mut resumed = partial_reply(4, 8, b"efgh");
        resumed.expect = vec!["range: bytes=4-", "if-range: \"v1\""];
        let (url, server) = server(vec![
            reply("200 OK", "Content-Length: 8\r\nETag: \"v1\"\r\n", b"abcd"),
            resumed,
        ]);
        let temp = tempfile::tempdir()?;
        let part = temp.path().join("part");
        let mut config = config();
        config.retries = 1;
        let mut target = Target::new(&url, &part, None, Some(8));
        if private_output {
            target = target.with_private_output();
            #[cfg(target_os = "macos")]
            if rnaa_storage::filesystem::type_name(temp.path()).as_deref() == Some("hfs") {
                target = target.with_publication_directory(temp.path(), true);
                assert!(target.track_hfs_writes());
            }
        }
        let completed = download_with_test_pool(target, &config, &Fence::never())?;
        let apfs = cfg!(target_os = "macos")
            && rnaa_storage::filesystem::type_name(temp.path()).as_deref() == Some("apfs");
        assert_eq!(completed.private_file.is_some(), private_output && apfs);
        assert_eq!(fs::read(&part)?, b"abcdefgh");
        server.join().unwrap();
    }
    Ok(())
}

#[cfg(unix)]
#[test]
fn interruption_without_progress_keeps_the_durable_checkpoint() -> Result<()> {
    use std::{os::unix::fs::MetadataExt, sync::Mutex};

    let (url, peer) = server(vec![reply(
        "200 OK",
        "Content-Length: 8\r\nETag: \"v1\"\r\n",
        b"",
    )]);
    let temp = tempfile::tempdir()?;
    let part = temp.path().join("part");
    let receipt = sidecar(&part);
    let installed = Mutex::new(None);
    let probe = || {
        let mut installed = installed.lock().unwrap();
        if installed.is_none()
            && let Ok(file) = File::open(&receipt)
        {
            *installed = Some(file);
        }
        Ok(())
    };
    assert!(
        download_part(
            &url,
            &part,
            None,
            Some(8),
            &config(),
            &Fence::unthrottled(&probe)
        )
        .is_err()
    );
    peer.join().unwrap();
    let first = installed
        .into_inner()
        .unwrap()
        .context("transfer never installed its initial checkpoint")?
        .metadata()?;
    let last = fs::metadata(&receipt)?;
    assert_eq!((first.dev(), first.ino()), (last.dev(), last.ino()));
    let saved: Checkpoint = serde_json::from_reader(File::open(receipt)?)?;
    assert_eq!(saved.committed_bytes, 0);
    assert_eq!(saved.prefix_sha256, digest(&Sha256::new()));
    Ok(())
}

#[test]
fn accepts_only_proven_complete_416_responses() -> Result<()> {
    let modified = "Mon, 01 Dec 2025 00:00:00 GMT";
    for (length, tag, same_url, valid) in [
        (8, "v1", true, true),
        (9, "v1", true, false),
        (8, "v2", true, false),
        (8, "v1", false, false),
    ] {
        let headers = format!(
            "Content-Range: bytes */{length}\r\nETag: \"{tag}\"\r\nLast-Modified: {modified}\r\nContent-Length: 0\r\n"
        );
        let (url, server) = server(vec![reply("416 Range Not Satisfiable", &headers, b"")]);
        let (temp, part) = resumable_part(&url, b"abcdefgh")?;
        let mut saved = receipt(&part)?;
        saved.last_modified = Some(modified.into());
        if !same_url {
            saved.effective_url = format!("{url}?previous=1");
        }
        fs::write(sidecar(&part), serde_json::to_vec(&saved)?)?;
        let mut tail = OpenOptions::new().append(true).open(&part)?;
        tail.write_all(b"uncommitted")?;
        drop(tail);
        let result = download_with_test_pool(
            Target::new(&url, &part, None, Some(8)).with_private_output(),
            &config(),
            &Fence::never(),
        );
        assert_eq!(result.is_ok(), valid);
        assert_eq!(file_len(&part), if valid { 8 } else { 0 });
        if valid {
            let completed = result?;
            let apfs = cfg!(target_os = "macos")
                && rnaa_storage::filesystem::type_name(temp.path()).as_deref() == Some("apfs");
            assert_eq!(completed.private_file.is_some(), apfs);
            assert_eq!(fs::read(&part)?, b"abcdefgh");
        }
        server.join().unwrap();
    }
    Ok(())
}

#[cfg(unix)]
#[test]
fn a_replaced_checkpoint_cannot_accept_a_range_or_confirm_completion() -> Result<()> {
    let completed = reply(
        "416 Range Not Satisfiable",
        "Content-Range: bytes */8\r\nETag: \"v1\"\r\nContent-Length: 0\r\n",
        b"",
    );
    for (bytes, mut response) in [
        (b"abcd".as_slice(), partial_reply(4, 8, b"efgh")),
        (b"abcdefgh".as_slice(), completed),
    ] {
        let project = tempfile::tempdir()?;
        let part = project.path().join("part");
        let original = project.path().join("original");
        let replacement_path = part.clone();
        let saved_path = original.clone();
        response.before_send = Some(Box::new(move || {
            fs::rename(&replacement_path, saved_path).unwrap();
            fs::write(replacement_path, bytes).unwrap();
        }));
        let (url, server) = server(vec![response]);
        prefix(&url, &part, bytes, 8, Some("\"v1\""));
        let saved = fs::read(sidecar(&part))?;
        let result = download_part(&url, &part, None, Some(8), &config(), &Fence::never());
        server.join().unwrap();
        assert_eq!(
            condition(&result.unwrap_err()),
            Some(Condition::InputChanged)
        );
        assert_eq!(fs::read(&part)?, bytes);
        assert_eq!(fs::read(&original)?, bytes);
        assert_eq!(fs::read(sidecar(&part))?, saved);
    }
    Ok(())
}

fn file_len(path: &Path) -> u64 {
    fs::metadata(path).unwrap().len()
}

#[test]
fn corrupt_or_unvalidated_prefixes_are_discarded_and_uncommitted_tails_are_truncated() -> Result<()>
{
    for mode in ["corrupt", "unvalidated", "tail", "different-url"] {
        let mut response = if mode == "tail" {
            partial_reply(4, 8, b"efgh")
        } else {
            full_reply(b"abcdefgh", "v1")
        };
        if mode == "tail" {
            response.expect = vec!["range: bytes=4-"];
        } else {
            response.absent = vec!["range:"];
        }
        let (url, server) = server(vec![response]);
        let temp = tempfile::tempdir()?;
        let part = temp.path().join("part");
        prefix(
            if mode == "different-url" {
                "http://example.invalid/old"
            } else {
                &url
            },
            &part,
            b"abcd",
            8,
            if mode == "unvalidated" {
                None
            } else {
                Some("\"v1\"")
            },
        );
        if mode == "corrupt" {
            fs::write(&part, b"BAD!")?;
        }
        if mode == "tail" {
            OpenOptions::new()
                .append(true)
                .open(&part)?
                .write_all(b"uncommitted")?;
        }
        download_part(&url, &part, None, Some(8), &config(), &Fence::never())?;
        assert_eq!(fs::read(&part)?, b"abcdefgh");
        server.join().unwrap();
    }
    Ok(())
}

#[test]
fn short_valid_ranges_make_progress_and_authoritative_md5_is_enforced() -> Result<()> {
    let temp = tempfile::tempdir()?;
    let part = temp.path().join("part");
    let expected = temp.path().join("expected");
    fs::write(&expected, b"abcdefgh")?;
    let md5 =
        rnaa_storage::util::file_checksum::<rnaa_storage::util::Md5>(&expected)?.to_uppercase();
    let (url, server) = server(vec![
        partial_reply(0, 8, b"abcd"),
        partial_reply(4, 8, b"efgh"),
    ]);
    download_part(&url, &part, Some(&md5), Some(8), &config(), &Fence::never())?;
    assert_eq!(fs::read(&part)?, b"abcdefgh");
    server.join().unwrap();
    let (url, server) = self::server(vec![reply("200 OK", "Content-Length: 8\r\n", b"badbytes")]);
    assert!(download_part(&url, &part, Some(&md5), Some(8), &config(), &Fence::never()).is_err());
    assert_eq!(file_len(&part), 0);
    server.join().unwrap();
    Ok(())
}

#[test]
fn sequential_downloads_from_one_origin_share_the_connection() -> Result<()> {
    let (url, server) = serve("", |listener| {
        let (mut stream, first) = accept(&listener, 5);
        assert!(first.starts_with("GET /first "));
        stream
            .write_all(b"HTTP/1.1 200 OK\r\nContent-Length: 4\r\n\r\nabcd")
            .unwrap();
        let second = crate::test_http::read_request(&mut stream);
        assert!(second.starts_with("GET /second "));
        stream
            .write_all(b"HTTP/1.1 200 OK\r\nContent-Length: 4\r\n\r\nefgh")
            .unwrap();
    })?;
    let root = tempfile::tempdir()?;
    let config = DownloadConfig {
        connect_timeout_seconds: 5,
        ..config()
    };
    for (name, bytes) in [("first", b"abcd"), ("second", b"efgh")] {
        let part = root.path().join(name);
        download_part(
            &format!("{url}/{name}"),
            &part,
            None,
            Some(4),
            &config,
            &Fence::never(),
        )?;
        assert_eq!(fs::read(part)?, bytes);
    }
    server.join().unwrap();
    Ok(())
}

#[cfg(target_os = "macos")]
#[test]
fn private_range_continuation_keeps_its_checkpointed_bytes() -> Result<()> {
    let temp = tempfile::tempdir()?;
    if rnaa_storage::filesystem::type_name(temp.path()).as_deref() != Some("apfs") {
        return Ok(());
    }
    let part = temp.path().join("part");
    let mut remainder = partial_reply(4, 8, b"efgh");
    remainder.expect = vec!["range: bytes=4-", "if-range: \"v1\""];
    let (url, server) = server(vec![partial_reply(0, 8, b"abcd"), remainder]);
    let replaced = AtomicBool::new(false);
    let probe = || {
        if !replaced.load(Ordering::Relaxed)
            && receipt(&part).is_ok_and(|saved| saved.committed_bytes == 4)
        {
            fs::write(&part, b"xxxx")?;
            replaced.store(true, Ordering::Relaxed);
        }
        Ok(())
    };
    let completed = download_with_test_pool(
        Target::new(&url, &part, None, Some(8)).with_private_output(),
        &config(),
        &Fence::unthrottled(&probe),
    )?;
    server.join().unwrap();
    assert!(replaced.load(Ordering::Relaxed));
    assert!(completed.private_file.is_some());
    assert_eq!(fs::read(&part)?, b"abcdefgh");
    Ok(())
}

#[test]
fn encoded_http_representations_are_rejected_instead_of_silently_decompressed() -> Result<()> {
    let (url, server) = server(vec![reply(
        "200 OK",
        "Content-Length: 4\r\nContent-Encoding: gzip\r\n",
        b"fake",
    )]);
    let temp = tempfile::tempdir()?;
    assert!(
        download_part(
            &url,
            &temp.path().join("part"),
            None,
            Some(4),
            &config(),
            &Fence::never()
        )
        .is_err()
    );
    server.join().unwrap();
    Ok(())
}

#[test]
fn cancellation_is_not_retried() -> Result<()> {
    let cancelled = Arc::new(AtomicBool::new(false));
    let remote_cancelled = cancelled.clone();
    let mut response = reply("200 OK", "Content-Length: 8\r\n", b"abcdefgh");
    response.before_send = Some(Box::new(move || {
        remote_cancelled.store(true, Ordering::Release)
    }));
    let (url, server) = server(vec![response]);
    let temp = tempfile::tempdir()?;
    let mut config = config();
    config.retries = 5;
    let part = temp.path().join("part");
    let result = download_part(
        &url,
        &part,
        None,
        Some(8),
        &config,
        &Fence::unthrottled(&|| {
            if cancelled.load(Ordering::Acquire) {
                return Err(Condition::Cancelled.into());
            }
            Ok(())
        }),
    );
    assert_eq!(condition(&result.unwrap_err()), Some(Condition::Cancelled));
    assert!(!part.exists());
    server.join().unwrap();
    Ok(())
}

#[test]
fn cancelled_full_response_preserves_the_resumable_prefix() -> Result<()> {
    let cancelled = Arc::new(AtomicBool::new(false));
    let remote_cancelled = cancelled.clone();
    let mut complete = full_reply(b"newbytes", "v2");
    complete.expect = vec!["range: bytes=5-", "if-range: \"v1\""];
    complete.before_send = Some(Box::new(move || {
        remote_cancelled.store(true, Ordering::SeqCst)
    }));
    let (url, server) = server(vec![complete]);
    let (_temp, part) = resumable_part(&url, b"abcde")?;
    let previous = fs::read(sidecar(&part))?;
    let probe = || {
        if cancelled.load(Ordering::SeqCst) {
            return Err(Condition::Cancelled.with_message("lease revoked after request"));
        }
        Ok(())
    };
    let fence = &Fence::with_interval(&probe, Duration::from_secs(3600));
    let error = download_part(&url, &part, None, Some(8), &config(), fence).unwrap_err();
    server.join().unwrap();
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    assert_eq!(fs::read(&part)?, b"abcde");
    assert_eq!(fs::read(sidecar(&part))?, previous);
    Ok(())
}

const CRASH_BYTES: usize = 12 * 1024 * 1024;
#[test]
fn crash_worker() -> Result<()> {
    let Some(part) = std::env::var_os("RNAA_HTTP_CRASH_PART") else {
        return Ok(());
    };
    let url = std::env::var("RNAA_HTTP_CRASH_URL")?;
    let mut config = config();
    config.read_timeout_seconds = 10;
    config.max_transfer_seconds = 30;
    let part = Path::new(&part);
    let checkpoint = sidecar(part);
    let mut target = Target::new(&url, part, None, Some(CRASH_BYTES as u64));
    if std::env::var_os("RNAA_HTTP_CRASH_PRIVATE").is_some_and(|value| value == "1") {
        target = target.with_private_output();
    }
    let ready = || {
        let saved = match fs::read(&checkpoint) {
            Ok(bytes) => serde_json::from_slice::<Checkpoint>(&bytes)?,
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(()),
            Err(error) => return Err(error.into()),
        };
        if saved.committed_bytes > 0 {
            // The receipt becomes visible after both the file and its offset
            // are durable. Stop the worker before it can change either.
            rnaa_runtime::test_wait::announce_ready(&saved.committed_bytes.to_string())?;
            rnaa_runtime::test_wait::park_forever();
        }
        Ok(())
    };
    download_with_test_pool(target, &config, &Fence::unthrottled(&ready)).map(|_| ())
}
#[test]
fn killed_http_process_resumes_only_its_durable_prefix() -> Result<()> {
    kill_and_resume(false)
}

#[cfg(target_os = "macos")]
#[test]
fn killed_private_http_writer_resumes_from_its_snapshot() -> Result<()> {
    kill_and_resume(true)
}

fn kill_and_resume(private_fresh: bool) -> Result<()> {
    use std::{
        io::{Seek, SeekFrom},
        sync::mpsc,
    };
    let temp = tempfile::tempdir()?;
    let part = temp.path().join("part");
    let prefix = usize::try_from(CHECKPOINT_BYTES)? + 1024 * 1024;
    let (resume, proceed) = mpsc::channel();
    let (url, server) = serve("/file", move |listener| {
        let body = vec![b'q'; CRASH_BYTES];
        let (mut stream, _) = accept(&listener, 10);
        stream
            .set_write_timeout(Some(Duration::from_secs(10)))
            .unwrap();
        respond(
            &mut stream,
            "200 OK",
            &format!("Content-Length: {}\r\nETag: \"v1\"\r\n", body.len()),
        );
        // The sent prefix exceeds the byte checkpoint threshold and leaves
        // the response incomplete until the parent has killed the worker.
        if let Err(error) = stream.write_all(&body[..prefix]) {
            assert!(
                matches!(
                    error.kind(),
                    std::io::ErrorKind::BrokenPipe | std::io::ErrorKind::ConnectionReset
                ),
                "{error}"
            );
        }
        let committed = proceed.recv_timeout(Duration::from_secs(15)).unwrap();
        drop(stream);
        let (mut stream, request) = accept(&listener, 10);
        let offset = range_start(&request.to_ascii_lowercase())
            .expect("retry must resume a durable checkpoint");
        assert_eq!(
            offset, committed,
            "resume must discard every uncheckpointed byte"
        );
        respond(
            &mut stream,
            "206 Partial Content",
            &range_headers(offset, body.len() - offset, body.len()),
        );
        stream.write_all(&body[offset..]).unwrap();
    })?;
    let (mut child, offset) = spawn_ready(
        test_command("http_transfer::tests::crash_worker")?
            .env("RNAA_HTTP_CRASH_URL", &url)
            .env("RNAA_HTTP_CRASH_PART", &part)
            .env(
                "RNAA_HTTP_CRASH_PRIVATE",
                if private_fresh { "1" } else { "0" },
            )
            .stderr(std::process::Stdio::null()),
        Duration::from_secs(15),
    )?;
    child.terminate()?;
    let saved: Checkpoint = serde_json::from_slice(&fs::read(sidecar(&part))?)?;
    let committed = usize::try_from(saved.committed_bytes)?;
    assert_eq!(committed, offset.parse::<usize>()?);
    assert!((1..=prefix).contains(&committed));
    eprintln!("Killed HTTP worker at durable offset {committed}");
    // A successful resume must truncate these bytes even though they reached disk.
    let mut tail = OpenOptions::new().write(true).open(&part)?;
    tail.seek(SeekFrom::Start(saved.committed_bytes))?;
    tail.write_all(&[b'x'; 64 * 1024])?;
    tail.set_len(saved.committed_bytes + 64 * 1024)?;
    tail.sync_all()?;
    drop(tail);
    resume.send(committed)?;
    let mut config = config();
    config.read_timeout_seconds = 5;
    config.max_transfer_seconds = 20;
    download_part(
        &url,
        &part,
        None,
        Some(CRASH_BYTES as u64),
        &config,
        &Fence::never(),
    )?;
    let result = fs::read(&part)?;
    assert_eq!(result.len(), CRASH_BYTES);
    assert!(result.iter().all(|byte| *byte == b'q'));
    server.join().unwrap();
    Ok(())
}

#[test]
fn stalled_bodies_and_continuously_slow_transfers_have_finite_limits() -> Result<()> {
    use std::sync::mpsc;

    for trickle in [false, true] {
        let (finished, done) = mpsc::channel();
        let (url, server) = serve("/file", move |listener| {
            let (mut stream, _) = accept(&listener, 5);
            respond(
                &mut stream,
                "200 OK",
                "Content-Length: 1024\r\nETag: \"v1\"\r\n",
            );
            // The server must outlast the assertion's deadline even if the
            // client ignores its own configured timeout.
            if trickle {
                rnaa_runtime::test_wait::until(Duration::from_secs(4), "HTTP deadline", || {
                    !matches!(done.try_recv(), Err(mpsc::TryRecvError::Empty))
                        || stream.write_all(b"x").is_err()
                });
            } else {
                let _ = done.recv_timeout(Duration::from_secs(4));
            }
        })?;
        let temp = tempfile::tempdir()?;
        let part = temp.path().join("part");
        let mut config = config();
        config.max_transfer_seconds = 1;
        let started = Instant::now();
        assert!(download_part(&url, &part, None, Some(1024), &config, &Fence::never()).is_err());
        assert!(started.elapsed() < Duration::from_secs(3));
        let _ = finished.send(());
        server.join().unwrap();
        if trickle {
            assert!(fs::metadata(&part)?.len() > 0);
        }
    }
    Ok(())
}

mod blocks;
