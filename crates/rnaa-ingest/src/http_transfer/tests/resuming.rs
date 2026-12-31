//! Going on with a part of a file, if it is surely of the same file.
use super::*;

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
