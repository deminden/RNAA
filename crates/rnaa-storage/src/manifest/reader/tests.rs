use super::*;
use crate::error::condition;
use crate::test_support::write_witness;
use std::{
    io::Write,
    sync::atomic::{AtomicBool, Ordering::Relaxed},
    time::Duration,
};

#[test]
fn capture_confirms_bytes_when_a_rewrite_could_share_the_original_timestamp() -> Result<()> {
    super::super::with_uncached_digests(|| {
        let root = tempfile::tempdir()?;
        let path = root.path().join("input");
        fs::write(&path, b"original")?;
        let fence = Fence::never();
        let mut reader = VerifiedArtifactReader::capture_checked("TEST", &path, None, &fence)?;
        io::copy(&mut reader, &mut io::sink())?;
        fs::write(&path, b"replaced")?;
        // Simulate a filesystem whose change tick cannot distinguish the rewrite.
        reader.observed = fs::metadata(&path)?;
        reader.read_started = digest_cache::DigestStart::at(std::time::UNIX_EPOCH);
        let error = reader.finish_witness().unwrap_err();
        assert_eq!(condition(&error), Some(Condition::InputChanged));
        assert!(error.to_string().contains("digest confirmation"));
        Ok(())
    })
}

#[test]
fn parsed_capture_rejects_changes_after_the_first_byte() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("input");
    fs::write(&path, b"original contents")?;
    let fence = &Fence::never();
    let (witness, parsed) =
        ManifestArtifact::snapshot_parsed_checked("TEST", &path, None, fence, |input| {
            let mut text = String::new();
            input.read_to_string(&mut text)?;
            Ok(text)
        })?;
    assert_eq!(parsed, "original contents");
    assert_eq!(witness.checksum, crate::util::sha256_hex(parsed.as_bytes()));

    let error = ManifestArtifact::snapshot_parsed_checked("TEST", &path, None, fence, |input| {
        input.read_exact(&mut [0])?;
        fs::write(&path, b"replaced contents")?;
        File::open(&path)?.set_modified(std::time::UNIX_EPOCH)?;
        io::copy(input, &mut io::sink())?;
        Ok(())
    })
    .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    Ok(())
}

#[cfg(unix)]
#[test]
fn prefix_uses_cached_digest_and_checks_unread_bytes_on_a_cache_miss() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("input");
    let source = write_witness("TEST", &path, vec![b'a'; 512 * 1024])?;
    let identity = digest_cache::FileIdentity::of(&fs::metadata(&path)?).unwrap();
    digest_cache::remember(
        &path,
        digest_cache::Algorithm::Sha256,
        identity,
        &source.checksum,
    );
    let polls = std::sync::atomic::AtomicUsize::new(0);
    let probe = || {
        polls.fetch_add(1, Relaxed);
        Ok(())
    };
    let fence = Fence::unthrottled(&probe);
    let mut reader = source.reader_checked(&fence)?;
    let mut first = [0];
    reader.read_exact(&mut first)?;
    assert_eq!(first, [b'a']);
    polls.store(0, Relaxed);
    assert_eq!(reader.finish_prefix()?, source);
    assert_eq!(polls.load(Relaxed), 1);

    super::super::with_uncached_digests(|| {
        let mut reader = source.reader_checked(&fence)?;
        reader.read_exact(&mut first)?;
        let mut file = fs::OpenOptions::new().write(true).open(&path)?;
        use std::io::{Seek, SeekFrom};
        file.seek(SeekFrom::End(-1))?;
        file.write_all(b"b")?;
        assert_eq!(
            condition(&reader.finish_prefix().unwrap_err()),
            Some(Condition::InputChanged)
        );
        Ok(())
    })
}
#[test]
fn consumed_source_growth_truncation_and_partial_reads_are_rejected() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("source");
    let fence = Fence::never();
    for change in ["grow", "truncate", "partial", "remove"] {
        let source = write_witness("TEST", &path, b"original bytes")?;
        let mut input = source.reader_checked(&fence)?;
        match change {
            "grow" => {
                fs::OpenOptions::new()
                    .append(true)
                    .open(&path)?
                    .write_all(b"extra")?;
            }
            "truncate" => fs::write(&path, b"short")?,
            _ => {}
        }
        let mut data = Vec::new();
        let read = if change == "partial" {
            input.read(&mut [0; 1]).map(|_| ())
        } else {
            input.read_to_end(&mut data).map(|_| ())
        };
        let error = if change == "grow" {
            read.expect_err("the reader must reject growth before finishing")
                .into()
        } else {
            read?;
            if change == "remove" {
                fs::remove_file(&path)?;
                let error = source
                    .reader_checked(&Fence::never())
                    .err()
                    .context("missing witnessed file opened")?;
                assert_eq!(condition(&error), Some(Condition::InputChanged));
            }
            input.finish().unwrap_err()
        };
        assert_eq!(condition(&error), Some(Condition::InputChanged), "{change}");
    }
    Ok(())
}
#[test]
fn parser_cancellation_and_temporary_changes_cannot_publish_wrong_data() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("source");
    let source = write_witness("TEST", &path, b"original bytes")?;
    let never = Fence::never();
    let mut input = source.reader_checked(&never)?;
    fs::write(&path, b"modified bytes")?;
    let mut data = Vec::new();
    input.read_to_end(&mut data)?;
    fs::write(&path, b"original bytes")?;
    assert_eq!(
        condition(&input.finish().unwrap_err()),
        Some(Condition::InputChanged)
    );
    let cancel = AtomicBool::new(false);
    let probe = || {
        if cancel.load(Relaxed) {
            return Err(Condition::Cancelled.into());
        }
        Ok(())
    };
    let fence = Fence::with_interval(&probe, Duration::ZERO);
    let input = source.reader_checked(&fence)?;
    let mut csv = csv::Reader::from_reader(input);
    cancel.store(true, Relaxed);
    let error = csv
        .records()
        .next()
        .context("expected a read error")?
        .unwrap_err();
    let error = anyhow::Error::new(error).context("parse witnessed table");
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    Ok(())
}
#[test]
fn unchanged_parsed_bytes_finish_successfully() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("source");
    let source = write_witness("TEST", &path, b"id\tvalue\na\t1\n")?;
    let fence = Fence::never();
    let mut csv = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(source.reader_checked(&fence)?);
    assert_eq!(csv.records().count(), 1);
    csv.into_inner().finish()?;
    let json = source.read_json_checked::<serde_json::Value>(&fence)?;
    assert!(json.is_none());
    Ok(())
}

#[cfg(unix)]
#[test]
fn remembered_digest_is_bound_to_the_reader_identity() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("source");
    let original = b"original bytes";
    let source = write_witness("TEST", &path, original)?;
    let metadata = fs::metadata(&path)?;
    let settled = std::time::SystemTime::now() + Duration::from_secs(3);
    let identity =
        digest_cache::reusable_identity(&path, &metadata, digest_cache::DigestStart::at(settled))
            .unwrap();
    digest_cache::remember(
        &path,
        digest_cache::Algorithm::Sha256,
        identity,
        &source.checksum,
    );

    let fence = Fence::never();
    let mut cached = source.reader_checked(&fence)?;
    assert!(cached.hash.is_none());
    let mut bytes = Vec::new();
    cached.read_to_end(&mut bytes)?;
    assert_eq!(bytes, original);
    cached.finish()?;

    super::super::with_uncached_digests(|| -> Result<()> {
        let mut fresh = source.reader_checked(&fence)?;
        assert!(fresh.hash.is_some());
        fresh.read_to_end(&mut Vec::new())?;
        fresh.finish()
    })?;

    let mut cached = source.reader_checked(&fence)?;
    assert!(cached.hash.is_none());
    fs::write(&path, b"modified bytes")?;
    File::open(&path)?.set_modified(settled)?;
    cached.read_to_end(&mut Vec::new())?;
    let error = cached.finish().unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    assert!(source.reader_checked(&fence)?.hash.is_some());
    Ok(())
}
