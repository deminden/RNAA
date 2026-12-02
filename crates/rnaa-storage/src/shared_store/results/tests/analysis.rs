//! Analysis payload selection, read-only producers and compact request claims.
use super::*;
use crate::error::{Condition, condition};

#[test]
fn analysis_outputs_are_selected_by_exact_sealed_path_and_keep_the_producer_read_only() -> Result<()>
{
    let (root, source, consumer, store) = result_projects()?;
    let (mut lease, mut generation) = begin_result(&source, "multiple")?;
    let payload = generation.head().payload_path.clone();
    let mut files = Vec::new();
    let mut records = Vec::new();
    let large = format!(
        "{{\"source\":2,\"payload\":\"{}\"}}",
        "x".repeat(128 * 1024)
    );
    for (kind, name, contents) in [
        (ArtifactKind::DeTable, "de_one.h5", "first contrast"),
        (ArtifactKind::DeTable, "de_two.h5", "second contrast"),
        (ArtifactKind::Manifest, "scientific.json", "{\"source\":1}"),
        (ArtifactKind::Manifest, "request.json", large.as_str()),
    ] {
        let path = payload.join(name);
        records.push(write_artifact(&source, kind, &path, None, contents)?);
        files.push(path);
    }
    let private = payload.join("selected_matrix.h5");
    fs::write(&private, b"sealed private values")?;
    Publication::new(&mut generation, &request("multiple"), &[]).commit(
        &records,
        &Fence::never(),
        |_| Ok(()),
        |_, ()| Ok(()),
    )?;
    lease.finish(JobOutcome::Succeeded, None)?;
    store.register_result(&source, generation.head())?;
    let claim = claim_de(&store, &request("multiple"), &consumer, Duration::ZERO)?;
    let resources = resources(root.path())?;
    let result = find_source(&claim, &consumer, &resources)?.unwrap();
    assert_eq!(result.artifacts().len(), 4);
    assert!(result.artifact(ArtifactKind::DeTable).is_err());
    assert!(
        result.manifest(&Fence::never()).is_err(),
        "ambiguous roles must never select the first output"
    );
    for (index, file) in files.iter().take(2).enumerate() {
        let target = root.path().join(format!("consumer/contrast-{index}.h5"));
        let copied = result.copy_path(file, &target, &Fence::never())?;
        assert_eq!(copied.path, target.display().to_string());
        assert_eq!(copied.checksum, result.artifact_path(file)?.checksum);
        assert_eq!(fs::read(&target)?, fs::read(file)?);
    }
    for (index, file) in files.iter().skip(2).enumerate() {
        let target = root.path().join(format!("consumer/receipt-{index}.json"));
        let (metadata, copied) = result.copy_json::<Value>(file, &target, &Fence::never())?;
        assert_eq!(metadata["source"], index + 1);
        assert!(copied.matches_file()?);
        assert_eq!(copied.checksum, result.artifact_path(file)?.checksum);
    }
    cancelled_shared_json(
        &result,
        &files[3],
        &root.path().join("consumer/receipt-1.json"),
    )?;
    assert!(
        result.artifact_path(&private).is_err(),
        "private evidence is not a public role"
    );
    assert_eq!(result.sealed_file(&private)?.bytes, 21);
    let target = root.path().join("consumer/selected_matrix.h5");
    assert!(
        result
            .copy_path(&private, &target, &Fence::never())
            .is_err()
    );
    assert!(!target.exists());
    fs::write(&target, b"previous")?;
    let directory = target.parent().unwrap();
    let before = fs::read_dir(directory)?.count();
    let size = result.artifact_path(&files[0])?.bytes;
    let cancel_staged = || -> Result<()> {
        for entry in fs::read_dir(directory)? {
            let entry = entry?;
            if entry.file_name().to_string_lossy().starts_with(".tmp")
                && entry.metadata()?.len() == size
            {
                return Err(Condition::Cancelled.into());
            }
        }
        Ok(())
    };
    let fence = Fence::with_interval(&cancel_staged, Duration::from_secs(3600));
    let error = result.copy_path(&files[0], &target, &fence).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    assert_eq!(fs::read(&target)?, b"previous");
    assert_eq!(fs::read_dir(directory)?.count(), before);
    let unsealed = payload.join("unsealed.h5");
    fs::write(&unsealed, b"unsealed")?;
    assert!(result.artifact_path(&unsealed).is_err());
    assert!(result.sealed_file(&unsealed).is_err());
    assert!(result.sealed_file(source.path()).is_err());
    let missing = root.path().join("consumer/missing.h5");
    assert!(
        result
            .copy_path(&unsealed, &missing, &Fence::never())
            .is_err()
    );
    assert!(!missing.exists());
    let original = fs::read(&files[0])?;
    for target in [
        files[0].clone(),
        source.path().to_path_buf(),
        payload.join("new/output.h5"),
    ] {
        let error = result
            .copy_path(&files[0], &target, &Fence::never())
            .unwrap_err();
        assert_eq!(condition(&error), Some(Condition::InvalidInput));
    }
    assert_eq!(fs::read(&files[0])?, original);
    assert!(
        !payload.join("new").exists(),
        "refusal must precede directory creation"
    );
    #[cfg(unix)]
    {
        let alias = root.path().join("source-alias");
        std::os::unix::fs::symlink(source.path().parent().unwrap(), &alias)?;
        assert!(
            result
                .copy_path(&files[0], &alias.join("new/output.h5"), &Fence::never())
                .is_err()
        );
        assert!(!source.path().parent().unwrap().join("new").exists());
        use std::os::unix::fs::MetadataExt;
        assert_ne!(
            fs::metadata(&files[0])?.ino(),
            fs::metadata(root.path().join("consumer/contrast-0.h5"))?.ino()
        );
    }
    let preserved = root.path().join("consumer/preserved.h5");
    fs::write(&preserved, b"previous")?;
    crate::generations::make_payload_writable(&files[0])?;
    fs::write(&files[0], b"wrong contrast")?;
    assert!(
        result
            .copy_path(&files[0], &preserved, &Fence::never())
            .is_err()
    );
    assert_eq!(fs::read(&preserved)?, b"previous");
    drop(result);
    assert!(resources.pool().snapshot()?.reservations.is_empty());
    Ok(())
}

fn cancelled_shared_json(result: &SharedResult, path: &Path, target: &Path) -> Result<()> {
    use std::sync::atomic::{AtomicBool, Ordering::Relaxed};
    static STARTED: AtomicBool = AtomicBool::new(false);
    #[derive(serde::Deserialize)]
    struct Metadata {
        #[serde(rename = "source", deserialize_with = "started")]
        _source: u64,
    }
    fn started<'de, D: serde::Deserializer<'de>>(value: D) -> std::result::Result<u64, D::Error> {
        let value = serde::Deserialize::deserialize(value)?;
        STARTED.store(true, Relaxed);
        Ok(value)
    }
    let probe = || {
        if STARTED.load(Relaxed) {
            return Err(Condition::Cancelled.into());
        }
        Ok(())
    };
    let before = fs::read(target)?;
    let fence = Fence::unthrottled(&probe);
    for copy in [false, true] {
        STARTED.store(false, Relaxed);
        let decoded = if copy {
            result
                .copy_json::<Metadata>(path, target, &fence)
                .map(|(value, _)| value)
        } else {
            result.read_json::<Metadata>(path, &fence)
        };
        let error = decoded
            .err()
            .context("expected cancellation after parsing the first field")?;
        assert_eq!(condition(&error), Some(Condition::Cancelled));
        assert_eq!(fs::read(target)?, before);
    }
    Ok(())
}

#[test]
fn compact_keys_outlive_nonclone_request_models_and_verify_the_whole_source_request() -> Result<()>
{
    #[derive(serde::Serialize)]
    struct Parameters<'a> {
        scientific_value: &'a str,
    }
    let (root, source, consumer, store, head) = published_pair()?;
    let key = {
        let text = String::from("first");
        let model = StageRequest::new(
            "normalize",
            1,
            Parameters {
                scientific_value: &text,
            },
        );
        SharedResultKey::from_request(&model)?
        // Both the non-Clone typed model and its borrowed source die here, before
        // producer waiting or any decoded source/consumer resource reservation.
    };
    assert_eq!(key.stage(), "normalize");
    assert_eq!(key.digest(), request("first").digest()?);
    assert_ne!(key, SharedResultKey::from_request(&request("other"))?);
    let claim = store.claim_result_key(
        OutputGroup::De,
        &key,
        &consumer,
        Duration::ZERO,
        &Fence::never(),
        None,
    )?;
    drop(key);
    let resources = resources(root.path())?;
    let result = find_source(&claim, &consumer, &resources)?.unwrap();
    result.verify_current(&Fence::never())?;
    drop(result);
    // A matching stage/index row is insufficient: its full scientific body must
    // still authenticate against the captured key and committed generation.
    let conn = Connection::open(source.path())?;
    conn.execute(
        "UPDATE scientific_requests SET request_json=?1 WHERE request_sha256=?2",
        params![
            serde_json::to_string(&request("other"))?,
            head.request_sha256
        ],
    )?;
    assert!(find_source(&claim, &consumer, &resources)?.is_none());
    assert!(resources.pool().snapshot()?.reservations.is_empty());
    let mut invalid = request("first");
    invalid.stage.clear();
    assert!(SharedResultKey::from_request(&invalid).is_err());
    invalid.stage = "x".repeat(16 * 1024 + 1);
    assert!(SharedResultKey::from_request(&invalid).is_err());
    Ok(())
}
