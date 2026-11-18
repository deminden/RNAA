//! Analysis payload selection, read-only producers and compact request claims.
use super::*;

#[test]
fn analysis_outputs_are_selected_by_exact_sealed_path_and_keep_the_producer_read_only() -> Result<()>
{
    let root = tempfile::tempdir()?;
    let source = project(&root.path().join("source"))?;
    let consumer = project(&root.path().join("consumer"))?;
    let store = SharedStore::open(&root.path().join("shared"))?;
    let mut lease =
        JobLease::try_acquire(&source, crate::jobs::JobStage::Normalize, None, &[])?.unwrap();
    let owned = lease.database();
    owned.set_job_request(&request("multiple").digest()?)?;
    let mut generation = Generation::begin(&owned, OutputGroup::De, "normalize")?;
    let payload = generation.head().payload_path.clone();
    let mut files = Vec::new();
    let mut records = Vec::new();
    for (kind, name, contents) in [
        (ArtifactKind::DeTable, "de_one.h5", "first contrast"),
        (ArtifactKind::DeTable, "de_two.h5", "second contrast"),
        (ArtifactKind::Manifest, "scientific.json", "{\"source\":1}"),
        (ArtifactKind::Manifest, "request.json", "{\"source\":2}"),
    ] {
        let path = payload.join(name);
        fs::write(&path, contents)?;
        let witness = ManifestArtifact::snapshot(kind.as_str(), &path)?;
        records.push(ArtifactRecord {
            project_id: source.project_id().into(),
            run_accession: None,
            kind,
            path: witness.path,
            blob_id: None,
            shared_path: None,
            checksum_type: witness.checksum_type,
            checksum: witness.checksum,
            bytes: witness.bytes,
            created_at: now_rfc3339(),
        });
        files.push(path);
    }
    let private = payload.join("selected_matrix.h5");
    fs::write(&private, b"sealed private values")?;
    let mut inventory = files.clone();
    inventory.push(private.clone());
    generation.seal_request(&inventory, &request("multiple"), &[])?;
    generation.commit(&records, |_| Ok(()))?;
    lease.finish(JobOutcome::Succeeded, None)?;
    store.register_result(&source, generation.head())?;
    let claim = store.claim_result(
        OutputGroup::De,
        &request("multiple"),
        &consumer,
        Duration::ZERO,
    )?;
    let resources = resources(root.path())?;
    let result = claim.find(&consumer, &resources)?.unwrap();
    assert_eq!(result.artifacts().len(), 4);
    assert!(result.artifact(ArtifactKind::DeTable).is_err());
    assert!(
        result.manifest().is_err(),
        "ambiguous roles must never select the first output"
    );
    for (index, file) in files.iter().take(2).enumerate() {
        let target = root.path().join(format!("consumer/contrast-{index}.h5"));
        result.copy_path(file, &target)?;
        assert_eq!(fs::read(&target)?, fs::read(file)?);
    }
    for (index, file) in files.iter().skip(2).enumerate() {
        let metadata: Value = result.read_json(file)?;
        assert_eq!(metadata["source"], index + 1);
    }
    assert!(
        result.artifact_path(&private).is_err(),
        "private evidence is not a public role"
    );
    assert_eq!(result.sealed_file(&private)?.bytes, 21);
    let private_copy = root.path().join("consumer/selected_matrix.h5");
    result.copy_sealed_file(&private, &private_copy)?;
    assert_eq!(fs::read(&private_copy)?, b"sealed private values");
    assert!(
        result
            .copy_sealed_file(&private, &payload.join("forbidden.h5"))
            .is_err()
    );
    assert!(!payload.join("forbidden.h5").exists());
    let unsealed = payload.join("unsealed.h5");
    fs::write(&unsealed, b"unsealed")?;
    assert!(result.artifact_path(&unsealed).is_err());
    assert!(result.sealed_file(&unsealed).is_err());
    assert!(result.sealed_file(source.path()).is_err());
    let missing = root.path().join("consumer/missing.h5");
    assert!(result.copy_path(&unsealed, &missing).is_err());
    assert!(!missing.exists());
    let original = fs::read(&files[0])?;
    for target in [
        files[0].clone(),
        source.path().to_path_buf(),
        payload.join("new/output.h5"),
    ] {
        assert!(
            result
                .copy_path(&files[0], &target)
                .unwrap_err()
                .to_string()
                .contains("source project")
        );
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
                .copy_path(&files[0], &alias.join("new/output.h5"))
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
    fs::write(&files[0], b"wrong contrast")?;
    assert!(result.copy_path(&files[0], &preserved).is_err());
    assert_eq!(fs::read(&preserved)?, b"previous");
    drop(result);
    assert!(resources.pool().snapshot()?.reservations.is_empty());
    Ok(())
}

#[test]
fn compact_keys_outlive_nonclone_request_models_and_verify_the_whole_source_request() -> Result<()>
{
    #[derive(serde::Serialize)]
    struct Parameters<'a> {
        scientific_value: &'a str,
    }
    let root = tempfile::tempdir()?;
    let source = project(&root.path().join("source"))?;
    let consumer = project(&root.path().join("consumer"))?;
    let store = SharedStore::open(&root.path().join("shared"))?;
    let head = publish(&source, "first")?;
    store.register_result(&source, &head)?;
    let key = {
        let text = String::from("first");
        let model = StageRequest {
            schema_version: 1,
            stage: "normalize".into(),
            algorithm_version: 1,
            engines: Default::default(),
            parameters: Parameters {
                scientific_value: &text,
            },
            inputs: vec![],
            dependencies: Default::default(),
        };
        SharedResultKey::from_request(&model)?
        // Both the non-Clone typed model and its borrowed source die here, before
        // producer waiting or any decoded source/consumer resource reservation.
    };
    assert_eq!(key.stage(), "normalize");
    assert_eq!(key.digest(), request("first").digest()?);
    assert_ne!(key, SharedResultKey::from_request(&request("other"))?);
    let claim = store.claim_result_key(OutputGroup::De, &key, &consumer, Duration::ZERO)?;
    drop(key);
    let resources = resources(root.path())?;
    let result = claim.find(&consumer, &resources)?.unwrap();
    result.verify_current()?;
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
    assert!(claim.find(&consumer, &resources)?.is_none());
    assert!(resources.pool().snapshot()?.reservations.is_empty());
    let mut invalid = request("first");
    invalid.stage.clear();
    assert!(SharedResultKey::from_request(&invalid).is_err());
    invalid.stage = "x".repeat(16 * 1024 + 1);
    assert!(SharedResultKey::from_request(&invalid).is_err());
    Ok(())
}
