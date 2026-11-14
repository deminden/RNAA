//! Private I/O protocol fixtures. These descriptors have no scientific authority
//! and never enter a project catalog or trusted codec publication API.
use super::*;
use std::cell::Cell;

fn fixture(root: &Path) -> Result<(Association, ManifestArtifact)> {
    let payload = root
        .join(".rnaa_generations")
        .join(uuid::Uuid::new_v4().to_string())
        .join("payload");
    fs::create_dir_all(&payload)?;
    let original_path = payload.join("original.tsv");
    fs::write(&original_path, b"controlled original fixture")?;
    let original = ManifestArtifact::snapshot("COUNTS", &original_path)?;
    let candidate_path = root.join("candidate");
    fs::write(&candidate_path, b"controlled converted fixture")?;
    let candidate = ManifestArtifact::snapshot("COUNTS", &candidate_path)?;
    let operation = uuid::Uuid::new_v4().to_string();
    let derived = ManifestArtifact {
        path: payload
            .parent()
            .unwrap()
            .join("representations")
            .join(&operation)
            .join("values.h5")
            .display()
            .to_string(),
        ..candidate.clone()
    };
    let descriptor = PublishedRepresentation {
        schema_version: 1,
        operation_id: operation,
        created_at: crate::util::now_rfc3339(),
        encoder_key: "io-test-only".into(),
        source: RepresentationSourceProof {
            schema_version: 1,
            project_id: "io-test-only".into(),
            head: GenerationHead {
                generation_id: payload
                    .parent()
                    .unwrap()
                    .file_name()
                    .unwrap()
                    .to_str()
                    .unwrap()
                    .into(),
                output_group: OutputGroup::De,
                stage: "test".into(),
                subject: "test".into(),
                attempt_id: "test".into(),
                payload_path: payload,
                request_sha256: "0".repeat(64),
            },
            inventory_sha256: "0".repeat(64),
            registry_sha256: "0".repeat(64),
            seal_file: original.clone(),
            source: original.clone(),
            layout: RepresentationTextLayout::Plain,
            request_evidence: RepresentationRequestEvidence::OpaqueOriginalSeal,
            producer: original.clone(),
            producer_tool_versions: Default::default(),
        },
        conversion: ConversionReceipt {
            contract: "io-test-only".into(),
            converter_version: "test".into(),
            dependency_lock_sha256: "0".repeat(64),
            converter_build_sha256: "0".repeat(64),
            kind: ConversionKind::Counts,
            source: original,
            derived,
            rows: 1,
            columns: 1,
            annotated: false,
            semantic_sha256: "0".repeat(64),
        },
        executable: candidate.clone(),
    };
    let (directory, file) = create_owned(&descriptor)?;
    Ok((
        Association {
            descriptor,
            digest: "unused-io-only".into(),
            state: "WRITING".into(),
            directory: Some(directory),
            file: Some(file),
        },
        candidate,
    ))
}

#[test]
fn substituted_mutable_prefix_is_rejected_before_writing_to_the_new_inode() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (association, candidate) = fixture(root.path())?;
    let part = association.descriptor.directory().join("values.part");
    let saved = root.path().join("original-owned-prefix");
    let swapped = Cell::new(false);
    let result = complete(
        &association,
        &candidate,
        &association.descriptor.conversion.source,
        &|| {
            if !swapped.replace(true) {
                fs::rename(&part, &saved)?;
                fs::write(&part, b"")?;
            }
            Ok(())
        },
    );
    assert!(swapped.get());
    assert_eq!(
        fs::read(&part)?,
        b"",
        "a substituted inode received payload writes"
    );
    assert_eq!(fs::read(&saved)?, b"");
    assert!(
        format!(
            "{:#}",
            result.err().context("substituted prefix was accepted")?
        )
        .contains("opened representation prefix differs")
    );
    assert!(!Path::new(&association.descriptor.conversion.derived.path).exists());
    Ok(())
}

#[test]
fn byte_identical_replacement_during_hashing_does_not_inherit_owned_identity() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (association, candidate) = fixture(root.path())?;
    let path = association.descriptor.directory().join("values.part");
    fs::copy(&candidate.path, &path)?;
    fs::set_permissions(&path, fs::Permissions::from_mode(0o400))?;
    let saved = root.path().join("owned-complete-prefix");
    let swapped = Cell::new(false);
    let result = verify_file(&association, &path, 1, &|| {
        if !swapped.replace(true) {
            fs::rename(&path, &saved)?;
            fs::copy(&saved, &path)?;
        }
        Ok(())
    });
    assert!(swapped.get());
    assert!(
        format!(
            "{:#}",
            result
                .err()
                .context("replacement inherited old authority")?
        )
        .contains("inode changed during verification")
    );
    assert_ne!(
        FileIdentity::capture(&path, false)?,
        FileIdentity::capture(&saved, false)?
    );
    assert_eq!(fs::read(&path)?, fs::read(&saved)?);
    Ok(())
}
