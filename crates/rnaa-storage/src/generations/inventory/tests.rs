use super::*;

#[cfg(unix)]
#[test]
fn seal_protects_private_files_and_refuses_writable_aliases() -> Result<()> {
    let workspace = tempfile::tempdir()?;
    let root = workspace.path().join("payload");
    fs::create_dir(&root)?;
    let anchor = PayloadDirectory::open(&root)?;
    let source = workspace.path().join("outside");
    let output = root.join("output");
    fs::write(&source, b"original")?;
    let writable = fs::metadata(&source)?.permissions();
    fs::hard_link(&source, &output)?;
    assert!(
        collect_payload(
            &root,
            InventoryMode::Seal {
                directory: &anchor,
                defer_digests: false
            },
            None,
            &[],
            &Fence::never()
        )
        .is_err()
    );
    assert!(!fs::metadata(&source)?.permissions().readonly());
    fs::remove_file(&output)?;
    fs::write(&output, b"original")?;

    let sealed = collect_payload(
        &root,
        InventoryMode::Seal {
            directory: &anchor,
            defer_digests: false,
        },
        None,
        &[],
        &Fence::never(),
    )?;
    assert!(fs::metadata(&output)?.permissions().readonly());
    let verify = || {
        verify_payload(
            &root,
            PayloadCheck::Sealed(&anchor, &[]),
            None,
            &sealed,
            &Fence::never(),
        )
    };
    verify()?;
    let extra = root.join("unexpected");
    fs::write(&extra, b"outside the seal")?;
    assert_eq!(
        crate::error::condition(&verify().unwrap_err()),
        Some(Condition::InputChanged)
    );
    fs::remove_file(extra)?;
    let readonly = fs::metadata(&output)?.permissions();
    fs::set_permissions(&output, writable)?;
    assert!(verify().is_err());
    fs::write(&output, b"replaced")?;
    fs::set_permissions(&output, readonly)?;
    assert_eq!(
        crate::error::condition(&verify().unwrap_err()),
        Some(Condition::InputChanged)
    );
    fs::remove_file(&output)?;
    assert_eq!(
        crate::error::condition(&verify().unwrap_err()),
        Some(Condition::InputChanged)
    );
    assert_eq!(fs::read(&source)?, b"original");
    Ok(())
}

#[cfg(unix)]
#[test]
fn permission_changes_cannot_follow_an_aliased_directory() -> Result<()> {
    let workspace = tempfile::tempdir()?;
    let root = workspace.path().join("payload");
    fs::create_dir(&root)?;
    let outside = workspace.path().join("outside");
    fs::create_dir(&outside)?;
    let file = outside.join("file");
    fs::write(&file, b"keep")?;
    let anchor = PayloadDirectory::open(&root)?;
    let through = root.join("nested");
    std::os::unix::fs::symlink(&outside, &through)?;
    assert!(
        anchor
            .protect_file(&root, &through.join("file"), &Fence::never())
            .is_err()
    );
    assert!(!fs::metadata(&file)?.permissions().readonly());
    fs::rename(&root, workspace.path().join("displaced"))?;
    fs::create_dir(&root)?;
    assert!(anchor.verify(&root).is_err());
    assert!(!fs::metadata(&file)?.permissions().readonly());
    Ok(())
}

#[test]
fn expected_digests_verify_bytes_and_keep_complete_coverage() -> Result<()> {
    use crate::error::condition;

    let directory = tempfile::tempdir()?;
    let path = directory.path().join("expected");
    std::fs::write(&path, b"known")?;
    std::fs::write(directory.path().join("metadata"), b"other")?;
    let expected = [ManifestArtifact::snapshot("KNOWN", &path)?];
    let inventory = collect_payload(
        directory.path(),
        InventoryMode::Inspect,
        None,
        &expected,
        &Fence::never(),
    )?;
    assert_eq!(inventory.len(), 2);
    assert_eq!(inventory[0].checksum, expected[0].checksum);
    assert_eq!(inventory[0].kind, "GENERATION_FILE");

    std::fs::write(&path, b"wrong")?;
    assert_eq!(
        collect_payload(
            directory.path(),
            InventoryMode::Plan,
            None,
            &expected,
            &Fence::never(),
        )?,
        inventory
    );
    let verify = |files: &[ManifestArtifact]| {
        collect_payload(
            directory.path(),
            InventoryMode::Inspect,
            None,
            files,
            &Fence::never(),
        )
    };
    let error = verify(&expected).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    let disagreeing = ManifestArtifact::snapshot("KNOWN", &path)?;
    let error = verify(&[expected[0].clone(), disagreeing]).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    std::fs::write(&path, b"larger")?;
    assert!(
        collect_payload(
            directory.path(),
            InventoryMode::Plan,
            None,
            &expected,
            &Fence::never(),
        )
        .is_err()
    );
    std::fs::remove_file(path)?;
    let error = verify(&expected).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    Ok(())
}
