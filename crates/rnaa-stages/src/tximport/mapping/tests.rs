use super::*;
use rnaa_storage::error::condition;
use std::{
    fs,
    sync::atomic::{AtomicUsize, Ordering::Relaxed},
    time::Duration,
};

#[test]
fn consumed_mapping_rewrite_is_rejected_even_after_original_bytes_are_restored() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("mapping.tsv");
    let mut original = String::from("transcript_id\tgene_id\n");
    for index in 0..10_000 {
        original.push_str(&format!("tx{index}\tgeneA\n"));
    }
    fs::write(&path, &original)?;
    let source = ManifestArtifact::snapshot("TX2GENE", &path)?;
    let calls = AtomicUsize::new(0);
    let probe = || {
        let n = calls.fetch_add(1, Relaxed) + 1;
        if n == 2 {
            fs::write(&path, original.replace("geneA", "geneB"))?;
        } else if n == 3 {
            fs::write(&path, &original)?;
        }
        Ok(())
    };
    let fence = Fence::with_interval(&probe, Duration::ZERO);
    let result = read(&path, Some(std::slice::from_ref(&source)), &fence);
    assert_eq!(
        condition(&result.unwrap_err()),
        Some(Condition::InputChanged),
        "a restored path must not authorize different mapping bytes consumed earlier"
    );
    assert_eq!(fs::read_to_string(&path)?, original);
    assert!(source.matches_file()?);
    Ok(())
}

#[test]
fn cancellation_interrupts_a_single_large_quoted_mapping_record() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("mapping.tsv");
    fs::write(
        &path,
        format!(
            "transcript_id\tgene_id\n\"{}\"\tgene\n",
            "x".repeat(256 * 1024)
        ),
    )?;
    let source = ManifestArtifact::snapshot("TX2GENE", &path)?;
    let calls = AtomicUsize::new(0);
    let probe = || {
        if calls.fetch_add(1, Relaxed) >= 3 {
            return Err(Condition::Cancelled.into());
        }
        Ok(())
    };
    let fence = Fence::with_interval(&probe, Duration::ZERO);
    let result = read(&path, Some(std::slice::from_ref(&source)), &fence);
    assert_eq!(condition(&result.unwrap_err()), Some(Condition::Cancelled));
    assert!(source.matches_file()?);
    Ok(())
}

#[test]
fn ambiguous_or_different_frozen_mapping_witnesses_cannot_authorize_import() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("mapping.tsv");
    fs::write(&path, "transcript_id\tgene_id\ntx\tgene\n")?;
    let original = ManifestArtifact::snapshot("TX2GENE", &path)?;
    let error = read(
        &path,
        Some(&[original.clone(), original.clone()]),
        &Fence::never(),
    )
    .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InvalidInput));
    let other = root.path().join("other.tsv");
    fs::write(&other, fs::read(&path)?)?;
    let error = read(
        &other,
        Some(std::slice::from_ref(&original)),
        &Fence::never(),
    )
    .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    assert!(original.matches_file()?);
    Ok(())
}

#[test]
fn malformed_mapping_content_is_invalid_input() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("mapping.tsv");
    for contents in [
        "transcript_id\n",
        "transcript_id\tgene_id\n",
        "transcript_id\tgene_id\ntx\n",
        "transcript_id\tgene_id\ntx\t\n",
        "transcript_id\tgene_id\ntx\tgeneA\ntx\tgeneB\n",
    ] {
        fs::write(&path, contents)?;
        let error = read(&path, None, &Fence::never()).unwrap_err();
        assert_eq!(
            condition(&error),
            Some(Condition::InvalidInput),
            "{error:#}"
        );
    }
    Ok(())
}
