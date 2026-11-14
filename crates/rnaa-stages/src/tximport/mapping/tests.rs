use super::*;
use std::{cell::Cell, fs};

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
    let calls = Cell::new(0);
    let result = read(&path, Some(std::slice::from_ref(&source)), &|| {
        let n = calls.get() + 1;
        calls.set(n);
        if n == 2 {
            fs::write(&path, original.replace("geneA", "geneB"))?;
        } else if n == 3 {
            fs::write(&path, &original)?;
        }
        Ok(())
    });
    assert!(
        format!("{:#}", result.unwrap_err()).contains("consumed bytes differ"),
        "a restored path must not authorize different mapping bytes consumed earlier"
    );
    assert!(calls.get() > 3);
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
    let calls = Cell::new(0);
    let result = read(&path, Some(std::slice::from_ref(&source)), &|| {
        calls.set(calls.get() + 1);
        if calls.get() >= 4 {
            bail!("cancelled mapping import");
        }
        Ok(())
    });
    assert!(format!("{:#}", result.unwrap_err()).contains("cancelled mapping import"));
    assert!(source.matches_file()?);
    Ok(())
}

#[test]
fn ambiguous_or_different_frozen_mapping_witnesses_cannot_authorize_import() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("mapping.tsv");
    fs::write(&path, "transcript_id\tgene_id\ntx\tgene\n")?;
    let original = ManifestArtifact::snapshot("TX2GENE", &path)?;
    assert!(
        read(&path, Some(&[original.clone(), original.clone()]), &|| Ok(
            ()
        ))
        .is_err()
    );
    let other = root.path().join("other.tsv");
    fs::write(&other, fs::read(&path)?)?;
    assert!(read(&other, Some(std::slice::from_ref(&original)), &|| Ok(())).is_err());
    assert!(original.matches_file()?);
    Ok(())
}
