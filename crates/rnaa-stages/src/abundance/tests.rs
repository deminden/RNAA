use super::*;
use std::{cell::Cell, fs, io::Read};

#[test]
fn private_copy_rejects_consumed_corruption_even_when_source_is_restored() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("input.h5");
    let original = vec![b'A'; 128 * 1024];
    fs::write(&path, &original)?;
    let input = ManifestArtifact::snapshot("ABUNDANCE", &path)?;
    let calls = Cell::new(0);
    let error = freeze(&input, &|| {
        let call = calls.get() + 1;
        calls.set(call);
        // Open, then consume corrupted bytes. Restore before the second block;
        // an end-only file hash would see the original scientific source again.
        if call == 2 {
            fs::write(&path, vec![b'B'; original.len()])?;
        }
        if call == 4 {
            fs::write(&path, &original)?;
        }
        Ok(())
    })
    .unwrap_err();
    assert!(format!("{error:#}").contains("consumed bytes differ"));
    assert_eq!(fs::read(&path)?, original);
    assert!(input.matches_file()?);
    Ok(())
}

#[test]
fn frozen_bytes_survive_later_source_loss_and_cancellation_prevents_parsing() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("input");
    fs::write(&path, b"exact witnessed bytes")?;
    let input = ManifestArtifact::snapshot("ABUNDANCE", &path)?;
    assert!(freeze(&input, &|| bail!("cancelled")).is_err());
    let mut file = freeze(&input, &|| Ok(()))?;
    fs::remove_file(&path)?;
    let mut bytes = Vec::new();
    file.read_to_end(&mut bytes)?;
    assert_eq!(bytes, b"exact witnessed bytes");
    Ok(())
}
