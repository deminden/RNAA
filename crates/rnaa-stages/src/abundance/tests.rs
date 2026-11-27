use super::*;
use anyhow::bail;
use rnaa_storage::error::{Condition, condition};
use std::{
    fs,
    io::Read,
    sync::atomic::{AtomicUsize, Ordering::Relaxed},
};

#[test]
fn stray_tsv_cannot_replace_the_native_abundance() -> Result<()> {
    let root = tempfile::tempdir()?;
    let dir = root.path();
    let tsv = dir.join("abundance.tsv");
    fs::write(&tsv, b"stale interchange table")?;
    assert_eq!(
        run_paths(dir),
        (
            dir.join("abundance.h5"),
            dir.join("rnaa_quant_manifest.json")
        )
    );
    let declaration = dir.join("rnaa_quant_import.json");
    fs::write(&declaration, b"{}")?;
    assert_eq!(run_paths(dir), (tsv, declaration));
    Ok(())
}

#[test]
fn owned_cancellation_interrupts_a_large_abundance_import() -> Result<()> {
    use rnaa_storage::{
        Database, ProjectConfig,
        jobs::{JobLease, JobOutcome, JobStage},
    };
    use std::{
        io::BufWriter,
        time::{Duration, Instant},
    };

    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let mut lease = JobLease::try_acquire(&db, JobStage::Deseq2, None, &[])?.context("DE lease")?;
    let owned = lease.database().with_job_check_session()?;
    let path = root.path().join("abundance.tsv");
    let mut writer = BufWriter::new(fs::File::create(&path)?);
    writeln!(writer, "target_id\teff_length\test_counts\ttpm")?;
    for row in 0..250_000 {
        writeln!(writer, "transcript_{row:08}\t125\t20\t7")?;
    }
    writer.flush()?;
    drop(writer);
    let input = ManifestArtifact::snapshot("ABUNDANCE:RUN1", &path)?;
    let probe = || owned.check_job_now();
    let fence = Fence::new(&probe);
    let mut rows = 0;
    let mut cancelled_at = None;
    let error = visit(&path, Some(std::slice::from_ref(&input)), &fence, |_| {
        rows += 1;
        if rows == 4096 {
            assert!(db.cancel_job(lease.attempt_id())?);
            cancelled_at = Some(Instant::now());
        }
        Ok(())
    })
    .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    assert!(
        rows <= 4096 + 256,
        "read {rows} rows after starting the import"
    );
    let elapsed = cancelled_at
        .context("import did not reach its cancellation point")?
        .elapsed();
    assert!(
        elapsed < Duration::from_millis(200),
        "cancel observed after {elapsed:?}"
    );
    lease.finish(JobOutcome::Interrupted, None)?;
    Ok(())
}

#[test]
fn verification_rejects_corruption_seen_during_hashing_even_when_source_is_restored() -> Result<()>
{
    let root = tempfile::tempdir()?;
    let path = root.path().join("input.h5");
    let original = vec![b'A'; 128 * 1024];
    fs::write(&path, &original)?;
    let input = ManifestArtifact::snapshot("ABUNDANCE", &path)?;
    let calls = AtomicUsize::new(0);
    let probe = || {
        let call = calls.fetch_add(1, Relaxed) + 1;
        // Open, then corrupt while the witness is being confirmed. Restore
        // afterwards; an end-only identity check would see the original again.
        if call == 2 {
            fs::write(&path, vec![b'B'; original.len()])?;
        }
        if call == 4 {
            fs::write(&path, &original)?;
        }
        Ok(())
    };
    let fence = &Fence::with_interval(&probe, std::time::Duration::ZERO);
    let error = rnaa_storage::manifest::with_uncached_digests(|| input.open_verified_file(fence))
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    assert_eq!(fs::read(&path)?, original);
    assert!(input.matches_file()?);
    Ok(())
}

#[test]
fn verified_descriptor_survives_later_source_loss_and_cancellation_prevents_parsing() -> Result<()>
{
    let root = tempfile::tempdir()?;
    let path = root.path().join("input");
    fs::write(&path, b"exact witnessed bytes")?;
    let input = ManifestArtifact::snapshot("ABUNDANCE", &path)?;
    assert!(
        input
            .open_verified_file(&Fence::new(&|| bail!("cancelled")))
            .is_err()
    );
    let (mut file, _) = input.open_verified_file(&Fence::never())?;
    fs::remove_file(&path)?;
    let mut bytes = Vec::new();
    file.read_to_end(&mut bytes)?;
    assert_eq!(bytes, b"exact witnessed bytes");
    Ok(())
}
