//! Frozen source observations retain bounded allowances through consumer commit.
use super::*;
use rnaa_ingest::extract::ExtractionSource;
use std::path::Path;

fn extract_configured(f: &mut Fixture) -> Result<GenerationHead> {
    f.config.extract.executable = f.options.executable.display().to_string();
    f.config.save(&f.paths.config_path)?;
    f.db.set_project_config(&f.config)?;
    f.extract()
}

#[test]
fn source_observation_releases_scan_memory_and_readmits_it_until_the_catalog_fence() -> Result<()> {
    let mut f = Fixture::new(PAIRED, LibraryLayout::Paired)?;
    let head = extract_configured(&mut f)?;
    let pool =
        rnaa_storage::resources::ResourcePool::open(Path::new(&f.config.resources.pool_root))?;
    let plan =
        f.db.extraction_metadata_plan("RUN1", None)?
            .with_additional_metadata(64 * 1024)?
            .with_config_file(&f.paths.config_path)?;
    let source = ExtractionSource::capture(&f.db, &f.run, &f.config)?.context("source")?;
    assert_eq!(source.outputs().len(), 2);
    let resident = pool.snapshot()?;
    assert_eq!(resident.cpu_threads, 0);
    assert!(resident.memory_bytes > 0 && resident.memory_bytes < plan.memory_bytes);
    let validation = source.verify_current(&f.db, &f.run, &f.config, None, &Fence::never())?;
    let recheck = pool.snapshot()?;
    assert_eq!(recheck.cpu_threads, 1);
    assert_eq!(recheck.memory_bytes, plan.memory_bytes);
    f.db.atomic(|db| validation.verify_catalog(db, &f.run, &f.config))?;

    // A different configured executable invalidates the same frozen observation,
    // even if its bytes would have been identical at a different path.
    let mut changed = f.config.clone();
    changed.extract.executable.push_str("-different");
    f.db.set_project_config(&changed)?;
    assert!(
        f.db.atomic(|db| validation.verify_catalog(db, &f.run, &f.config))
            .is_err()
    );
    f.db.set_project_config(&f.config)?;
    drop(validation);
    assert_eq!(pool.snapshot()?.memory_bytes, resident.memory_bytes);
    let mut bytes = fs::read(&f.options.executable)?;
    bytes.extend_from_slice(b"\n# replaced tool\n");
    fs::write(&f.options.executable, bytes)?;
    assert!(
        source
            .verify_current(&f.db, &f.run, &f.config, None, &Fence::never())
            .is_err()
    );
    assert_eq!(f.head()?.as_ref(), Some(&head));
    assert!(f.db.verify_generation_head(&head)?);
    drop(source);
    assert!(pool.snapshot()?.reservations.is_empty());
    Ok(())
}

#[test]
fn expanded_registry_is_refused_with_the_original_inspection_budget() -> Result<()> {
    let mut f = Fixture::new(SINGLE, LibraryLayout::Single)?;
    extract_configured(&mut f)?;
    let source = ExtractionSource::capture(&f.db, &f.run, &f.config)?.context("source")?;
    let mut extra = record(&f.db, ArtifactKind::FastqSingle, &f.archive);
    extra.path = f.paths.root.join("unexpected.fastq").display().to_string();
    extra.checksum = "x".repeat(2 * 1024 * 1024);
    f.db.record_artifact(&extra)?;
    let error = match source.verify_current(&f.db, &f.run, &f.config, None, &Fence::never()) {
        Ok(_) => bail!("growing registry escaped its frozen inspection budget"),
        Err(error) => error,
    };
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    Ok(())
}

#[test]
fn retargeting_the_configured_symlink_does_not_keep_the_previous_tool_current() -> Result<()> {
    use std::os::unix::fs::symlink;
    let mut f = Fixture::new(SINGLE, LibraryLayout::Single)?;
    let original = f.options.executable.clone();
    let alias = f.paths.root.join("configured-xsra");
    symlink(&original, &alias)?;
    f.options.executable.clone_from(&alias);
    let head = extract_configured(&mut f)?;
    let source = ExtractionSource::capture(&f.db, &f.run, &f.config)?.context("source")?;
    let replacement = f.paths.root.join("replacement-xsra");
    let mut bytes = fs::read(&original)?;
    bytes.extend_from_slice(b"\n# different executable bytes\n");
    fs::write(&replacement, bytes)?;
    fs::remove_file(&alias)?;
    symlink(&replacement, &alias)?;
    let error = source
        .verify_current(&f.db, &f.run, &f.config, None, &Fence::never())
        .err()
        .context("retargeted tool was accepted")?;
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    fs::remove_file(&alias)?;
    symlink(&original, &alias)?;
    let validation = source.verify_current(&f.db, &f.run, &f.config, None, &Fence::never())?;
    f.db.atomic(|db| validation.verify_catalog(db, &f.run, &f.config))?;
    assert_eq!(f.head()?.as_ref(), Some(&head));
    Ok(())
}

#[test]
fn consumer_source_recheck_accepts_combined_capacity_and_rejects_foreign_allowances() -> Result<()>
{
    use rnaa_storage::resources::{ExecutionResources, ReservationOwner};
    let mut f = Fixture::new(SINGLE, LibraryLayout::Single)?;
    extract_configured(&mut f)?;
    let source = ExtractionSource::capture(&f.db, &f.run, &f.config)?.context("source")?;
    let pool =
        rnaa_storage::resources::ResourcePool::open(Path::new(&f.config.resources.pool_root))?;
    let resident = pool.snapshot()?.memory_bytes;
    let request = source.verification_request();
    assert_eq!(request.cpu_threads, 1);
    assert!(request.memory_bytes > 0);
    for case in ["cpu", "memory", "pool", "project", "run", "combined"] {
        let mut config = f.config.resources.clone();
        let mut owner = ReservationOwner::new(
            fs::canonicalize(&f.paths.root)?,
            "quant.publication",
            "current-consumer-attempt",
            Some("RUN1"),
        );
        let mut admitted = request.clone();
        match case {
            "cpu" => admitted.cpu_threads = 0,
            "memory" => admitted.memory_bytes -= 1,
            "pool" => config.pool_root = f.paths.root.join("foreign-pool").display().to_string(),
            "project" => owner.project_root = f.paths.root.join("other-project"),
            "run" => owner.run_accession = Some("OTHER".into()),
            "combined" => admitted.memory_bytes += 2 * 1024 * 1024,
            _ => unreachable!(),
        }
        let resources = ExecutionResources::open(&config, owner)?;
        let guard = resources.reserve("final", admitted, &rnaa_storage::Fence::never())?;
        let validation = source.verify_current(
            &f.db,
            &f.run,
            &f.config,
            Some(guard.into()),
            &Fence::never(),
        );
        if case == "combined" {
            let validation = validation?;
            assert_eq!(pool.snapshot()?.cpu_threads, 1);
            assert_eq!(
                pool.snapshot()?.memory_bytes,
                resident + request.memory_bytes + 2 * 1024 * 1024
            );
            f.db.atomic(|db| validation.verify_catalog(db, &f.run, &f.config))?;
            drop(validation);
        } else {
            let error = match validation {
                Ok(_) => bail!("foreign or inadequate {case} allowance accepted"),
                Err(error) => error,
            };
            let expected = match case {
                "cpu" | "memory" => Condition::ResourceRefused,
                _ => Condition::InvalidInput,
            };
            assert_eq!(condition(&error), Some(expected), "{case}: {error:#}");
        }
        assert_eq!(pool.snapshot()?.memory_bytes, resident);
        assert_eq!(pool.snapshot()?.cpu_threads, 0);
    }
    drop(source);
    assert!(pool.snapshot()?.reservations.is_empty());
    Ok(())
}
