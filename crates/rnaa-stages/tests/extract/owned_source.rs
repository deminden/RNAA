//! Frozen source observations retain bounded allowances through consumer commit.
use super::*;
use rnaa_stages::extract::ExtractionSource;
use std::path::Path;

#[test]
fn source_observation_releases_scan_memory_and_readmits_it_until_the_catalog_fence() -> Result<()> {
    let mut f = Fixture::new(PAIRED, LibraryLayout::Paired)?;
    f.config.extract.executable = f.options.executable.display().to_string();
    f.config.save(&f.paths.config_path)?;
    f.db.set_project_config(&f.config)?;
    let head = f.extract()?;
    let pool = rnaa_core::resources::ResourcePool::open(Path::new(&f.config.resources.pool_root))?;
    let plan =
        f.db.run_generation_metadata_plan("RUN1")?
            .with_additional_metadata(64 * 1024)?
            .with_config_file(&f.paths.config_path)?;
    let source = ExtractionSource::capture(&f.db, &f.run, &f.config)?.context("source")?;
    assert_eq!(source.outputs().len(), 2);
    let resident = pool.snapshot()?;
    assert_eq!(resident.cpu_threads, 0);
    assert!(resident.memory_bytes > 0 && resident.memory_bytes < plan.memory_bytes);
    let validation = source.verify_current(&f.db, &f.run, &f.config)?;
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
    assert!(source.verify_current(&f.db, &f.run, &f.config).is_err());
    assert_eq!(
        f.db.generation_head(OutputGroup::Extract, "RUN1")?.as_ref(),
        Some(&head)
    );
    assert!(f.db.verify_generation_head(&head)?);
    drop(source);
    assert!(pool.snapshot()?.reservations.is_empty());
    Ok(())
}

#[test]
fn expanded_registry_is_refused_with_the_original_inspection_budget() -> Result<()> {
    let mut f = Fixture::new(SINGLE, LibraryLayout::Single)?;
    f.config.extract.executable = f.options.executable.display().to_string();
    f.config.save(&f.paths.config_path)?;
    f.db.set_project_config(&f.config)?;
    f.extract()?;
    let source = ExtractionSource::capture(&f.db, &f.run, &f.config)?.context("source")?;
    let mut extra = record(&f.db, ArtifactKind::FastqSingle, &f.archive);
    extra.path = f.paths.root.join("unexpected.fastq").display().to_string();
    extra.checksum = "x".repeat(2 * 1024 * 1024);
    f.db.record_artifact(&extra)?;
    let error = match source.verify_current(&f.db, &f.run, &f.config) {
        Ok(_) => bail!("growing registry escaped its frozen inspection budget"),
        Err(error) => error,
    };
    assert!(
        format!("{error:#}").contains("admitted inspection"),
        "{error:#}"
    );
    Ok(())
}

#[test]
fn retargeting_the_configured_symlink_does_not_keep_the_previous_tool_current() -> Result<()> {
    use std::os::unix::fs::symlink;
    let mut f = Fixture::new(SINGLE, LibraryLayout::Single)?;
    let original = f.options.executable.clone();
    let alias = f.paths.root.join("configured-xsra");
    symlink(&original, &alias)?;
    f.options.executable = alias.clone();
    f.config.extract.executable = alias.display().to_string();
    f.config.save(&f.paths.config_path)?;
    f.db.set_project_config(&f.config)?;
    let head = f.extract()?;
    let source = ExtractionSource::capture(&f.db, &f.run, &f.config)?.context("source")?;
    let replacement = f.paths.root.join("replacement-xsra");
    let mut bytes = fs::read(&original)?;
    bytes.extend_from_slice(b"\n# different executable bytes\n");
    fs::write(&replacement, bytes)?;
    fs::remove_file(&alias)?;
    symlink(&replacement, &alias)?;
    assert!(source.verify_current(&f.db, &f.run, &f.config).is_err());
    fs::remove_file(&alias)?;
    symlink(&original, &alias)?;
    let validation = source.verify_current(&f.db, &f.run, &f.config)?;
    f.db.atomic(|db| validation.verify_catalog(db, &f.run, &f.config))?;
    assert_eq!(
        f.db.generation_head(OutputGroup::Extract, "RUN1")?.as_ref(),
        Some(&head)
    );
    Ok(())
}

#[test]
fn consumer_source_recheck_accepts_combined_capacity_and_rejects_foreign_allowances() -> Result<()>
{
    use rnaa_core::resources::{ExecutionResources, ReservationOwner};
    let mut f = Fixture::new(SINGLE, LibraryLayout::Single)?;
    f.config.extract.executable = f.options.executable.display().to_string();
    f.config.save(&f.paths.config_path)?;
    f.db.set_project_config(&f.config)?;
    f.extract()?;
    let source = ExtractionSource::capture(&f.db, &f.run, &f.config)?.context("source")?;
    let pool = rnaa_core::resources::ResourcePool::open(Path::new(&f.config.resources.pool_root))?;
    let resident = pool.snapshot()?.memory_bytes;
    let request = source.verification_request();
    assert_eq!(request.cpu_threads, 1);
    assert!(request.memory_bytes > 0);
    for case in ["cpu", "memory", "pool", "project", "run", "combined"] {
        let mut config = f.config.resources.clone();
        let mut owner = ReservationOwner {
            project_root: fs::canonicalize(&f.paths.root)?,
            attempt_id: "current-consumer-attempt".into(),
            stage: "quant.publication".into(),
            run_accession: Some("RUN1".into()),
        };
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
        let guard = resources.reserve("final", admitted, &|| Ok(()))?;
        let validation = source.verify_current_admitted(&f.db, &f.run, &f.config, guard);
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
            assert!(
                format!("{error:#}").contains("admitted pool, project, run and capacity"),
                "{error:#}"
            );
        }
        assert_eq!(pool.snapshot()?.memory_bytes, resident);
        assert_eq!(pool.snapshot()?.cpu_threads, 0);
    }
    drop(source);
    assert!(pool.snapshot()?.reservations.is_empty());
    Ok(())
}
