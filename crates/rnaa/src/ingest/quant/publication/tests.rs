use super::*;
use rnaa_core::{LibraryLayout, ManifestArtifact, RunState, resources::ReservationOwner};
use std::{
    thread,
    time::{Duration, Instant},
};

struct Fixture {
    root: tempfile::TempDir,
    db: Database,
    lease: JobLease,
    generation: Generation,
    artifacts: QuantArtifacts,
    source: super::super::super::source::Source,
    config: ProjectConfig,
    resources: ExecutionResources,
    index: QuantIndexGroup,
}
fn fixture(memory: u64, headroom: u64) -> Result<Fixture> {
    let root = tempfile::tempdir()?;
    let project = fs::canonicalize(root.path())?;
    let mut config = ProjectConfig::default();
    config.storage.shared_root = project.join("shared").display().to_string();
    config.resources.pool_root = project.join("pool").display().to_string();
    config.resources.cpu_threads = 1;
    config.resources.memory_mb = memory;
    config.resources.disk_headroom_mb = headroom;
    config.resources.wait_seconds = 15;
    config.save(&project.join("rnaa.toml"))?;
    let db = Database::create(&project, &config)?;
    let run = RunRecord {
        project_id: db.project_id().into(),
        study_accession: "fixture".into(),
        source_study_accession: None,
        run_accession: "RUN1".into(),
        sample_accession: Some("BIO1".into()),
        experiment_accession: None,
        library_layout: LibraryLayout::Single,
        instrument_platform: None,
        instrument_model: None,
        remote_files: vec![],
        metadata: Default::default(),
        state: RunState::Verified,
        last_error: None,
        updated_at: now_rfc3339(),
    };
    db.upsert_run(&run)?;
    let raw = project.join("reads.fastq");
    fs::write(&raw, b"@one\nACGT\n+\nIIII\n")?;
    let input = ManifestArtifact::snapshot("FASTQ_SINGLE", &raw)?;
    db.record_artifact(&ArtifactRecord {
        project_id: db.project_id().into(),
        run_accession: Some("RUN1".into()),
        kind: ArtifactKind::FastqSingle,
        path: input.path,
        blob_id: None,
        shared_path: None,
        checksum_type: input.checksum_type,
        checksum: input.checksum,
        bytes: input.bytes,
        created_at: now_rfc3339(),
    })?;
    let lease = JobLease::try_acquire(
        &db,
        rnaa_core::jobs::JobStage::Quant,
        Some("RUN1"),
        &[RunState::Verified],
    )?
    .context("fixture lease")?;
    let owned = lease.database();
    let source = super::super::super::source::Source::capture(&owned, &run, &config)?
        .context("fixture source")?;
    let generation = Generation::begin(&owned, OutputGroup::Quant, "quant")?;
    let output = generation.head().payload_path.join("quant");
    fs::create_dir_all(&output)?;
    // This boundary tests publication admission, not a numerical producer. The
    // actual native HDF5 and source validation are exercised by whole-CLI tests.
    let artifacts = QuantArtifacts {
        run_accession: "RUN1".into(),
        abundance_h5: output.join("abundance.h5"),
        run_info_json: output.join("run_info.json"),
        manifest_path: output.join("manifest.json"),
        out_dir: output,
    };
    fs::write(&artifacts.abundance_h5, b"unchanged producer bytes")?;
    fs::write(&artifacts.run_info_json, b"{}")?;
    fs::write(&artifacts.manifest_path, b"{\"producer\":\"original\"}")?;
    let resources = ExecutionResources::open(
        &config.resources,
        ReservationOwner {
            project_root: project.clone(),
            attempt_id: lease.attempt_id().into(),
            stage: "quant".into(),
            run_accession: Some("RUN1".into()),
        },
    )?;
    let index = QuantIndexGroup::new(ManifestArtifact::snapshot("REFERENCE_INDEX", &raw)?)?;
    Ok(Fixture {
        root,
        db,
        lease,
        generation,
        artifacts,
        source,
        config,
        resources,
        index,
    })
}

#[test]
fn insufficient_final_memory_or_disk_leaves_outputs_writable_and_no_shared_blob() -> Result<()> {
    for (memory, headroom) in [(64, 0), (256, 1_000_000_000)] {
        let mut f = fixture(memory, headroom)?;
        // Disk exhaustion uses a one-second wait; memory refuses immediately.
        f.config.resources.wait_seconds = 1;
        let resources = ExecutionResources::open(
            &f.config.resources,
            ReservationOwner {
                project_root: fs::canonicalize(f.root.path())?,
                attempt_id: f.lease.attempt_id().into(),
                stage: "quant".into(),
                run_accession: Some("RUN1".into()),
            },
        )?;
        let original = fs::read(&f.artifacts.abundance_h5)?;
        assert!(
            admit(
                &f.lease.database(),
                &resources,
                &mut f.generation,
                &f.config,
                Published {
                    artifacts: &f.artifacts,
                    source: &f.source,
                    index_group: &f.index,
                },
                None
            )
            .is_err()
        );
        assert_eq!(fs::read(&f.artifacts.abundance_h5)?, original);
        assert!(
            !fs::metadata(&f.artifacts.abundance_h5)?
                .permissions()
                .readonly()
        );
        assert!(!f.root.path().join("shared").exists());
        assert!(resources.pool().snapshot()?.reservations.is_empty());
        assert!(f.db.generation_head(OutputGroup::Quant, "RUN1")?.is_none());
    }
    Ok(())
}

#[test]
fn final_wait_releases_inspection_and_rechecks_cancellation_payload_and_catalog() -> Result<()> {
    for mode in [
        "success",
        "sibling",
        "sibling_shrinks",
        "cancel",
        "payload",
        "catalog",
        "catalog_same_size",
        "config_file_same_size",
    ] {
        let f = fixture(256, 0)?;
        let Fixture {
            root,
            db,
            lease,
            mut generation,
            artifacts,
            source,
            config,
            resources,
            index,
        } = f;
        if mode == "sibling_shrinks" {
            let mut sibling = db.get_run("RUN1")?.context("fixture run")?;
            sibling.run_accession = "RUN2".into();
            sibling
                .metadata
                .insert("unrelated".into(), "x".repeat(8192));
            db.upsert_run(&sibling)?;
        }
        let pool = resources.pool().clone();
        let held = resources.reserve(
            "test.blocker",
            ResourceRequest {
                cpu_threads: 0,
                memory_bytes: 192 * 1024 * 1024,
                disks: vec![],
            },
            &|| Ok(()),
        )?;
        let original_path = artifacts.abundance_h5.clone();
        let owned = lease.database();
        let worker = thread::spawn(move || {
            let result = admit(
                &owned,
                &resources,
                &mut generation,
                &config,
                Published {
                    artifacts: &artifacts,
                    source: &source,
                    index_group: &index,
                },
                None,
            );
            (result, generation)
        });
        let start = Instant::now();
        loop {
            let planned = db
                .list_events(100)?
                .iter()
                .any(|e| e.message == "publication resources planned");
            if planned && pool.snapshot()?.reservations.len() == 1 {
                break;
            }
            assert!(!worker.is_finished(), "worker ended before capacity wait");
            assert!(start.elapsed() < Duration::from_secs(5));
            rnaa_runtime::test_wait::poll();
        }
        assert_eq!(pool.snapshot()?.cpu_threads, 0);
        assert_eq!(pool.snapshot()?.memory_bytes, 192 * 1024 * 1024);
        match mode {
            "cancel" => {
                assert!(db.cancel_job(lease.attempt_id())?);
            }
            "payload" => fs::write(&original_path, b"modified producer bytes!")?,
            "catalog" => {
                let mut config = ProjectConfig::load(&root.path().join("rnaa.toml"))?;
                config
                    .metadata
                    .missing_values
                    .push("extra-missing-value".into());
                db.set_project_config(&config)?;
            }
            "catalog_same_size" => {
                let mut config = ProjectConfig::load(&root.path().join("rnaa.toml"))?;
                let before = db.project()?.config_json.len();
                config.resources.disk_headroom_mb = 1;
                db.set_project_config(&config)?;
                assert_eq!(db.project()?.config_json.len(), before);
            }
            "config_file_same_size" => {
                let path = root.path().join("rnaa.toml");
                let mut bytes = fs::read(&path)?;
                let original = bytes.len();
                let byte = bytes.iter_mut().find(|b| b.is_ascii_lowercase()).unwrap();
                byte.make_ascii_uppercase();
                fs::write(&path, &bytes)?;
                assert_eq!(fs::metadata(&path)?.len(), original as u64);
            }
            "sibling" => {
                let mut sibling = db.get_run("RUN1")?.context("fixture run")?;
                sibling.run_accession = "RUN2".into();
                sibling
                    .metadata
                    .insert("unrelated".into(), "x".repeat(8192));
                db.upsert_run(&sibling)?;
            }
            "sibling_shrinks" => {
                let mut sibling = db.get_run("RUN2")?.context("fixture sibling")?;
                sibling.metadata.clear();
                db.upsert_run(&sibling)?;
            }
            _ => {}
        }
        drop(held);
        let (result, generation) = worker.join().unwrap();
        if matches!(mode, "success" | "sibling" | "sibling_shrinks") {
            let admitted = result?;
            assert_eq!(pool.snapshot()?.reservations.len(), 1);
            drop(admitted);
            if mode == "sibling" {
                assert!(
                    db.list_events(100)?
                        .iter()
                        .any(|e| e.message == "publication resources replanned")
                );
            }
            assert_eq!(
                pool.snapshot()?.reservations.len(),
                1,
                "generation still owns final work"
            );
        } else {
            let error = result
                .err()
                .expect("stale or cancelled work must be refused");
            if mode != "cancel" {
                assert!(format!("{error:#}").contains("changed during admission"));
            }
            assert!(pool.snapshot()?.reservations.is_empty());
        }
        assert!(!fs::metadata(&original_path)?.permissions().readonly());
        assert!(!root.path().join("shared").exists());
        drop(generation);
        assert!(pool.snapshot()?.reservations.is_empty());
        assert!(db.generation_head(OutputGroup::Quant, "RUN1")?.is_none());
    }
    Ok(())
}

#[test]
fn changed_outputs_cannot_be_promoted_into_new_producer_witnesses_or_shared_blobs() -> Result<()> {
    for corrupt_stats in [false, true] {
        let mut f = fixture(256, 0)?;
        let manifest = rnaa_core::StageManifest {
            schema_version: 1,
            stage: "quant".into(),
            id: "RUN1".into(),
            started_at: now_rfc3339(),
            finished_at: now_rfc3339(),
            parameters: serde_json::json!({}),
            tool_versions: Default::default(),
            input_artifacts: f.source.raw.clone(),
            output_artifacts: vec![
                ManifestArtifact::snapshot("ABUNDANCE_H5", &f.artifacts.abundance_h5)?,
                ManifestArtifact::snapshot("RUN_INFO", &f.artifacts.run_info_json)?,
            ],
            notes: vec![],
        };
        rnaa_core::util::write_json_pretty(&f.artifacts.manifest_path, &manifest)?;
        let admitted = admit(
            &f.lease.database(),
            &f.resources,
            &mut f.generation,
            &f.config,
            Published {
                artifacts: &f.artifacts,
                source: &f.source,
                index_group: &f.index,
            },
            None,
        )?;
        let path = if corrupt_stats {
            &f.artifacts.run_info_json
        } else {
            &f.artifacts.abundance_h5
        };
        let changed = vec![b'X'; fs::metadata(path)?.len() as usize];
        fs::write(path, &changed)?;
        let result = super::super::prepare_quant_success(
            &admitted.db,
            &f.config,
            "RUN1",
            f.artifacts.clone(),
            Some(&admitted.work),
        );
        let error = result
            .err()
            .context("changed producer output was promoted")?;
        assert!(format!("{error:#}").contains("recorded producer witness"));
        assert_eq!(fs::read(path)?, changed);
        assert!(!fs::metadata(path)?.permissions().readonly());
        assert!(!f.root.path().join("shared").exists());
        assert!(f.db.generation_head(OutputGroup::Quant, "RUN1")?.is_none());
        drop(admitted);
        drop(f.generation);
        assert!(f.resources.pool().snapshot()?.reservations.is_empty());
    }
    Ok(())
}

#[test]
fn final_manifest_read_is_bounded_even_if_it_grows_after_admission() -> Result<()> {
    let mut f = fixture(256, 0)?;
    let admitted = admit(
        &f.lease.database(),
        &f.resources,
        &mut f.generation,
        &f.config,
        Published {
            artifacts: &f.artifacts,
            source: &f.source,
            index_group: &f.index,
        },
        None,
    )?;
    let current = admitted
        .db
        .read_inspection_document(&f.artifacts.manifest_path, "quantification manifest")?;
    assert_eq!(current, fs::read(&f.artifacts.manifest_path)?);
    let limits = admitted.db.publication_metadata_plan()?.limits;
    // Use a small explicit scoped cap to exercise the reader without allocating
    // a large artificial JSON tree. Final publication supplies its measured cap.
    let mut small = limits;
    small.max_json_bytes = current.len() as u64;
    let bounded = admitted.db.with_inspection_limits(small)?;
    fs::write(&f.artifacts.manifest_path, vec![b' '; current.len() + 1])?;
    assert!(
        bounded
            .read_inspection_document(&f.artifacts.manifest_path, "quantification manifest")
            .is_err()
    );
    Ok(())
}
