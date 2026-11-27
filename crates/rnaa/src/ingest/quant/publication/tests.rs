use super::*;
use crate::test_support::{AdmissionWorker, change_catalog_missing_values};
use rnaa_storage::{
    LibraryLayout, ManifestArtifact, RunState, StageManifest,
    resources::{ExecutionResources, ReservationOwner},
    util::now_rfc3339,
};
use std::sync::atomic::{AtomicBool, Ordering};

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

impl Fixture {
    fn admit(&mut self) -> Result<Admitted> {
        admit(
            ProjectCtx::new(
                &ProjectPaths::new(self.root.path()),
                &self.lease.database(),
                &self.config,
            )
            .with_execution(&self.resources, &Fence::never()),
            &mut self.generation,
            Published {
                outputs: &witnesses(&self.artifacts)?,
                source: &self.source,
                index_group: &self.index,
            },
            None,
        )
    }
}

fn witnesses(artifacts: &QuantArtifacts) -> Result<[ManifestArtifact; 3]> {
    Ok([
        ManifestArtifact::snapshot("ABUNDANCE_H5", &artifacts.abundance_h5)?,
        ManifestArtifact::snapshot("RUN_INFO", &artifacts.run_info_json)?,
        ManifestArtifact::snapshot("MANIFEST", &artifacts.manifest_path)?,
    ])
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
        sample_accession: Some("BIO1".into()),
        ..RunRecord::new(
            db.project_id(),
            "fixture",
            "RUN1",
            LibraryLayout::Single,
            RunState::Verified,
        )
    };
    db.upsert_run(&run)?;
    let raw = project.join("reads.fastq");
    fs::write(&raw, b"@one\nACGT\n+\nIIII\n")?;
    let input = ManifestArtifact::snapshot("FASTQ_SINGLE", &raw)?;
    db.record_artifact(&ArtifactRecord::local(
        db.project_id(),
        Some("RUN1"),
        ArtifactKind::FastqSingle,
        input,
    ))?;
    let lease = JobLease::try_acquire(
        &db,
        rnaa_storage::jobs::JobStage::Quant,
        Some("RUN1"),
        &[RunState::Verified],
    )?
    .context("fixture lease")?;
    let owned = lease.database();
    let source = super::super::super::source::Source::capture(&owned, &run, &config, None)?
        .context("fixture source")?;
    let generation = Generation::begin(&owned, OutputGroup::Quant)?;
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
        ReservationOwner::new(project.clone(), "quant", lease.attempt_id(), Some("RUN1")),
    )?;
    let index = QuantIndexGroup::new(
        ManifestArtifact::snapshot("REFERENCE_INDEX", &raw)?,
        rnaa_storage::config::QuantStrand::Unstranded,
    )?;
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
            ReservationOwner::new(
                fs::canonicalize(f.root.path())?,
                "quant",
                f.lease.attempt_id(),
                Some("RUN1"),
            ),
        )?;
        let original = fs::read(&f.artifacts.abundance_h5)?;
        assert!(
            admit(
                ProjectCtx::new(
                    &ProjectPaths::new(f.root.path()),
                    &f.lease.database(),
                    &f.config
                )
                .with_execution(&resources, &Fence::never()),
                &mut f.generation,
                Published {
                    outputs: &witnesses(&f.artifacts)?,
                    source: &f.source,
                    index_group: &f.index,
                },
                None,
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
fn final_wait_releases_inspection_and_rechecks_cancellation_payload_shape_and_catalog() -> Result<()>
{
    for mode in [
        "success",
        "run_metadata",
        "sibling",
        "sibling_shrinks",
        "cancel",
        "caller_cancel",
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
            ResourceRequest::compute(0, 192 * 1024 * 1024),
            &rnaa_storage::Fence::never(),
        )?;
        let original_path = artifacts.abundance_h5.clone();
        let outputs = witnesses(&artifacts)?;
        let owned = lease.database();
        let cancelled = Arc::new(AtomicBool::new(false));
        let signal = cancelled.clone();
        let paths = ProjectPaths::new(root.path());
        let worker_paths = paths.clone();
        let worker = AdmissionWorker::spawn(move || {
            let probe = || {
                if signal.load(Ordering::Relaxed) {
                    return Err(Condition::Cancelled.into());
                }
                owned.check_job_now()
            };
            let result = admit(
                ProjectCtx::new(&worker_paths, &owned, &config)
                    .with_execution(&resources, &Fence::from_env(&probe)),
                &mut generation,
                Published {
                    outputs: &outputs,
                    source: &source,
                    index_group: &index,
                },
                None,
            );
            Ok((result, generation))
        });
        worker.wait_blocked_by(&pool, &held)?;
        match mode {
            "cancel" => {
                assert!(db.cancel_job(lease.attempt_id())?);
            }
            "caller_cancel" => cancelled.store(true, Ordering::Relaxed),
            "payload" => fs::write(&original_path, b"modified and resized producer bytes")?,
            "catalog" => change_catalog_missing_values(&db, &paths.config_path)?,
            "catalog_same_size" => {
                let mut config = ProjectConfig::load(&paths.config_path)?;
                let before = db.project()?.config_json.len();
                config.resources.disk_headroom_mb = 1;
                db.set_project_config(&config)?;
                assert_eq!(db.project()?.config_json.len(), before);
            }
            "config_file_same_size" => {
                let mut bytes = fs::read(&paths.config_path)?;
                let original = bytes.len();
                let byte = bytes.iter_mut().find(|b| b.is_ascii_lowercase()).unwrap();
                byte.make_ascii_uppercase();
                fs::write(&paths.config_path, &bytes)?;
                assert_eq!(fs::metadata(&paths.config_path)?.len(), original as u64);
            }
            "sibling" => {
                let mut sibling = db.get_run("RUN1")?.context("fixture run")?;
                sibling.run_accession = "RUN2".into();
                sibling
                    .metadata
                    .insert("unrelated".into(), "x".repeat(8192));
                db.upsert_run(&sibling)?;
            }
            "run_metadata" => {
                let mut run = db.get_run("RUN1")?.context("fixture run")?;
                run.metadata.insert("changed".into(), "x".repeat(8192));
                db.upsert_run(&run)?;
            }
            "sibling_shrinks" => {
                let mut sibling = db.get_run("RUN2")?.context("fixture sibling")?;
                sibling.metadata.clear();
                db.upsert_run(&sibling)?;
            }
            _ => {}
        }
        drop(held);
        let (result, generation) = worker.finish()?;
        if matches!(
            mode,
            "success" | "run_metadata" | "sibling" | "sibling_shrinks"
        ) {
            let admitted = result?;
            assert_eq!(pool.snapshot()?.reservations.len(), 1);
            drop(admitted);
            assert_eq!(
                db.list_events(100)?
                    .iter()
                    .any(|e| e.message == "publication resources replanned"),
                mode == "run_metadata",
            );
            assert_eq!(
                pool.snapshot()?.reservations.len(),
                1,
                "generation still owns final work"
            );
        } else {
            let error = result
                .err()
                .expect("stale or cancelled work must be refused");
            assert_eq!(
                rnaa_storage::error::condition(&error),
                Some(if matches!(mode, "cancel" | "caller_cancel") {
                    Condition::Cancelled
                } else {
                    Condition::InputChanged
                })
            );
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
    for (which, growth) in [(0, 0), (1, 0), (2, 0), (2, 1)] {
        let mut f = fixture(256, 0)?;
        let (admitted, reference, produced) = admit_with_producer_manifest(&mut f)?;
        let path = [
            &f.artifacts.abundance_h5,
            &f.artifacts.run_info_json,
            &f.artifacts.manifest_path,
        ][which];
        let changed = vec![b'X'; fs::metadata(path)?.len() as usize + growth];
        fs::write(path, &changed)?;
        let result = verify_producer(&f.generation, &produced, &reference, &Fence::never());
        let error = result
            .err()
            .context("changed producer output was promoted")?;
        assert_eq!(
            rnaa_storage::error::condition(&error),
            Some(Condition::InputChanged)
        );
        let error = super::super::prepare_quant_success(
            &admitted.db,
            &f.config,
            produced,
            None,
            &Fence::never(),
        )
        .err()
        .context("changed output was accepted during reconciliation")?;
        assert_eq!(
            rnaa_storage::error::condition(&error),
            Some(Condition::InputChanged)
        );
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

fn admit_with_producer_manifest(
    f: &mut Fixture,
) -> Result<(Admitted, ReferenceSelection, ProducedQuant)> {
    let manifest = StageManifest {
        parameters: serde_json::json!({}),
        input_artifacts: f.source.raw().to_vec(),
        output_artifacts: vec![
            ManifestArtifact::snapshot("ABUNDANCE_H5", &f.artifacts.abundance_h5)?,
            ManifestArtifact::snapshot("RUN_INFO", &f.artifacts.run_info_json)?,
        ],
        ..StageManifest::completed("quant", "RUN1", now_rfc3339())
    };
    let file = &f.source.raw()[0];
    let reference = ReferenceSelection {
        schema_version: 1,
        reference_id: "fixture".into(),
        generation: f.generation.head().clone(),
        policy: rnaa_storage::references::ReferencePolicy::from_config(&f.config),
        cdna: file.clone(),
        gtf: file.clone(),
        index: file.clone(),
        mapping: file.clone(),
        annotation: file.clone(),
    };
    let produced = ProducedQuant::write(
        f.artifacts.clone(),
        manifest,
        Some(&reference),
        1024 * 1024,
        &Fence::never(),
    )?;
    Ok((f.admit()?, reference, produced))
}

#[test]
fn seal_rejects_replacement_of_the_final_quant_manifest() -> Result<()> {
    let mut f = fixture(256, 0)?;
    let fence = &Fence::never();
    let (admitted, reference, produced) = admit_with_producer_manifest(&mut f)?;
    let cancelled = Fence::unthrottled(&|| Err(Condition::Cancelled.into()));
    let error = verify_producer(&f.generation, &produced, &reference, &cancelled).unwrap_err();
    assert_eq!(
        rnaa_storage::error::condition(&error),
        Some(Condition::Cancelled)
    );
    let inputs = verify_producer(&f.generation, &produced, &reference, fence)?;
    assert!(produced.outputs[2].matches_file_checked(fence)?);
    let path = &f.artifacts.manifest_path;
    let original = fs::read_to_string(path)?;
    let manifest: StageManifest = serde_json::from_str(&original)?;
    assert_eq!(original, serde_json::to_string(&manifest)?);
    assert_eq!(&inputs[..inputs.len() - 1], manifest.input_artifacts);
    assert_eq!(inputs.last(), Some(&reference.index));
    let prepared = super::super::prepare_quant_success(
        &admitted.db,
        &f.config,
        produced,
        Some(&admitted.work),
        fence,
    )?;
    let changed = original.replacen("\"id\":\"RUN1\"", "\"id\":\"RUN2\"", 1);
    assert_ne!(original, changed);
    assert_eq!(original.len(), changed.len());
    let replacement = path.with_extension("replacement");
    fs::write(&replacement, changed)?;
    fs::rename(replacement, path)?;
    let request = rnaa_storage::fingerprint::StageRequest::new("quant", 1, serde_json::json!({}));
    let error = f
        .generation
        .seal_prepared_request(&request, &inputs, &prepared.records, None, &Fence::never())
        .unwrap_err();
    assert_eq!(
        rnaa_storage::error::condition(&error),
        Some(Condition::InputChanged)
    );
    assert!(f.db.generation_head(OutputGroup::Quant, "RUN1")?.is_none());
    Ok(())
}
