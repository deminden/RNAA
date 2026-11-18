use super::*;
use rnaa_core::{
    ProjectConfig, ReferenceBundle, StageManifest,
    generations::OutputGroup,
    jobs::{JobLease, JobOutcome},
    resources::{Admission, ReservationOwner, ResourcePool},
    util::write_json_pretty,
};
use std::{
    fs, thread,
    time::{Duration, Instant},
};
struct Fixture {
    root: tempfile::TempDir,
    paths: ProjectPaths,
    db: Database,
    lease: JobLease,
    generation: Generation,
    frozen: FrozenAnalysisRequest<DeOptions>,
    resources: ExecutionResources,
    store: SharedStore,
    files: Vec<PathBuf>,
}
fn fixture() -> Result<Fixture> {
    let root = tempfile::tempdir()?;
    let paths = ProjectPaths::new(root.path());
    paths.ensure_layout()?;
    let mut config = ProjectConfig::default();
    config.resources.cpu_threads = 1;
    config.resources.memory_mb = 256;
    config.resources.wait_seconds = 30;
    config.resources.disk_headroom_mb = 0;
    config.resources.pool_root = root.path().join("pool").display().to_string();
    config.save(&paths.config_path)?;
    let db = Database::create(root.path(), &config)?;
    let sheet = root.path().join("samples.tsv");
    fs::write(
        &sheet,
        "run_accession\tcondition\nR0\tA\nR1\tA\nR2\tB\nR3\tB\n",
    )?;
    for i in 0..4 {
        let dir = paths.quant_run_dir(&format!("R{i}"), "kallistors");
        fs::create_dir_all(&dir)?;
        fs::write(
            dir.join("abundance.tsv"),
            "target_id\tlength\teff_length\test_counts\ttpm\nt1\t10\t5\t1\t1\n",
        )?;
        fs::write(dir.join("rnaa_quant_import.json"), "{}")?;
    }
    let mapping = root.path().join("mapping.tsv");
    fs::write(&mapping, "target_id\tgene_id\nt1\tg1\n")?;
    let reference = ReferenceBundle {
        id: "test".into(),
        organism: "test".into(),
        ensembl_release: "test".into(),
        cdna_path: mapping.clone(),
        gtf_path: mapping.clone(),
        kallisto_index_path: mapping.clone(),
        tx2gene_path: mapping.clone(),
        gene_annotation_path: None,
        manifest_path: mapping,
    };
    let request = rnaa_stages::analysis_request::deseq_request(
        &paths,
        &sheet,
        rnaa_stages::analysis_request::DeModel {
            reference: &reference,
            design: "~ condition",
            contrasts: &[],
        },
        &config,
        "normalize",
    )?;
    let lease = JobLease::try_acquire(&db, rnaa_core::jobs::JobStage::Normalize, None, &[])?
        .context("lease")?;
    let owned = lease.database();
    owned.set_job_request(&request.request.digest()?)?;
    let generation = Generation::begin(&owned, OutputGroup::De, "normalize")?;
    let paths = generation.paths(&paths)?;
    let dir = paths.de_project_dir(db.project_id());
    fs::create_dir_all(&dir)?;
    let files = super::super::shared_de::data_names(&[])?
        .into_iter()
        .map(|name| dir.join(name))
        .collect::<Vec<_>>();
    // Equal bytes deliberately exercise duplicate-blob ownership. Actual HDF5
    // schemas/values are covered by whole-command native/shared DE tests.
    for file in &files {
        fs::write(file, b"stable numerical payload")?;
    }
    write_json_pretty(
        &dir.join("deseq2_manifest.json"),
        &StageManifest {
            schema_version: 1,
            stage: "deseq2".into(),
            id: db.project_id().into(),
            started_at: String::new(),
            finished_at: String::new(),
            parameters: serde_json::json!({}),
            tool_versions: Default::default(),
            input_artifacts: vec![],
            output_artifacts: vec![],
            notes: vec![],
        },
    )?;
    let frozen = request.freeze_checked(&root.path().join("private.json"), 1024 * 1024, &|| {
        owned.check_job()
    })?;
    let resources = ExecutionResources::open(
        &config.resources,
        ReservationOwner {
            project_root: fs::canonicalize(root.path())?,
            attempt_id: lease.attempt_id().into(),
            stage: "normalize".into(),
            run_accession: None,
        },
    )?;
    let store = SharedStore::open(&root.path().join("shared"))?;
    Ok(Fixture {
        root,
        paths,
        db,
        lease,
        generation,
        frozen,
        resources,
        store,
        files,
    })
}

#[test]
fn final_de_wait_releases_capacity_rechecks_bytes_and_keeps_claims_through_commit_or_rollback()
-> Result<()> {
    for mode in ["cancel", "file", "catalog", "commit", "rollback"] {
        let Fixture {
            root: _root,
            paths,
            db,
            mut lease,
            mut generation,
            frozen,
            resources,
            store,
            files,
        } = fixture()?;
        let pool = ResourcePool::open(std::path::Path::new(
            &ProjectConfig::load(&paths.config_path)?.resources.pool_root,
        ))?;
        let held_bytes = 128 * 1024 * 1024;
        let held = match pool.try_reserve(
            resources.limits(),
            ReservationOwner {
                project_root: fs::canonicalize(&paths.root)?,
                attempt_id: "test-blocker".into(),
                stage: "test.memory".into(),
                run_accession: None,
            },
            ResourceRequest {
                memory_bytes: held_bytes,
                ..Default::default()
            },
        )? {
            Admission::Granted(held) => held,
            Admission::Wait(reason) => bail!("unexpected contention: {reason:?}"),
        };
        let owned = lease.database();
        let worker_paths = paths.clone();
        let worker_files = files.clone();
        let worker_store = store.clone();
        let worker = thread::spawn(move || {
            let result = admit(
                &owned,
                &resources,
                &mut generation,
                &worker_paths,
                &frozen,
                &worker_files,
                Shared {
                    store: Some(&worker_store),
                    source: None,
                },
            );
            (result, generation, frozen)
        });
        let started = Instant::now();
        loop {
            let planned = db
                .list_events(100)?
                .iter()
                .any(|e| e.message == "publication resources planned");
            if planned && pool.snapshot()?.reservations.len() == 1 {
                break;
            }
            assert!(!worker.is_finished(), "worker ended before capacity wait");
            assert!(started.elapsed() < Duration::from_secs(5));
            rnaa_runtime::test_wait::poll();
        }
        assert_eq!(pool.snapshot()?.cpu_threads, 0);
        assert_eq!(pool.snapshot()?.memory_bytes, held_bytes);
        assert!(store.status()?.is_empty());
        match mode {
            "cancel" => {
                assert!(db.cancel_job(lease.attempt_id())?);
            }
            "file" => {
                let mut bytes = fs::read(&files[0])?;
                bytes[0] ^= 1;
                fs::write(&files[0], bytes)?;
            }
            "catalog" => {
                let mut config = ProjectConfig::load(&paths.config_path)?;
                config
                    .metadata
                    .missing_values
                    .push("new missing token".into());
                db.set_project_config(&config)?;
            }
            _ => {}
        }
        drop(held);
        let (admitted, mut generation, frozen) = worker.join().unwrap();
        if matches!(mode, "commit" | "rollback") {
            let admitted = admitted?;
            let owned = &admitted.db;
            let mut records =
                crate::analysis::prepare_analysis_artifacts(owned, &files, OutputGroup::De)?;
            let views = crate::analysis::views::Prepared::prepare(
                admitted.views.as_ref().unwrap(),
                &files,
                owned,
                &store,
                &admitted.work,
                &mut records,
            )?;
            let request = frozen.load_checked(&|| owned.check_job())?;
            generation.seal_request(&files, &request.request, &request.inputs)?;
            let result = generation.commit_prepared(
                &records,
                |db| views.register(db),
                |_| {
                    if mode == "rollback" {
                        bail!("injected DE publication rollback");
                    }
                    Ok(())
                },
            );
            if mode == "commit" {
                result?;
                views.finish()?;
                assert!(db.verify_generation(OutputGroup::De, db.project_id())?);
            } else {
                assert!(
                    format!("{:#}", result.unwrap_err())
                        .contains("injected DE publication rollback")
                );
            }
            assert!(
                files
                    .iter()
                    .all(|p| fs::metadata(p).unwrap().permissions().readonly())
            );
            drop(views);
            drop(admitted);
            assert_eq!(
                pool.snapshot()?.reservations.len(),
                1,
                "generation retains the publication allowance"
            );
        } else {
            let error = admitted
                .err()
                .expect("changed/cancelled admission must fail");
            if mode != "cancel" {
                assert!(format!("{error:#}").contains("changed after admission"));
            }
            assert!(store.status()?.is_empty());
            assert!(
                files
                    .iter()
                    .all(|p| !fs::metadata(p).unwrap().permissions().readonly())
            );
            assert!(pool.snapshot()?.reservations.is_empty());
        }
        drop(generation);
        assert!(pool.snapshot()?.reservations.is_empty());
        if mode != "commit" {
            assert!(
                db.generation_head(OutputGroup::De, db.project_id())?
                    .is_none()
            );
            lease.finish(JobOutcome::Failed, None)?;
        }
    }
    Ok(())
}

#[test]
fn incomplete_view_fallback_allowances_do_not_prepare_blobs_or_change_outputs() -> Result<()> {
    for case in ["memory", "cpu", "local_disk", "shared_disk"] {
        let fixture = fixture()?;
        let db = fixture.lease.database();
        let plan = crate::analysis::views::Plan::capture(&fixture.files, &db)?;
        let request = ResourceRequest {
            cpu_threads: if case == "cpu" { 0 } else { 1 },
            memory_bytes: plan.memory_bytes - u64::from(case == "memory"),
            disks: vec![
                DiskRequest {
                    path: fixture.paths.root.clone(),
                    bytes: plan.local_bytes - u64::from(case == "local_disk"),
                },
                DiskRequest {
                    path: fixture.store.root().into(),
                    bytes: if case == "shared_disk" {
                        1
                    } else {
                        plan.shared_bytes
                    },
                },
            ],
        };
        let claim = fixture
            .resources
            .reserve("incomplete", request, &|| db.check_job())?;
        let mut records =
            crate::analysis::prepare_analysis_artifacts(&db, &fixture.files, OutputGroup::De)?;
        let result = crate::analysis::views::Prepared::prepare(
            &plan,
            &fixture.files,
            &db,
            &fixture.store,
            &claim,
            &mut records,
        );
        assert!(
            format!("{:#}", result.err().expect("incomplete allowance accepted"))
                .contains("complete local/shared"),
            "{case}"
        );
        assert!(fixture.store.status()?.is_empty(), "{case}");
        assert!(
            fixture
                .files
                .iter()
                .all(|p| !fs::metadata(p).unwrap().permissions().readonly())
        );
        assert!(
            records
                .iter()
                .all(|r| r.blob_id.is_none() && r.shared_path.is_none())
        );
    }
    Ok(())
}
