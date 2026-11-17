//! Owned publication-protocol fixtures; the sibling native-reference test builds
//! actual indexes. These deliberately small bytes isolate waits and handoffs.
use super::*;
use rnaa_core::resources::{ExecutionResources, ResourceReservation};
use rnaa_core::{
    generations::GenerationHead,
    resources::{PoolLimits, ReservationOwner},
};
use std::cell::{Cell, RefCell};
mod limits;
const MIB: u64 = 1024 * 1024;
struct Fixture {
    parent: Database,
    db: Database,
    paths: ProjectPaths,
    config: ProjectConfig,
    generation: Generation,
    resources: ExecutionResources,
    build: Option<ResourceReservation>,
    outputs: Vec<(ArtifactKind, PathBuf)>,
    prior: GenerationHead,
    _lease: JobLease,
    _root: tempfile::TempDir,
}
impl Fixture {
    fn new(shared: bool) -> Result<Self> {
        Self::with_timeout(shared, 1)
    }
    fn with_timeout(shared: bool, wait_seconds: u64) -> Result<Self> {
        let root = tempfile::tempdir()?;
        let paths = ProjectPaths::new(root.path());
        paths.ensure_layout()?;
        let mut config = ProjectConfig::default();
        config.resources.pool_root = root.path().join("pool").display().to_string();
        config.resources.cpu_threads = 1;
        config.resources.memory_mb = 768;
        config.resources.disk_headroom_mb = 0;
        config.resources.wait_seconds = wait_seconds;
        if shared {
            config.storage.shared_root = root.path().join("global").display().to_string();
        }
        config.save(&paths.config_path)?;
        let parent = Database::create(root.path(), &config)?;
        let old = JobLease::try_acquire_reference(&parent, "fixture")?.unwrap();
        let old_db = old.database();
        old_db.set_job_request(&"a".repeat(64))?;
        let mut prior = Generation::begin(&old_db, OutputGroup::Refs, "refs")?;
        let prior_path = prior.head().payload_path.join("manifest.json");
        fs::write(&prior_path, b"previous immutable reference")?;
        let witness = ManifestArtifact::snapshot("MANIFEST", &prior_path)?;
        let record = ArtifactRecord {
            project_id: parent.project_id().into(),
            run_accession: None,
            kind: ArtifactKind::Manifest,
            path: witness.path,
            blob_id: None,
            shared_path: None,
            checksum_type: witness.checksum_type,
            checksum: witness.checksum,
            bytes: witness.bytes,
            created_at: now_rfc3339(),
        };
        prior.seal(&[prior_path], &"a".repeat(64))?;
        prior.commit(&[record], |_| Ok(()))?;
        let prior = prior.head().clone();
        old.finish_and_release(JobOutcome::Succeeded, None)?;
        let lease = JobLease::try_acquire_reference(&parent, "fixture")?.unwrap();
        let db = lease.database();
        db.set_job_request(&"b".repeat(64))?;
        let generation = Generation::begin(&db, OutputGroup::Refs, "refs")?;
        let mut outputs = Vec::new();
        for (kind, name) in [
            (ArtifactKind::ReferenceCdna, "transcriptome.fa"),
            (ArtifactKind::ReferenceGtf, "annotations.gtf"),
            (ArtifactKind::ReferenceIndex, "kallisto.index"),
            (ArtifactKind::ReferenceTx2Gene, "tx2gene.tsv"),
            (ArtifactKind::ReferenceGeneAnnotation, "gene_annotation.tsv"),
            (ArtifactKind::Manifest, "manifest.json"),
        ] {
            let path = generation.head().payload_path.join(name);
            fs::write(&path, name.as_bytes())?;
            outputs.push((kind, path));
        }
        let resources = ExecutionResources::open(
            &config.resources,
            ReservationOwner {
                project_root: fs::canonicalize(root.path())?,
                attempt_id: lease.attempt_id().into(),
                stage: "refs".into(),
                run_accession: None,
            },
        )?;
        let build = resources.reserve(
            "build",
            ResourceRequest {
                cpu_threads: 1,
                memory_bytes: 128 * MIB,
                disks: vec![DiskRequest {
                    path: paths.root.clone(),
                    bytes: 128 * MIB,
                }],
            },
            &|| db.check_job(),
        )?;
        Ok(Self {
            parent,
            db,
            paths,
            config,
            generation,
            resources,
            build: Some(build),
            outputs,
            prior,
            _lease: lease,
            _root: root,
        })
    }
    fn competing(&self) -> Result<ResourceReservation> {
        let owner = ReservationOwner {
            project_root: fs::canonicalize(&self.paths.root)?,
            attempt_id: "foreign".into(),
            stage: "foreign".into(),
            run_accession: None,
        };
        match self.resources.pool().try_reserve(
            PoolLimits {
                cpu_threads: 1,
                memory_bytes: 768 * MIB,
                disk_headroom_bytes: 0,
            },
            owner,
            ResourceRequest {
                cpu_threads: 0,
                memory_bytes: 640 * MIB,
                disks: vec![],
            },
        )? {
            Admission::Granted(work) => Ok(work),
            Admission::Wait(wait) => bail!("unexpected competing fixture wait: {wait:?}"),
        }
    }
    fn prior_intact(&self) -> Result<()> {
        assert_eq!(
            self.parent
                .generation_head(OutputGroup::Refs, "fixture")?
                .as_ref(),
            Some(&self.prior)
        );
        assert!(self.parent.verify_generation_head(&self.prior)?);
        Ok(())
    }
}

#[test]
fn full_reference_capacity_wait_keeps_only_control_and_revalidates_payload_placement_or_cancellation()
-> Result<()> {
    for mode in [
        "release",
        "cancel",
        "bytes",
        "inode",
        "destination",
        "settings",
    ] {
        let mut f = Fixture::new(true)?;
        let store = SharedStore::open(Path::new(&f.config.storage.shared_root))?;
        let blocker = RefCell::new(Some(f.competing()?));
        let seen = Cell::new(false);
        let pool = f.resources.pool().clone();
        let attempt = f._lease.attempt_id().to_owned();
        let changed = f.outputs[0].1.clone();
        let before = fs::read(&changed)?;
        let check = || -> Result<()> {
            f.db.check_job()?;
            let snapshot = pool.snapshot()?;
            let own = snapshot
                .reservations
                .iter()
                .filter(|r| r.owner.attempt_id == attempt)
                .collect::<Vec<_>>();
            let waiting = f.db.list_events(10)?.iter().any(|e| {
                e.message == "reference publication waiting" && e.context["resource"] == "capacity"
            });
            if !seen.get() && waiting && own.len() == 1 && own[0].requested.cpu_threads == 0 {
                seen.set(true);
                assert!(own[0].requested.memory_bytes < 8 * MIB);
                assert!(own[0].requested.disks.iter().map(|d| d.bytes).sum::<u64>() <= 256 * 1024);
                match mode {
                    "cancel" => bail!("cancelled during actual reference capacity wait"),
                    "bytes" => fs::write(&changed, b"changed content")?,
                    "inode" => {
                        fs::rename(&changed, f.paths.root.join("saved-current-payload"))?;
                        fs::write(&changed, &before)?;
                    }
                    "destination" => {
                        fs::rename(store.root(), f.paths.root.join("saved-store"))?;
                        fs::create_dir(store.root())?;
                    }
                    "settings" => {
                        let mut config = f.config.clone();
                        config.storage.shared_root =
                            f.paths.root.join("other-store").display().to_string();
                        config.save(&f.paths.config_path)?;
                        f.parent.set_project_config(&config)?;
                    }
                    _ => {}
                }
                drop(blocker.borrow_mut().take());
            }
            Ok(())
        };
        let build = f.build.take().unwrap();
        let result = prepare(
            &f.db,
            &mut f.generation,
            &f.paths,
            &f.config,
            crate::payload_publication::Payload {
                outputs: &f.outputs,
                resources: &f.resources,
                claims: vec![build],
                control_bytes: 4 * MIB,
            },
            &check,
            &|_| Ok(()),
        );
        assert!(seen.get(), "fixture missed actual wait: {mode}");
        if mode == "release" {
            drop(result?);
        } else {
            assert!(result.is_err(), "{mode} escaped readmission checks");
        }
        f.prior_intact()?;
        if mode == "release" {
            let own = pool
                .snapshot()?
                .reservations
                .into_iter()
                .filter(|r| r.owner.attempt_id == attempt)
                .collect::<Vec<_>>();
            assert_eq!(
                own.len(),
                1,
                "the uncommitted generation must retain its publication allowance"
            );
            assert_eq!(own[0].requested.cpu_threads, 1);
        }
        drop(f.generation);
        assert!(
            pool.snapshot()?
                .reservations
                .iter()
                .all(|r| r.owner.attempt_id != attempt)
        );
        assert!(!f.paths.root.join("other-store").exists());
        if !matches!(mode, "bytes" | "inode") {
            assert_eq!(fs::read(&changed)?, before);
        }
    }
    Ok(())
}

#[test]
fn busy_reference_blob_releases_full_work_before_wait_and_never_partially_replaces_local_files()
-> Result<()> {
    for cancel in [false, true] {
        let mut f = Fixture::new(true)?;
        let store = SharedStore::open(Path::new(&f.config.storage.shared_root))?;
        let views = views::Views::capture(&f.outputs, &|| Ok(()))?;
        let mut candidates = f
            .outputs
            .iter()
            .filter(|(kind, _)| *kind != ArtifactKind::Manifest)
            .map(|(_, path)| ManifestArtifact::snapshot("FIXTURE", path))
            .collect::<Result<Vec<_>>>()?;
        candidates.sort_by(|a, b| a.checksum.cmp(&b.checksum));
        let held = candidates.last().unwrap();
        let held = RefCell::new(Some(store.prepare(
            &f.db,
            Path::new(&held.path),
            &held.checksum,
            held.bytes,
        )?));
        let identities = f
            .outputs
            .iter()
            .map(|(_, p)| Ok((p.clone(), locations::Identity::capture(p, false)?)))
            .collect::<Result<Vec<_>>>()?;
        let attempt = f._lease.attempt_id().to_owned();
        let pool = f.resources.pool().clone();
        let full = Cell::new(false);
        let waited = Cell::new(false);
        let check = || -> Result<()> {
            f.db.check_job()?;
            let snapshot = pool.snapshot()?;
            let own = snapshot
                .reservations
                .iter()
                .filter(|r| r.owner.attempt_id == attempt)
                .collect::<Vec<_>>();
            let waiting = f.db.list_events(10)?.iter().any(|e| {
                e.message == "reference publication waiting" && e.context["resource"] == "blob"
            });
            if full.get()
                && waiting
                && !waited.get()
                && own.len() == 1
                && own[0].requested.cpu_threads == 0
            {
                waited.set(true);
                assert!(own[0].requested.memory_bytes < 8 * MIB);
                for (path, id) in &identities {
                    assert_eq!(locations::Identity::capture(path, false)?, *id);
                }
                if cancel {
                    bail!("cancelled during actual reference blob wait");
                }
                drop(held.borrow_mut().take());
            }
            Ok(())
        };
        let build = f.build.take().unwrap();
        let result = prepare(
            &f.db,
            &mut f.generation,
            &f.paths,
            &f.config,
            crate::payload_publication::Payload {
                outputs: &f.outputs,
                resources: &f.resources,
                claims: vec![build],
                control_bytes: 4 * MIB,
            },
            &check,
            &|_| {
                full.set(true);
                Ok(())
            },
        );
        assert!(waited.get());
        if cancel {
            assert!(result.is_err());
            assert_eq!(views::Views::capture(&f.outputs, &|| Ok(()))?, views);
        } else {
            drop(result?);
        }
        f.prior_intact()?;
        if !cancel {
            let own = pool
                .snapshot()?
                .reservations
                .into_iter()
                .filter(|r| r.owner.attempt_id == attempt)
                .collect::<Vec<_>>();
            assert_eq!(
                own.len(),
                1,
                "the uncommitted generation must retain its publication allowance"
            );
            assert_eq!(own[0].requested.cpu_threads, 1);
        }
        drop(f.generation);
        assert!(
            pool.snapshot()?
                .reservations
                .iter()
                .all(|r| r.owner.attempt_id != attempt)
        );
    }
    Ok(())
}

#[test]
fn capacity_then_blob_wait_uses_one_budget_and_preserves_prior_reference() -> Result<()> {
    let mut f = Fixture::with_timeout(true, 2)?;
    let store = SharedStore::open(Path::new(&f.config.storage.shared_root))?;
    let source = &f.outputs[0].1;
    let file = ManifestArtifact::snapshot("FIXTURE", source)?;
    let _held = store.prepare(&f.db, source, &file.checksum, file.bytes)?;
    let blocker = RefCell::new(Some(f.competing()?));
    let attempt = f._lease.attempt_id().to_owned();
    let pool = f.resources.pool().clone();
    let zero_start = Cell::new(None::<Instant>);
    let zero_total = Cell::new(Duration::ZERO);
    let capacity_start = Cell::new(None::<Instant>);
    let released = Cell::new(false);
    let blob_wait = Cell::new(false);
    let originals = f
        .outputs
        .iter()
        .map(|(_, p)| ManifestArtifact::snapshot("FIXTURE", p))
        .collect::<Result<Vec<_>>>()?;
    let check = || -> Result<()> {
        f.db.check_job()?;
        let snapshot = pool.snapshot()?;
        let own = snapshot
            .reservations
            .iter()
            .filter(|r| r.owner.attempt_id == attempt)
            .collect::<Vec<_>>();
        if own.len() == 1 && own[0].requested.cpu_threads == 0 {
            if zero_start.get().is_none() {
                zero_start.set(Some(Instant::now()));
            }
        } else if let Some(start) = zero_start.take() {
            zero_total.set(zero_total.get() + start.elapsed());
        }
        let events = f.db.list_events(10)?;
        if events.iter().any(|e| {
            e.message == "reference publication waiting" && e.context["resource"] == "capacity"
        }) {
            let start = capacity_start.get().unwrap_or_else(|| {
                let start = Instant::now();
                capacity_start.set(Some(start));
                start
            });
            if !released.get() && start.elapsed() >= Duration::from_millis(1200) {
                released.set(true);
                drop(blocker.borrow_mut().take());
            }
        }
        if events.iter().any(|e| {
            e.message == "reference publication waiting" && e.context["resource"] == "blob"
        }) {
            blob_wait.set(true);
        }
        Ok(())
    };
    let build = f.build.take().unwrap();
    let error = prepare(
        &f.db,
        &mut f.generation,
        &f.paths,
        &f.config,
        crate::payload_publication::Payload {
            outputs: &f.outputs,
            resources: &f.resources,
            claims: vec![build],
            control_bytes: 4 * MIB,
        },
        &check,
        &|_| Ok(()),
    )
    .err()
    .expect("held blob must exhaust the same wait budget");
    if let Some(start) = zero_start.take() {
        zero_total.set(zero_total.get() + start.elapsed());
    }
    assert!(
        released.get() && blob_wait.get(),
        "both actual waiting phases must be reached"
    );
    assert!(format!("{error:#}").contains("wait budget"), "{error:#}");
    assert!(
        zero_total.get() < Duration::from_millis(2800),
        "zero-CPU waiting reset between phases: {:?}",
        zero_total.get()
    );
    for file in originals {
        assert!(file.matches_file()?);
    }
    assert_eq!(
        store.status()?.len(),
        1,
        "busy batch cannot create earlier incoming blobs"
    );
    f.prior_intact()?;
    assert!(
        pool.snapshot()?
            .reservations
            .iter()
            .all(|r| r.owner.attempt_id != attempt)
    );
    Ok(())
}
