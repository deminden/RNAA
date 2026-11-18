//! Typed ownership protocol fixtures. Native FASTQ/CLI qualifications separately
//! exercise real formats, producer manifests, QC and numerical results.
use super::*;
use rnaa_core::{
    LibraryLayout, RunRecord, RunState,
    jobs::{JobLease, JobOutcome},
    resources::{PoolLimits, ReservationOwner},
};
use std::{
    cell::{Cell, RefCell},
    os::unix::fs::MetadataExt,
};
mod waits;
const MIB: u64 = 1024 * 1024;

struct Fixture {
    _root: tempfile::TempDir,
    parent: Database,
    db: Database,
    paths: ProjectPaths,
    config: ProjectConfig,
    generation: Generation,
    resources: ExecutionResources,
    initial: Option<ResourceReservation>,
    outputs: Vec<(ArtifactKind, PathBuf)>,
    lease: JobLease,
}
impl Fixture {
    fn new(group: OutputGroup, kinds: &[ArtifactKind], aliases: bool) -> Result<Self> {
        let root = tempfile::tempdir()?;
        let paths = ProjectPaths::new(root.path());
        paths.ensure_layout()?;
        let mut config = ProjectConfig::default();
        config.storage.shared_root = root.path().join("store").display().to_string();
        config.resources = rnaa_core::resources::ResourceConfig {
            pool_root: root.path().join("pool").display().to_string(),
            cpu_threads: 1,
            memory_mb: 768,
            disk_headroom_mb: 0,
            wait_seconds: 2,
        };
        config.save(&paths.config_path)?;
        let parent = Database::create(root.path(), &config)?;
        parent.upsert_run(&RunRecord {
            project_id: parent.project_id().into(),
            study_accession: "protocol".into(),
            source_study_accession: None,
            run_accession: "RUN".into(),
            sample_accession: None,
            experiment_accession: None,
            library_layout: LibraryLayout::Paired,
            instrument_platform: None,
            instrument_model: None,
            remote_files: vec![],
            metadata: Default::default(),
            state: RunState::Verified,
            last_error: None,
            updated_at: now_rfc3339(),
        })?;
        let lease = JobLease::try_acquire(
            &parent,
            rnaa_core::jobs::JobStage::parse(group.as_str()).unwrap(),
            Some("RUN"),
            &[RunState::Verified],
        )?
        .unwrap();
        let db = lease.database();
        db.set_job_request(&"a".repeat(64))?;
        let generation = Generation::begin(&db, group, group.as_str())?;
        let mut outputs = Vec::new();
        for kind in kinds
            .iter()
            .copied()
            .chain(std::iter::once(ArtifactKind::Manifest))
            .chain((group == OutputGroup::Preprocess).then_some(ArtifactKind::PreprocessReport))
        {
            let path = generation.head().payload_path.join(kind.as_str());
            fs::write(
                &path,
                if aliases {
                    b"shared role bytes"
                } else {
                    kind.as_str().as_bytes()
                },
            )?;
            outputs.push((kind, path));
        }
        let resources = ExecutionResources::open(
            &config.resources,
            ReservationOwner {
                project_root: fs::canonicalize(&paths.root)?,
                attempt_id: lease.attempt_id().into(),
                stage: group.as_str().into(),
                run_accession: Some("RUN".into()),
            },
        )?;
        let initial = resources.reserve(
            "inspection",
            ResourceRequest {
                cpu_threads: 1,
                memory_bytes: 64 * MIB,
                disks: vec![DiskRequest {
                    path: paths.root.clone(),
                    bytes: 32 * MIB,
                }],
            },
            &|| db.check_job(),
        )?;
        Ok(Self {
            _root: root,
            parent,
            db,
            paths,
            config,
            generation,
            resources,
            initial: Some(initial),
            outputs,
            lease,
        })
    }
    fn competing(&self) -> Result<ResourceReservation> {
        match self.resources.pool().try_reserve(
            PoolLimits {
                cpu_threads: 1,
                memory_bytes: 768 * MIB,
                disk_headroom_bytes: 0,
            },
            ReservationOwner {
                project_root: fs::canonicalize(&self.paths.root)?,
                attempt_id: "competing".into(),
                stage: "foreign".into(),
                run_accession: None,
            },
            ResourceRequest {
                memory_bytes: 704 * MIB,
                ..Default::default()
            },
        )? {
            Admission::Granted(work) => Ok(work),
            Admission::Wait(reason) => bail!("unexpected initial fixture wait: {reason:?}"),
        }
    }
}
fn cases() -> Vec<(OutputGroup, Vec<ArtifactKind>)> {
    use ArtifactKind::*;
    vec![
        (OutputGroup::Download, vec![FastqSingle]),
        (OutputGroup::Download, vec![Sra]),
        (OutputGroup::Extract, vec![FastqR1, FastqR2]),
        (
            OutputGroup::Preprocess,
            vec![FastqTrimmedR1, FastqTrimmedR2],
        ),
    ]
}

#[test]
fn typed_inputs_keep_alias_owners_private_metadata_and_capacity_through_commit() -> Result<()> {
    for (group, kinds) in cases() {
        let mut f = Fixture::new(group, &kinds, true)?;
        let initial = f.initial.take().unwrap();
        let prepared = prepare(
            &f.db,
            &mut f.generation,
            &f.paths,
            &f.config,
            crate::payload_publication::Payload {
                outputs: &f.outputs,
                resources: &f.resources,
                claims: vec![initial],
                control_bytes: MIB,
            },
            &|| f.db.check_job(),
            &|_, _| Ok(()),
        )?;
        assert!(
            prepared.register(&f.parent).is_err(),
            "unowned callbacks cannot register blobs"
        );
        let mut other_run = f.parent.get_run("RUN")?.unwrap();
        other_run.run_accession = "OTHER".into();
        other_run.state = RunState::Verified;
        f.parent.upsert_run(&other_run)?;
        let other_lease = JobLease::try_acquire(
            &f.parent,
            rnaa_core::jobs::JobStage::parse(group.as_str()).unwrap(),
            Some("OTHER"),
            &[RunState::Verified],
        )?
        .unwrap();
        assert!(
            prepared.register(&other_lease.database()).is_err(),
            "another live writer in this project cannot register the prepared blobs"
        );
        other_lease.finish_and_release(JobOutcome::Failed, None)?;
        let foreign = tempfile::tempdir()?;
        let other = Database::create(foreign.path(), &ProjectConfig::default())?;
        assert!(prepared.register(&other).is_err());
        let store = SharedStore::open(Path::new(&f.config.storage.shared_root))?;
        let status = store.status()?;
        assert_eq!(status.len(), 1);
        assert_eq!(status[0].owners, kinds.len() as u64);
        let mut inodes = std::collections::BTreeSet::new();
        for record in &prepared.records {
            let metadata = Path::new(&record.path).metadata()?;
            if kinds.contains(&record.kind) {
                let blob = Path::new(record.shared_path.as_deref().unwrap()).metadata()?;
                assert!(metadata.permissions().readonly() && blob.permissions().readonly());
                assert_eq!((metadata.nlink(), blob.nlink()), (1, 1));
                assert_ne!((metadata.dev(), metadata.ino()), (blob.dev(), blob.ino()));
                assert!(inodes.insert((metadata.dev(), metadata.ino())));
            } else {
                assert!(record.blob_id.is_none() && record.shared_path.is_none());
                assert!(!metadata.permissions().readonly());
                assert_eq!(fs::read(&record.path)?, b"shared role bytes");
            }
        }
        f.generation.seal(
            &f.outputs.iter().map(|(_, p)| p.clone()).collect::<Vec<_>>(),
            &"a".repeat(64),
        )?;
        f.generation.commit_prepared(
            &prepared.records,
            |db| prepared.register(db),
            |_| prepared.validate(),
        )?;
        prepared.finish()?;
        let head = f.generation.head().clone();
        f.lease.finish_and_release(JobOutcome::Succeeded, None)?;
        assert!(f.parent.verify_generation_head(&head)?);
        drop(prepared);
        assert!(
            f.resources
                .pool()
                .snapshot()?
                .reservations
                .iter()
                .any(|r| r.owner.attempt_id == head.attempt_id),
            "the generation retains final metadata capacity after auxiliary guards drop"
        );
        drop(f.generation);
        assert!(f.resources.pool().snapshot()?.reservations.is_empty());
        let collected = store.gc(rnaa_core::shared_store::GcOptions {
            apply: true,
            purge_expired: true,
            trash_days: 0,
        })?;
        assert!(
            collected.errors.is_empty()
                && collected.entries.iter().all(|e| e.action == "held_owned")
        );
    }
    Ok(())
}

#[test]
fn incomplete_or_foreign_input_roles_fail_before_any_shared_store_is_created() -> Result<()> {
    for (group, kinds) in [
        (OutputGroup::Extract, vec![ArtifactKind::FastqR1]),
        (
            OutputGroup::Download,
            vec![ArtifactKind::Sra, ArtifactKind::FastqSingle],
        ),
        (OutputGroup::Preprocess, vec![ArtifactKind::FastqTrimmedR1]),
        (OutputGroup::Download, vec![ArtifactKind::Counts]),
    ] {
        let mut f = Fixture::new(group, &kinds, false)?;
        let initial = f.initial.take().unwrap();
        assert!(
            prepare(
                &f.db,
                &mut f.generation,
                &f.paths,
                &f.config,
                crate::payload_publication::Payload {
                    outputs: &f.outputs,
                    resources: &f.resources,
                    claims: vec![initial],
                    control_bytes: MIB,
                },
                &|| f.db.check_job(),
                &|_, _| Ok(()),
            )
            .is_err()
        );
        assert!(!Path::new(&f.config.storage.shared_root).exists());
        assert!(f.parent.generation_heads()?.is_empty());
        assert!(f.resources.pool().snapshot()?.reservations.is_empty());
    }
    Ok(())
}

#[test]
fn input_view_fallback_needs_complete_memory_and_both_disk_promises() -> Result<()> {
    for (group, kinds) in cases() {
        for short in ["memory", "local", "shared"] {
            let mut f = Fixture::new(group, &kinds, false)?;
            let store = SharedStore::open(Path::new(&f.config.storage.shared_root))?;
            let plan = views::Views::capture_for(group, &f.outputs, &|| Ok(()))?;
            let before = f
                .outputs
                .iter()
                .map(|(kind, path)| ManifestArtifact::snapshot(kind.as_str(), path))
                .collect::<Result<Vec<_>>>()?;
            drop(f.initial.take());
            let mut request = ResourceRequest {
                cpu_threads: 1,
                memory_bytes: plan.memory_bytes,
                disks: vec![
                    DiskRequest {
                        path: f.paths.root.clone(),
                        bytes: plan.local_bytes,
                    },
                    DiskRequest {
                        path: store.root().into(),
                        bytes: plan.shared_bytes,
                    },
                ],
            };
            match short {
                "memory" => request.memory_bytes -= 1,
                "local" => request.disks[0].bytes -= 1,
                _ => request.disks[1].bytes -= 1,
            }
            let work = f
                .resources
                .reserve("short", request, &|| f.db.check_job())?;
            assert!(
                plan.prepare(&f.db, &store, &work, &mut [], &|| Ok(()), &|| Ok(()))
                    .is_err()
            );
            assert!(
                store.status()?.is_empty(),
                "a one-byte-short {short} promise wrote shared data"
            );
            for file in &before {
                assert!(file.matches_file()?);
            }
            drop(work);
            assert!(f.resources.pool().snapshot()?.reservations.is_empty());
        }
    }
    Ok(())
}
