//! Reference and input publication share these ownership fixtures. Native
//! end-to-end tests also exercise the producer formats and numerical results.
use super::*;
use crate::test_resources;
use rnaa_storage::{
    LibraryLayout, ProjectConfig, RunRecord, RunState,
    error::{Condition, condition},
    fingerprint::StageRequest,
    jobs::{JobLease, JobOutcome},
};
use std::{
    os::unix::fs::MetadataExt,
    sync::{
        Mutex,
        atomic::{AtomicBool, Ordering},
    },
};
// Borrow fixture fields individually so wait probes can observe the catalog
// and paths while preparation mutates the generation and takes its claim.
macro_rules! prepare_fixture {
    ($fixture:ident, $fence:expr, $validate:expr) => {
        prepare(
            &$fixture.db,
            &mut $fixture.generation,
            &$fixture.paths,
            &$fixture.config.storage.shared_root,
            Payload {
                outputs: &$fixture.outputs,
                resources: &$fixture.resources,
                claims: vec![$fixture.initial.take().unwrap()],
                control_bytes: MIB,
                source_verification_bytes: 0,
            },
            $fence,
            $validate,
        )
    };
}
mod waits;
const MIB: u64 = 1024 * 1024;

#[test]
fn payload_read_rejects_a_destination_replaced_after_its_last_poll() -> Result<()> {
    for check_now in [false, true] {
        let root = tempfile::tempdir()?;
        let path = root.path().join("payload");
        fs::create_dir(&path)?;
        let location = locations::Location::capture(&path)?;
        let authority = PublicationAuthority {
            fence: &Fence::never(),
            locations: &[&location],
        };
        let error = authority
            .with_read_fence(|fence| {
                fence.poll()?;
                fs::rename(&path, root.path().join("previous"))?;
                fs::create_dir(&path)?;
                if check_now {
                    let error = fence
                        .check_now()
                        .expect_err("forced check must reach the directory");
                    assert_eq!(condition(&error), Some(Condition::InputChanged));
                }
                Ok(())
            })
            .unwrap_err();
        assert_eq!(condition(&error), Some(Condition::InputChanged));
    }
    Ok(())
}

struct Fixture {
    _root: tempfile::TempDir,
    parent: Database,
    db: Database,
    paths: ProjectPaths,
    config: ProjectConfig,
    generation: Generation,
    resources: ExecutionResources,
    initial: Option<ResourceReservation>,
    outputs: Vec<ManifestArtifact>,
    lease: JobLease,
    request: StageRequest<()>,
    prior: Option<GenerationHead>,
}
impl Fixture {
    fn new(group: OutputGroup, kinds: &[ArtifactKind], aliases: bool) -> Result<Self> {
        Self::with_wait_seconds(group, kinds, aliases, 2)
    }

    fn with_wait_seconds(
        group: OutputGroup,
        kinds: &[ArtifactKind],
        aliases: bool,
        wait_seconds: u64,
    ) -> Result<Self> {
        let root = tempfile::tempdir()?;
        let paths = ProjectPaths::new(root.path());
        paths.ensure_layout()?;
        let mut config = ProjectConfig::default();
        config.storage.shared_root = root.path().join("store").display().to_string();
        config.resources = test_resources::config(root.path(), 1, 768, wait_seconds);
        config.save(&paths.config_path)?;
        let parent = Database::create(root.path(), &config)?;
        let prior = if group == OutputGroup::Refs {
            Some(prior_reference(&parent)?)
        } else {
            parent.upsert_run(&fixture_run(&parent, "RUN"))?;
            None
        };
        let lease = fixture_job(&parent, group, "RUN")?;
        let db = lease.database();
        let request = StageRequest::new(group.as_str(), 1, ());
        db.set_job_request(&request.digest()?)?;
        let generation = Generation::begin(&db, group)?;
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
            outputs.push(ManifestArtifact::snapshot(kind.as_str(), &path)?);
        }
        let resources = ExecutionResources::open(
            &config.resources,
            test_resources::owner(
                fs::canonicalize(&paths.root)?,
                group.as_str(),
                lease.attempt_id(),
                (group != OutputGroup::Refs).then_some("RUN"),
            ),
        )?;
        let initial_memory = if group == OutputGroup::Download {
            GenerationMetadataPlan::DOWNLOAD_PROCESS_MEMORY_BYTES
        } else {
            GenerationMetadataPlan::PROCESS_MEMORY_BYTES
        };
        let initial = resources.reserve(
            "inspection",
            ResourceRequest::on_disk(1, initial_memory, paths.root.clone(), 32 * MIB),
            &db.job_fence(),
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
            request,
            prior,
        })
    }

    fn prior_intact(&self) -> Result<()> {
        assert_eq!(
            self.parent.generation_heads()?.as_slice(),
            self.prior.as_slice()
        );
        if let Some(prior) = &self.prior {
            assert!(self.parent.verify_generation_head(prior)?);
        }
        Ok(())
    }

    fn prepare(&mut self) -> Result<Prepared> {
        prepare_fixture!(
            self,
            &Fence::from_env(&|| self.db.check_job_now()),
            &|_, _| Ok(())
        )
    }

    fn assert_generation_owns_work(&self) -> Result<()> {
        let reservations = self.resources.pool().snapshot()?.reservations;
        assert_eq!(reservations.len(), 1);
        assert_eq!(reservations[0].owner.attempt_id, self.lease.attempt_id());
        assert_eq!(reservations[0].requested.cpu_threads, 1);
        Ok(())
    }

    fn competing(&self) -> Result<ResourceReservation> {
        let limits = self.resources.limits();
        let initial = self.initial.as_ref().context("missing producer claim")?;
        match self.resources.pool().try_reserve(
            limits,
            test_resources::owner(
                fs::canonicalize(&self.paths.root)?,
                "foreign",
                "competing",
                None,
            ),
            ResourceRequest::compute(
                0,
                limits.memory_bytes - initial.snapshot().requested.memory_bytes,
            ),
        )? {
            Admission::Granted(work) => Ok(work),
            Admission::Wait(reason) => bail!("unexpected initial fixture wait: {reason:?}"),
        }
    }
}

fn fixture_run(parent: &Database, run: &str) -> RunRecord {
    RunRecord {
        study_accession: "protocol".into(),
        ..crate::test_support::run_record(
            parent.project_id(),
            run,
            LibraryLayout::Paired,
            RunState::Verified,
        )
    }
}

fn fixture_job(db: &Database, group: OutputGroup, subject: &str) -> Result<JobLease> {
    let claimed = if group == OutputGroup::Refs {
        JobLease::try_acquire_reference(db, subject)?
    } else {
        JobLease::try_acquire(
            db,
            group.as_str().parse()?,
            Some(subject),
            &[RunState::Verified],
        )?
    };
    claimed.context("missing publication fixture lease")
}

fn prior_reference(db: &Database) -> Result<GenerationHead> {
    let lease = fixture_job(db, OutputGroup::Refs, "RUN")?;
    let owned = lease.database();
    let digest = "a".repeat(64);
    owned.set_job_request(&digest)?;
    let mut generation = Generation::begin(&owned, OutputGroup::Refs)?;
    let path = generation.head().payload_path.join("manifest.json");
    fs::write(&path, b"previous immutable reference")?;
    let record = ArtifactRecord::local(
        db.project_id(),
        None,
        ArtifactKind::Manifest,
        ManifestArtifact::snapshot("MANIFEST", &path)?,
    );
    generation.seal(&[path], &digest)?;
    generation.commit(&[record], |_| Ok(()))?;
    lease.finish_and_release(JobOutcome::Succeeded, None)?;
    Ok(generation.head().clone())
}

const REFERENCE_ROLES: &[ArtifactKind] = &[
    ArtifactKind::ReferenceCdna,
    ArtifactKind::ReferenceGtf,
    ArtifactKind::ReferenceIndex,
    ArtifactKind::ReferenceTx2Gene,
    ArtifactKind::ReferenceGeneAnnotation,
];

fn cases() -> Vec<(OutputGroup, Vec<ArtifactKind>)> {
    use ArtifactKind::*;
    vec![
        (OutputGroup::Refs, REFERENCE_ROLES.to_vec()),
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
fn typed_payloads_keep_alias_owners_private_metadata_and_capacity_through_commit() -> Result<()> {
    for (group, kinds) in cases() {
        let mut f = Fixture::new(group, &kinds, true)?;
        let prepared = f.prepare()?;
        assert!(
            prepared.validate_registration(&f.parent).is_err(),
            "unowned callbacks cannot register blobs"
        );
        if group != OutputGroup::Refs {
            f.parent.upsert_run(&fixture_run(&f.parent, "OTHER"))?;
        }
        let other_lease = fixture_job(&f.parent, group, "OTHER")?;
        assert!(
            prepared
                .validate_registration(&other_lease.database())
                .is_err(),
            "another live writer in this project cannot register the prepared blobs"
        );
        other_lease.finish_and_release(JobOutcome::Failed, None)?;
        let foreign = tempfile::tempdir()?;
        let other = Database::create(foreign.path(), &ProjectConfig::default())?;
        assert!(prepared.validate_registration(&other).is_err());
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
        prepared.commit(
            lifecycle::Publication::new(&mut f.generation, &f.request, &[]),
            &f.db.job_fence(),
            |_| Ok(()),
            |_, ()| Ok(()),
        )?;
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
        let collected = store.gc(rnaa_storage::shared_store::GcOptions {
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
        assert!(f.prepare().is_err());
        assert!(!Path::new(&f.config.storage.shared_root).exists());
        assert!(f.parent.generation_heads()?.is_empty());
        assert!(f.resources.pool().snapshot()?.reservations.is_empty());
    }
    Ok(())
}

#[test]
fn payload_view_fallback_needs_complete_memory_and_both_disk_promises() -> Result<()> {
    for (group, kinds) in cases() {
        for short in ["memory", "local", "shared"] {
            let mut f = Fixture::new(group, &kinds, false)?;
            let store = SharedStore::open(Path::new(&f.config.storage.shared_root))?;
            let fence = Fence::never();
            let authority = PublicationAuthority {
                fence: &fence,
                locations: &[],
            };
            let contract = Contract::new(group)?;
            let plan = views::Views::capture(contract, &f.outputs, &authority)?;
            drop(f.initial.take());
            let mut request = ResourceRequest::new(
                1,
                plan.budget.memory_bytes,
                plan.budget
                    .disk_requests(&f.paths.root, store.root())
                    .into(),
            );
            match short {
                "memory" => request.memory_bytes -= 1,
                "local" => request.disks[0].bytes -= 1,
                _ => request.disks[1].bytes -= 1,
            }
            let work = f.resources.reserve(
                "short",
                request,
                &rnaa_storage::Fence::from_env(&|| f.db.check_job_now()),
            )?;
            assert!(
                plan.prepare(&f.db, &store, &work, &mut [], &authority, &|| Ok(()))
                    .is_err()
            );
            assert!(
                store.status()?.is_empty(),
                "a one-byte-short {short} promise wrote shared data"
            );
            assert_eq!(
                views::Views::capture(contract, &f.outputs, &authority)?,
                plan
            );
            f.prior_intact()?;
            drop(work);
            assert!(f.resources.pool().snapshot()?.reservations.is_empty());
        }
    }
    Ok(())
}
