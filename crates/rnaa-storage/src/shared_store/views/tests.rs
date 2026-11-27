use super::*;
use crate::error::{Condition, condition};
use crate::{
    ProjectConfig,
    fingerprint::StageRequest,
    generations::{Generation, OutputGroup, make_payload_writable},
    jobs::{JobLease, JobStage},
    resources::{
        DiskRequest, ExecutionResources, ReservationOwner, ResourceConfig, ResourceRequest,
    },
    state::RunState,
};

struct Fixture {
    generation: Generation,
    db: Database,
    resources: ExecutionResources,
    store: SharedStore,
    path: PathBuf,
    witness: ManifestArtifact,
    _lease: JobLease,
    _root: tempfile::TempDir,
}
impl Fixture {
    fn new() -> Result<Self> {
        Self::for_stage(JobStage::Normalize, OutputGroup::De, None)
    }

    fn for_stage(stage: JobStage, group: OutputGroup, run: Option<&str>) -> Result<Self> {
        let temp = tempfile::tempdir()?;
        let project = temp.path().join("project");
        fs::create_dir(&project)?;
        let project = fs::canonicalize(project)?;
        let db = Database::create(&project, &ProjectConfig::default())?;
        if let Some(run) = run {
            db.upsert_run(&crate::test_support::run_record(
                &db,
                run,
                RunState::Resolved,
            ))?;
        }
        let allowed = if run.is_some() {
            &[RunState::Resolved][..]
        } else {
            &[]
        };
        let lease = JobLease::try_acquire(&db, stage, run, allowed)?.context("lease")?;
        let db = lease.database();
        let request = StageRequest::new(stage.as_str(), 1, serde_json::json!({"view":"fixture"}));
        db.set_job_request(&request.digest()?)?;
        let generation = Generation::begin(&db, group)?;
        let path = generation.head().payload_path.join(if run.is_some() {
            "input.sra"
        } else {
            "matrix.h5"
        });
        fs::write(&path, b"stable numerical payload")?;
        let witness = ManifestArtifact::snapshot("MATRIX", &path)?;
        let resources = ExecutionResources::open(
            &ResourceConfig {
                pool_root: temp.path().join("pool").display().to_string(),
                cpu_threads: 1,
                memory_mb: 64,
                disk_headroom_mb: 0,
                wait_seconds: 1,
            },
            ReservationOwner::new(project, stage.as_str(), lease.attempt_id(), run),
        )?;
        let store = SharedStore::open(&temp.path().join("store"))?;
        Ok(Self {
            generation,
            db,
            resources,
            store,
            path,
            witness,
            _lease: lease,
            _root: temp,
        })
    }
    fn publication(&self) -> Result<BlobPublication> {
        self.store.prepare_fixture(
            &self.db,
            &self.path,
            &self.witness.checksum,
            self.witness.bytes,
        )
    }
    fn claim(&self) -> Result<crate::resources::ResourceReservation> {
        self.resources.reserve(
            "views",
            ResourceRequest::on_disk(
                1,
                VIEW_MEMORY_BYTES,
                self.path.parent().unwrap().into(),
                self.witness.bytes + VIEW_STAGING_BYTES,
            ),
            &crate::Fence::from_env(&|| self.db.check_job_now()),
        )
    }
}

#[cfg(target_os = "macos")]
#[test]
fn fresh_download_keeps_its_protected_file_and_refuses_changed_bytes() -> Result<()> {
    use std::os::unix::fs::PermissionsExt;

    for changed in [None, Some("download"), Some("blob")] {
        let mut fixture =
            Fixture::for_stage(JobStage::Download, OutputGroup::Download, Some("RUN1"))?;
        let expected = match crate::filesystem::type_name(&fixture.path).as_deref() {
            Some("apfs") => ViewMethod::Reflink,
            Some("hfs") => ViewMethod::Copy,
            _ => return Ok(()),
        };
        fs::set_permissions(&fixture.path, fs::Permissions::from_mode(0o400))?;
        fixture.witness = ManifestArtifact::snapshot("SRA", &fixture.path)?;
        let before = FileIdentity::of(&fixture.path.metadata()?);
        let published = fixture.publication()?;
        assert_eq!(published.reflink.is_some(), expected == ViewMethod::Reflink);
        let blob = Path::new(&published.record.storage_path);
        assert_ne!(before, FileIdentity::of(&blob.metadata()?));
        if let Some(side) = changed {
            let victim = if side == "download" {
                &fixture.path
            } else {
                blob
            };
            make_payload_writable(victim)?;
            fs::write(victim, vec![b'X'; fixture.witness.bytes as usize])?;
            fs::set_permissions(victim, fs::Permissions::from_mode(0o400))?;
        }
        let claim = fixture.claim()?;
        let result = published.materialize_view(&claim, ViewPolicy::PreferClone, &Fence::never());
        if changed.is_none() {
            assert_eq!(result?, expected);
            assert_eq!(FileIdentity::of(&fixture.path.metadata()?), before);
            assert_eq!(fs::read(&fixture.path)?, fs::read(blob)?);
        } else {
            assert_eq!(
                condition(&result.unwrap_err()),
                Some(Condition::InputChanged)
            );
        }
    }
    Ok(())
}

#[test]
fn nonblocking_publication_creates_no_owner_or_payload_when_blob_exclusion_is_busy() -> Result<()> {
    let f = Fixture::new()?;
    let held = f.store.lock(&f.witness.checksum, false)?.unwrap();
    let started = std::time::Instant::now();
    assert!(
        f.store
            .try_prepare_batch(&f.db, std::slice::from_ref(&f.witness), &Fence::never())?
            .is_none()
    );
    assert!(started.elapsed() < std::time::Duration::from_secs(1));
    assert!(f.store.status()?.is_empty());
    assert!(f.witness.matches_file()?);
    drop(held);
    let publications = f
        .store
        .try_prepare_batch(&f.db, std::slice::from_ref(&f.witness), &Fence::never())?
        .unwrap();
    assert_eq!(publications[0].record().checksum, f.witness.checksum);
    Ok(())
}

#[test]
fn complete_batch_exclusion_precedes_every_owner_and_copy_and_preserves_alias_owners() -> Result<()>
{
    let f = Fixture::new()?;
    let second = f.path.with_file_name("second.h5");
    let alias = f.path.with_file_name("alias.h5");
    fs::write(&second, b"different shared content")?;
    fs::write(&alias, fs::read(&f.path)?)?;
    let inputs = [
        f.witness.clone(),
        ManifestArtifact::snapshot("SECOND", &second)?,
        ManifestArtifact::snapshot("ALIAS", &alias)?,
    ];
    let last = inputs.iter().map(|f| f.checksum.as_str()).max().unwrap();
    let held = f.store.lock(last, false)?.unwrap();
    assert!(
        f.store
            .try_prepare_batch(&f.db, &inputs, &Fence::never())?
            .is_none()
    );
    let first = inputs.iter().map(|f| f.checksum.as_str()).min().unwrap();
    let probe = || {
        if f.store.lock(first, false)?.is_none() {
            return Err(Condition::Cancelled.into());
        }
        Ok(())
    };
    let error = f
        .store
        .prepare_batch_checked(&f.db, &inputs, &Fence::unthrottled(&probe))
        .err()
        .expect("cancelled batch returned a publication");
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    assert!(f.store.status()?.is_empty());
    assert_eq!(
        f.store
            .connection()?
            .query_row("SELECT COUNT(*) FROM owners", [], |r| r.get::<_, i64>(0))?,
        0
    );
    for input in &inputs {
        assert!(input.matches_file()?);
        assert!(!f.store.blob_path(&input.checksum)?.exists());
    }
    drop(held);
    let batch = f
        .store
        .prepare_batch_checked(&f.db, &inputs, &Fence::never())?;
    assert_eq!(batch.len(), 3);
    for (blob, input) in batch.iter().zip(&inputs) {
        assert_eq!(blob.record().checksum, input.checksum);
    }
    assert_eq!(f.store.status()?.len(), 2);
    assert_eq!(
        f.store
            .connection()?
            .query_row("SELECT COUNT(*) FROM owners", [], |r| r.get::<_, i64>(0))?,
        3
    );
    Ok(())
}

#[test]
fn native_clone_or_verified_copy_preserves_bytes_on_distinct_read_only_inodes() -> Result<()> {
    for policy in [ViewPolicy::PreferClone, ViewPolicy::Copy] {
        let fixture = Fixture::new()?;
        let publication = fixture.publication()?;
        let claim = fixture.claim()?;
        let method = publication.materialize_view(&claim, policy, &Fence::never())?;
        eprintln!("shared view policy={policy:?}, actual={method:?}");
        if policy == ViewPolicy::Copy {
            assert_eq!(method, ViewMethod::Copy);
        }
        assert!(fs::metadata(&fixture.path)?.permissions().readonly());
        assert!(
            fs::metadata(&publication.record.storage_path)?
                .permissions()
                .readonly()
        );
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            let a = fs::metadata(&fixture.path)?;
            let b = fs::metadata(&publication.record.storage_path)?;
            assert_ne!((a.dev(), a.ino()), (b.dev(), b.ino()));
            assert_eq!(a.nlink(), 1);
            assert_eq!(b.nlink(), 1);
        }
        assert_eq!(
            fs::metadata(&fixture.path)?.permissions(),
            fs::metadata(&publication.record.storage_path)?.permissions(),
            "copy fallback must preserve the blob's read permissions"
        );
        assert!(fixture.witness.matches_file()?);
        make_payload_writable(&fixture.path)?;
        fs::write(&fixture.path, b"changed private view")?;
        assert_eq!(
            fs::read(&publication.record.storage_path)?,
            b"stable numerical payload"
        );
    }
    Ok(())
}

#[test]
fn source_and_target_integrity_failures_do_not_replace_the_producer_output() -> Result<()> {
    for (source, policy) in [
        (false, ViewPolicy::PreferClone),
        (true, ViewPolicy::PreferClone),
        (true, ViewPolicy::Copy),
    ] {
        let fixture = Fixture::new()?;
        let publication = fixture.publication()?;
        let claim = fixture.claim()?;
        let changed = if source {
            Path::new(&publication.record.storage_path)
        } else {
            &fixture.path
        };
        let mut permissions = changed.metadata()?.permissions();
        make_payload_writable(changed)?;
        fs::write(changed, vec![b'X'; usize::try_from(fixture.witness.bytes)?])?;
        permissions.set_readonly(true);
        fs::set_permissions(changed, permissions)?;
        let before = fs::read(&fixture.path)?;
        let error = publication
            .materialize_view(&claim, policy, &Fence::never())
            .unwrap_err();
        assert_eq!(condition(&error), Some(Condition::InputChanged));
        assert_eq!(fs::read(&fixture.path)?, before);
    }
    Ok(())
}

#[test]
fn legacy_hardlinks_are_held_without_changing_external_permissions() -> Result<()> {
    let fixture = Fixture::new()?;
    let publication = fixture.publication()?;
    let claim = fixture.claim()?;
    let alias = fixture._root.path().join("legacy-alias");
    fs::hard_link(&publication.record.storage_path, &alias)?;
    let before = fs::metadata(&alias)?.permissions();
    let error = publication
        .materialize_view(&claim, ViewPolicy::Copy, &Fence::never())
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    assert_eq!(fs::metadata(&alias)?.permissions(), before);
    assert!(fixture.witness.matches_file()?);
    Ok(())
}

#[test]
fn cancelled_copy_drops_only_owned_staging_and_preserves_the_target() -> Result<()> {
    let fixture = Fixture::new()?;
    let publication = fixture.publication()?;
    let claim = fixture.claim()?;
    let staging = fixture.generation.head().payload_path.parent().unwrap();
    let before = fs::read_dir(staging)?.count();
    let probe = || {
        for entry in fs::read_dir(staging)? {
            if entry?
                .path()
                .join("payload")
                .metadata()
                .is_ok_and(|meta| meta.len() == fixture.witness.bytes)
            {
                return Err(
                    Condition::Cancelled.with_message("cancelled before replacing the view")
                );
            }
        }
        Ok(())
    };
    let fence = Fence::with_interval(&probe, Duration::from_secs(3600));
    fence.poll()?;
    let result = publication.materialize_view(&claim, ViewPolicy::Copy, &fence);
    assert_eq!(condition(&result.unwrap_err()), Some(Condition::Cancelled));
    assert_eq!(fs::read_dir(staging)?.count(), before);
    assert!(fixture.witness.matches_file()?);
    assert!(!fs::metadata(&fixture.path)?.permissions().readonly());
    Ok(())
}

#[test]
fn incomplete_or_foreign_allowances_fail_before_changing_any_permissions() -> Result<()> {
    for case in ["memory", "disk", "attempt", "cpu"] {
        let fixture = Fixture::new()?;
        let publication = fixture.publication()?;
        let resources = ExecutionResources::open(
            &ResourceConfig {
                pool_root: fixture._root.path().join("pool").display().to_string(),
                cpu_threads: 1,
                memory_mb: 64,
                disk_headroom_mb: 0,
                wait_seconds: 1,
            },
            ReservationOwner::new(
                fixture.db.path().parent().unwrap(),
                "normalize",
                if case == "attempt" {
                    "foreign-attempt"
                } else {
                    fixture._lease.attempt_id()
                },
                None,
            ),
        )?;
        let guard = resources.reserve(
            "incomplete",
            ResourceRequest::new(
                u64::from(case != "cpu"),
                if case == "memory" {
                    VIEW_MEMORY_BYTES - 1
                } else {
                    VIEW_MEMORY_BYTES
                },
                vec![DiskRequest::new(
                    fixture.path.parent().unwrap(),
                    fixture.witness.bytes + VIEW_STAGING_BYTES - u64::from(case == "disk"),
                )],
            ),
            &crate::Fence::never(),
        )?;
        let before = fs::metadata(&publication.record.storage_path)?.permissions();
        assert!(
            publication
                .materialize_view(&guard, ViewPolicy::Copy, &Fence::never())
                .is_err(),
            "{case}"
        );
        assert_eq!(
            fs::metadata(&publication.record.storage_path)?.permissions(),
            before
        );
        assert!(fixture.witness.matches_file()?);
    }
    Ok(())
}

#[test]
fn shared_final_phase_is_retained_until_source_and_generation_both_release_it() -> Result<()> {
    for release_source_first in [false, true] {
        let mut fixture = Fixture::new()?;
        let work = std::sync::Arc::new(fixture.claim()?);
        let limits = fixture.db.publication_metadata_plan()?.limits;
        fixture.generation.admit_publication(work.clone(), limits)?;
        let pool = fixture.resources.pool().clone();
        assert_eq!(pool.snapshot()?.reservations.len(), 1);
        if release_source_first {
            drop(work);
            assert_eq!(pool.snapshot()?.reservations.len(), 1);
            drop(fixture.generation);
        } else {
            drop(fixture.generation);
            assert_eq!(pool.snapshot()?.reservations.len(), 1);
            drop(work);
        }
        assert!(pool.snapshot()?.reservations.is_empty());
    }
    Ok(())
}

#[test]
fn copied_candidate_authenticates_the_blob_before_installing_the_view() -> Result<()> {
    let fixture = Fixture::new()?;
    let publication = fixture.publication()?;
    let source = fixture
        .witness
        .at_path(Path::new(&publication.record.storage_path));
    let permissions = fs::metadata(&source.path)?.permissions();
    make_payload_writable(Path::new(&source.path))?;
    fs::write(&source.path, vec![b'X'; usize::try_from(source.bytes)?])?;
    fs::set_permissions(&source.path, permissions)?;
    let staging = fixture.generation.head().payload_path.parent().unwrap();
    let error = io::materialize(
        &source,
        &fixture.witness,
        staging,
        ViewPolicy::Copy,
        &Fence::never(),
    )
    .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    assert_eq!(fs::read(&fixture.path)?, b"stable numerical payload");
    Ok(())
}

#[test]
fn view_materialization_detects_rewrites_to_producer_and_candidate() -> Result<()> {
    for rewrite_candidate in [false, true] {
        reject_rewrite_during_staging(rewrite_candidate)?;
    }
    Ok(())
}

fn reject_rewrite_during_staging(rewrite_candidate: bool) -> Result<()> {
    use std::sync::atomic::{AtomicBool, Ordering::Relaxed};
    let fixture = Fixture::new()?;
    let publication = fixture.publication()?;
    let source = fixture
        .witness
        .at_path(Path::new(&publication.record.storage_path));
    let staging = fixture.generation.head().payload_path.parent().unwrap();
    let changed = AtomicBool::new(false);
    let contents = vec![b'X'; usize::try_from(fixture.witness.bytes)?];
    let check = || {
        if !changed.load(Relaxed) {
            for entry in fs::read_dir(staging)? {
                let candidate = entry?.path().join("payload");
                if !candidate
                    .metadata()
                    .is_ok_and(|meta| meta.is_file() && meta.len() == fixture.witness.bytes)
                {
                    continue;
                }
                let victim = if rewrite_candidate {
                    &candidate
                } else {
                    &fixture.path
                };
                let permissions = victim.metadata()?.permissions();
                make_payload_writable(victim)?;
                fs::write(victim, &contents)?;
                fs::set_permissions(victim, permissions)?;
                changed.store(true, Relaxed);
                break;
            }
        }
        Ok(())
    };
    let result = io::materialize(
        &source,
        &fixture.witness,
        staging,
        ViewPolicy::PreferClone,
        &Fence::unthrottled(&check),
    );
    assert!(
        changed.load(Relaxed),
        "rewrite must happen after the replacement bytes are staged"
    );
    assert_eq!(
        condition(&result.unwrap_err()),
        Some(Condition::InputChanged)
    );
    let original = b"stable numerical payload";
    let expected = if rewrite_candidate {
        original.as_slice()
    } else {
        &contents
    };
    assert_eq!(fs::read(&fixture.path)?, expected);
    assert_eq!(fs::read(&source.path)?, b"stable numerical payload");
    assert!(
        !fs::read_dir(staging)?.any(|entry| entry.is_ok_and(|entry| entry
            .file_name()
            .to_string_lossy()
            .starts_with(".rnaa-view-")))
    );
    Ok(())
}

#[test]
fn identical_outputs_keep_separate_owners_and_exclusion_until_the_last_alias_drops() -> Result<()> {
    let mut fixture = Fixture::new()?;
    let other = fixture.path.with_file_name("same-matrix.h5");
    fs::write(&other, fs::read(&fixture.path)?)?;
    let publication = fixture.publication()?;
    let alias = publication.prepare_alias(&other, &Fence::never())?;
    assert_eq!(publication.record().blob_id, alias.record().blob_id);
    let claim = fixture.claim()?;
    for blob in [&publication, &alias] {
        blob.materialize_view(&claim, ViewPolicy::Copy, &Fence::never())?;
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        let first = fs::metadata(&fixture.path)?;
        let second = fs::metadata(&other)?;
        assert_ne!((first.dev(), first.ino()), (second.dev(), second.ino()));
        assert_eq!(first.nlink(), 1);
        assert_eq!(second.nlink(), 1);
    }
    let records = [&publication, &alias]
        .into_iter()
        .map(|blob| crate::ArtifactRecord {
            project_id: fixture.db.project_id().into(),
            run_accession: None,
            kind: crate::ArtifactKind::Counts,
            path: blob.owner.artifact_path.clone(),
            blob_id: Some(blob.record().blob_id.clone()),
            shared_path: Some(blob.record().storage_path.clone()),
            checksum_type: "sha256".into(),
            checksum: blob.record().checksum.clone(),
            bytes: blob.record().bytes,
            created_at: now_rfc3339(),
        })
        .collect::<Vec<_>>();
    let request = StageRequest::new("normalize", 1, serde_json::json!({"view":"fixture"}));
    fixture
        .generation
        .seal_prepared_request(&request, &[], &records, None, &Fence::never())?;
    fixture.generation.commit_outcome_checked(
        &records,
        |_| Ok(()),
        crate::jobs::JobOutcome::Succeeded,
        None,
        &Fence::never(),
    )?;
    publication.finish()?;
    alias.finish()?;
    drop(publication);
    let options = GcOptions {
        apply: true,
        purge_expired: false,
        trash_days: 7,
    };
    assert_eq!(fixture.store.gc(options)?.entries[0].action, "held_busy");
    drop(alias);
    let options = GcOptions {
        apply: true,
        purge_expired: false,
        trash_days: 7,
    };
    let report = fixture.store.gc(options)?;
    assert!(report.errors.is_empty(), "{:?}", report.errors);
    assert_eq!(report.entries[0].action, "held_owned");
    assert_eq!(report.entries[0].owners, 2);
    let before = fs::read(&other)?;
    make_payload_writable(&fixture.path)?;
    fs::write(&fixture.path, b"private corruption")?;
    assert_eq!(fs::read(&other)?, before);
    assert_eq!(
        fs::read(&fixture.store.blob_path(&fixture.witness.checksum)?)?,
        before
    );
    Ok(())
}

#[test]
fn changed_alias_content_is_refused_before_registering_an_owner() -> Result<()> {
    let fixture = Fixture::new()?;
    let publication = fixture.publication()?;
    let other = fixture.path.with_file_name("changed.h5");
    fs::write(&other, b"different numerical data")?;
    assert!(publication.prepare_alias(&other, &Fence::never()).is_err());
    assert_eq!(fixture.store.status()?[0].owners, 1);
    assert!(fixture.witness.matches_file()?);
    Ok(())
}
