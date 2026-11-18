use super::*;
use crate::{
    ProjectConfig,
    fingerprint::StageRequest,
    generations::{Generation, OutputGroup},
    jobs::JobLease,
    resources::{
        DiskRequest, ExecutionResources, ReservationOwner, ResourceConfig, ResourceRequest,
    },
};
use std::collections::BTreeMap;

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
        let temp = tempfile::tempdir()?;
        let project = temp.path().join("project");
        fs::create_dir(&project)?;
        let project = fs::canonicalize(project)?;
        let db = Database::create(&project, &ProjectConfig::default())?;
        let lease = JobLease::try_acquire(&db, crate::jobs::JobStage::Normalize, None, &[])?
            .context("lease")?;
        let db = lease.database();
        let request = StageRequest {
            schema_version: 1,
            stage: "normalize".into(),
            algorithm_version: 1,
            engines: BTreeMap::new(),
            parameters: serde_json::json!({"view":"fixture"}),
            inputs: vec![],
            dependencies: BTreeMap::new(),
        };
        db.set_job_request(&request.digest()?)?;
        let generation = Generation::begin(&db, OutputGroup::De, "normalize")?;
        let path = generation.head().payload_path.join("matrix.h5");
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
            ReservationOwner {
                project_root: project,
                attempt_id: lease.attempt_id().into(),
                stage: "normalize".into(),
                run_accession: None,
            },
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
        self.store.prepare(
            &self.db,
            &self.path,
            &self.witness.checksum,
            self.witness.bytes,
        )
    }
    fn claim(&self) -> Result<crate::resources::ResourceReservation> {
        self.resources.reserve(
            "views",
            ResourceRequest {
                cpu_threads: 1,
                memory_bytes: VIEW_MEMORY_BYTES,
                disks: vec![DiskRequest {
                    path: self.path.parent().unwrap().into(),
                    bytes: self.witness.bytes + VIEW_STAGING_BYTES,
                }],
            },
            &|| self.db.check_job(),
        )
    }
}
fn writable(path: &Path) -> Result<()> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        let mode = fs::metadata(path)?.permissions().mode() | 0o200;
        fs::set_permissions(path, fs::Permissions::from_mode(mode))?;
    }
    #[cfg(not(unix))]
    {
        let mut permissions = fs::metadata(path)?.permissions();
        permissions.set_readonly(false);
        fs::set_permissions(path, permissions)?;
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
            .try_prepare_checked(
                &f.db,
                &f.path,
                &f.witness.checksum,
                f.witness.bytes,
                &|| Ok(())
            )?
            .is_none()
    );
    assert!(started.elapsed() < std::time::Duration::from_secs(1));
    assert!(f.store.status()?.is_empty());
    assert!(f.witness.matches_file()?);
    drop(held);
    let publication = f
        .store
        .try_prepare_checked(
            &f.db,
            &f.path,
            &f.witness.checksum,
            f.witness.bytes,
            &|| Ok(()),
        )?
        .unwrap();
    assert_eq!(publication.record().checksum, f.witness.checksum);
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
            .try_prepare_batch_checked(&f.db, &inputs, &|| Ok(()))?
            .is_none()
    );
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
        .try_prepare_batch_checked(&f.db, &inputs, &|| Ok(()))?
        .unwrap();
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
        let method = publication.materialize_view(&claim, policy)?;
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
        writable(&fixture.path)?;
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
    for source in [false, true] {
        let fixture = Fixture::new()?;
        let publication = fixture.publication()?;
        let claim = fixture.claim()?;
        let changed = if source {
            Path::new(&publication.record.storage_path)
        } else {
            &fixture.path
        };
        fs::write(changed, b"changed unexpectedly")?;
        let before = fs::read(&fixture.path)?;
        assert!(
            publication
                .materialize_view(&claim, ViewPolicy::PreferClone)
                .is_err()
        );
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
        .materialize_view(&claim, ViewPolicy::Copy)
        .unwrap_err();
    assert!(format!("{error:#}").contains("external hardlinks"));
    assert_eq!(fs::metadata(&alias)?.permissions(), before);
    assert!(fixture.witness.matches_file()?);
    Ok(())
}

#[test]
fn cancelled_copy_drops_only_owned_staging_and_preserves_the_target() -> Result<()> {
    use std::cell::Cell;
    let fixture = Fixture::new()?;
    let publication = fixture.publication()?;
    let source = ManifestArtifact {
        path: publication.record.storage_path.clone(),
        ..fixture.witness.clone()
    };
    let staging = fixture.generation.head().payload_path.parent().unwrap();
    let before = fs::read_dir(staging)?.count();
    let checks = Cell::new(0);
    let result = io::materialize(
        &source,
        &fixture.witness,
        staging,
        ViewPolicy::Copy,
        &|| {
            checks.set(checks.get() + 1);
            if checks.get() >= 5 {
                bail!("cancelled view copy");
            }
            Ok(())
        },
    );
    assert!(format!("{:#}", result.unwrap_err()).contains("cancelled view copy"));
    assert_eq!(fs::read_dir(staging)?.count(), before);
    assert!(fixture.witness.matches_file()?);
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
            ReservationOwner {
                project_root: fixture.db.path().parent().unwrap().into(),
                attempt_id: if case == "attempt" {
                    "foreign-attempt".into()
                } else {
                    fixture._lease.attempt_id().into()
                },
                stage: "normalize".into(),
                run_accession: None,
            },
        )?;
        let guard = resources.reserve(
            "incomplete",
            ResourceRequest {
                cpu_threads: u64::from(case != "cpu"),
                memory_bytes: if case == "memory" {
                    VIEW_MEMORY_BYTES - 1
                } else {
                    VIEW_MEMORY_BYTES
                },
                disks: vec![DiskRequest {
                    path: fixture.path.parent().unwrap().into(),
                    bytes: fixture.witness.bytes + VIEW_STAGING_BYTES - u64::from(case == "disk"),
                }],
            },
            &|| Ok(()),
        )?;
        let before = fs::metadata(&publication.record.storage_path)?.permissions();
        assert!(
            publication
                .materialize_view(&guard, ViewPolicy::Copy)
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
fn producer_rewrite_while_staging_is_never_repaired_from_the_blob() -> Result<()> {
    use std::cell::Cell;
    let fixture = Fixture::new()?;
    let publication = fixture.publication()?;
    let source = ManifestArtifact {
        path: publication.record.storage_path.clone(),
        ..fixture.witness.clone()
    };
    let staging = fixture.generation.head().payload_path.parent().unwrap();
    let changed = Cell::new(false);
    let result = io::materialize(
        &source,
        &fixture.witness,
        staging,
        ViewPolicy::Copy,
        &|| {
            if !changed.get()
                && fs::read_dir(staging)?.any(|entry| {
                    entry.is_ok_and(|entry| {
                        entry
                            .file_name()
                            .to_string_lossy()
                            .starts_with(".rnaa-view-")
                    })
                })
            {
                fs::write(&fixture.path, b"concurrent producer rewrite")?;
                changed.set(true);
            }
            Ok(())
        },
    );
    assert!(
        changed.get(),
        "rewrite must happen after owned staging begins"
    );
    assert!(result.is_err());
    assert_eq!(fs::read(&fixture.path)?, b"concurrent producer rewrite");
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
    let alias = publication.prepare_alias(&other)?;
    assert_eq!(publication.record().blob_id, alias.record().blob_id);
    let claim = fixture.claim()?;
    for blob in [&publication, &alias] {
        blob.materialize_view(&claim, ViewPolicy::Copy)?;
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
    let request = StageRequest {
        schema_version: 1,
        stage: "normalize".into(),
        algorithm_version: 1,
        engines: BTreeMap::new(),
        parameters: serde_json::json!({"view":"fixture"}),
        inputs: vec![],
        dependencies: BTreeMap::new(),
    };
    fixture
        .generation
        .seal_request(&[fixture.path.clone(), other.clone()], &request, &[])?;
    fixture.generation.commit_prepared(
        &records,
        |db| db.record_shared_blob(publication.record()),
        |_| Ok(()),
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
    writable(&fixture.path)?;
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
    assert!(publication.prepare_alias(&other).is_err());
    assert_eq!(fixture.store.status()?[0].owners, 1);
    assert!(fixture.witness.matches_file()?);
    Ok(())
}
