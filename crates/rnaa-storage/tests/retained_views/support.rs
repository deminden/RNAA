//! Byte-ownership fixtures. Native CLI qualification separately checks formats
//! and numerical exports; these deliberately exercise the core sealed contract.
pub(super) use anyhow::Result;
pub(super) use rnaa_storage::{
    ArtifactKind, ArtifactRecord, Database, Fence, ManifestArtifact, ProjectConfig, RunState,
    generations::{Generation, GenerationHead, OutputGroup},
    jobs::{JobLease, JobOutcome},
    resources::ResourceConfig,
    shared_store::{GcOptions, SharedStore},
};
pub(super) use rusqlite::{Connection, OpenFlags};
pub(super) use std::{
    fs,
    os::unix::fs::{MetadataExt, PermissionsExt},
    path::{Path, PathBuf},
};

pub(super) const COMMON: &[u8] = b"id\tsample\nx\t1\n";
pub(super) const PRIVATE: &[u8] = b"id\tsample\nprivate\t3\n";

pub(super) const PURGE_BLOBS: GcOptions = GcOptions {
    apply: true,
    purge_expired: true,
    trash_days: 0,
};

pub(super) fn temporary_project() -> Result<(tempfile::TempDir, Database)> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    Ok((root, db))
}

pub(super) fn publish(db: &Database, group: OutputGroup) -> Result<GenerationHead> {
    publish_numerical(db, group, COMMON)
}

pub(super) fn publish_numerical(
    db: &Database,
    group: OutputGroup,
    common: &[u8],
) -> Result<GenerationHead> {
    if group == OutputGroup::Quant && db.get_run_for_ingest("RUN")?.is_none() {
        db.upsert_run(&rnaa_storage::RunRecord::new(
            db.project_id(),
            "study",
            "RUN",
            rnaa_storage::LibraryLayout::Single,
            RunState::Verified,
        ))?;
    }
    let (stage, run) = match group {
        OutputGroup::Quant => ("quant", Some("RUN")),
        OutputGroup::De => ("deseq2", None),
        OutputGroup::Corr => ("corr", None),
        _ => unreachable!(),
    };
    let lease = JobLease::try_acquire(
        db,
        stage.parse().unwrap(),
        run,
        &[RunState::Verified, RunState::QuantDone],
    )?
    .unwrap();
    let dir = Path::new(group.as_str());
    let files = match group {
        OutputGroup::Quant => vec![(ArtifactKind::QuantAbundanceH5, "abundance.h5", common)],
        OutputGroup::De => vec![
            (ArtifactKind::Counts, "counts.tsv", common),
            (ArtifactKind::NormalizedCounts, "norm.tsv", common),
            (ArtifactKind::DeTable, "private.tsv", PRIVATE),
        ],
        OutputGroup::Corr => vec![(ArtifactKind::CorrEdges, "edges_topk.tsv", common)],
        _ => unreachable!(),
    };
    let mut files = files
        .into_iter()
        .map(|(kind, name, bytes)| (Some(kind), dir.join(name), bytes))
        .collect::<Vec<_>>();
    files.push((
        Some(ArtifactKind::Manifest),
        dir.join("manifest.json"),
        b"{}",
    ));
    if group == OutputGroup::Corr {
        // The earlier contract sealed a private selection without registering it.
        files.push((None, dir.join("selected_matrix.h5"), common));
        // Supporting sample metadata is sealed too, but it is not numerical
        // correlation data and must retain its project-local representation.
        for directory in ["metadata", "metadata_source"] {
            files.push((
                None,
                Path::new(directory).join("samplesheet.tsv"),
                b"run_accession\tcondition\nRUN\tprivate\n",
            ));
        }
    }
    publish_files(
        lease,
        group,
        files,
        run.map(|run| (run, RunState::QuantDone)),
    )
}

pub(super) fn publish_files<'a>(
    lease: JobLease,
    group: OutputGroup,
    files: impl IntoIterator<Item = (Option<ArtifactKind>, PathBuf, &'a [u8])>,
    run: Option<(&str, RunState)>,
) -> Result<GenerationHead> {
    let owned = lease.database();
    let digest = "a".repeat(64);
    owned.set_job_request(&digest)?;
    let mut generation = Generation::begin(&owned, group)?;
    let mut records = Vec::new();
    let mut paths = Vec::new();
    for (kind, relative, bytes) in files {
        let path = generation.head().payload_path.join(relative);
        fs::create_dir_all(path.parent().unwrap())?;
        fs::write(&path, bytes)?;
        if path.ends_with("private.tsv") {
            fs::set_permissions(&path, fs::Permissions::from_mode(0o600))?;
        }
        if let Some(kind) = kind {
            let file = ManifestArtifact::snapshot(kind.as_str(), &path)?;
            records.push(ArtifactRecord::local(
                owned.project_id(),
                run.map(|(id, _)| id),
                kind,
                file,
            ));
        }
        paths.push(path);
    }
    generation.seal(&paths, &digest)?;
    generation.commit(&records, |db| {
        if let Some((id, state)) = run {
            db.set_run_state(id, state, None)?;
        }
        Ok(())
    })?;
    lease.finish_and_release(JobOutcome::Succeeded, None)?;
    Ok(generation.head().clone())
}

type FrozenGeneration = (String, String, String, Vec<u8>);
type OperationalReceipt = (String, String, String, String, Option<String>);
pub(super) fn frozen(db: &Database) -> Result<Vec<FrozenGeneration>> {
    let conn = Connection::open_with_flags(db.path(), OpenFlags::SQLITE_OPEN_READ_ONLY)?;
    let rows=conn.prepare("SELECT generation_id,inventory_json,artifacts_json,payload_path FROM artifact_generations WHERE state='COMMITTED' ORDER BY generation_id")?
        .query_map([],|r|Ok((r.get::<_,String>(0)?,r.get::<_,String>(1)?,r.get::<_,String>(2)?,r.get::<_,String>(3)?)))?
        .collect::<std::result::Result<Vec<_>,_>>()?;
    rows.into_iter()
        .map(|(id, inventory, registry, payload)| {
            Ok((
                id,
                inventory,
                registry,
                fs::read(Path::new(&payload).parent().unwrap().join("seal.json"))?,
            ))
        })
        .collect()
}

pub(super) fn associations(db: &Database) -> Result<Vec<OperationalReceipt>> {
    let conn = Connection::open_with_flags(db.path(), OpenFlags::SQLITE_OPEN_READ_ONLY)?;
    Ok(conn.prepare("SELECT generation_id,artifact_path,descriptor_json,state,view_identity_json FROM generation_shared_views ORDER BY generation_id,artifact_path")?
        .query_map([],|r|Ok((r.get(0)?,r.get(1)?,r.get(2)?,r.get(3)?,r.get(4)?)))?
        .collect::<std::result::Result<Vec<_>,_>>()?)
}

pub(super) fn resources(root: &Path) -> ResourceConfig {
    ResourceConfig {
        pool_root: root.join("pool").display().to_string(),
        cpu_threads: 1,
        memory_mb: 512,
        disk_headroom_mb: 0,
        wait_seconds: 2,
    }
}

pub(super) fn migrate(
    db: &Database,
    store: &Path,
    generations: &[String],
    apply: bool,
) -> Result<rnaa_storage::generations::AdmittedViewMigration> {
    let config = resources(db.path().parent().unwrap());
    db.migrate_retained_views(store, generations, apply, &config, &Fence::never())
}

pub(super) fn blob_path(store: &Path, hash: &str) -> PathBuf {
    store
        .join("blobs/sha256")
        .join(&hash[..2])
        .join(&hash[2..4])
        .join(hash)
}
