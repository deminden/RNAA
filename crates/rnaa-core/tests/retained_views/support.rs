//! Byte-ownership fixtures. Native CLI qualification separately checks formats
//! and numerical exports; these deliberately exercise the core sealed contract.
pub(super) use anyhow::Result;
pub(super) use rnaa_core::{
    ArtifactKind, ArtifactRecord, Database, ManifestArtifact, ProjectConfig, RunState,
    generations::{Generation, GenerationHead, OutputGroup},
    jobs::{JobLease, JobOutcome},
    resources::ResourceConfig,
    shared_store::{GcOptions, SharedStore},
    util::now_rfc3339,
};
pub(super) use rusqlite::{Connection, OpenFlags};
pub(super) use std::{
    fs,
    os::unix::fs::{MetadataExt, PermissionsExt},
    path::{Path, PathBuf},
};

pub(super) const COMMON: &[u8] = b"id\tsample\nx\t1\n";
pub(super) const PRIVATE: &[u8] = b"id\tsample\nprivate\t3\n";

pub(super) fn publish(db: &Database, group: OutputGroup) -> Result<GenerationHead> {
    publish_numerical(db, group, COMMON)
}

pub(super) fn publish_numerical(
    db: &Database,
    group: OutputGroup,
    common: &[u8],
) -> Result<GenerationHead> {
    if group == OutputGroup::Quant && db.get_run("RUN")?.is_none() {
        db.upsert_run(&rnaa_core::RunRecord {
            project_id: db.project_id().into(),
            study_accession: "study".into(),
            source_study_accession: None,
            run_accession: "RUN".into(),
            sample_accession: None,
            experiment_accession: None,
            library_layout: rnaa_core::LibraryLayout::Single,
            instrument_platform: None,
            instrument_model: None,
            remote_files: vec![],
            metadata: Default::default(),
            state: RunState::Verified,
            last_error: None,
            updated_at: now_rfc3339(),
        })?;
    }
    let (stage, run) = match group {
        OutputGroup::Quant => ("quant", Some("RUN")),
        OutputGroup::De => ("deseq2", None),
        OutputGroup::Corr => ("corr", None),
        _ => unreachable!(),
    };
    let mut lease = JobLease::try_acquire(
        db,
        rnaa_core::jobs::JobStage::parse(stage).unwrap(),
        run,
        &[RunState::Verified, RunState::QuantDone],
    )?
    .unwrap();
    let owned = lease.database();
    owned.set_job_request(&"a".repeat(64))?;
    let mut generation = Generation::begin(&owned, group, stage)?;
    let dir = generation.head().payload_path.join(group.as_str());
    let files = match group {
        OutputGroup::Quant => vec![(ArtifactKind::QuantAbundanceTsv, "abundance.tsv", common)],
        OutputGroup::De => vec![
            (ArtifactKind::Counts, "counts.tsv", common),
            (ArtifactKind::NormalizedCounts, "norm.tsv", common),
            (ArtifactKind::DeTable, "private.tsv", PRIVATE),
        ],
        OutputGroup::Corr => vec![(ArtifactKind::CorrEdges, "edges_topk.tsv", common)],
        _ => unreachable!(),
    };
    let mut records = Vec::new();
    let mut paths = Vec::new();
    for (kind, name, bytes) in files.into_iter().chain(std::iter::once((
        ArtifactKind::Manifest,
        "manifest.json",
        b"{}" as &[u8],
    ))) {
        let path = dir.join(name);
        fs::write(&path, bytes)?;
        if name == "private.tsv" {
            fs::set_permissions(&path, fs::Permissions::from_mode(0o600))?;
        }
        let file = ManifestArtifact::snapshot(kind.as_str(), &path)?;
        records.push(ArtifactRecord {
            project_id: db.project_id().into(),
            run_accession: run.map(Into::into),
            kind,
            path: file.path,
            blob_id: None,
            shared_path: None,
            checksum_type: file.checksum_type,
            checksum: file.checksum,
            bytes: file.bytes,
            created_at: now_rfc3339(),
        });
        paths.push(path);
    }
    if group == OutputGroup::Corr {
        // The earlier contract sealed a private selection without registering it.
        let path = dir.join("selected_matrix.h5");
        fs::write(&path, common)?;
        paths.push(path);
        // Supporting sample metadata is sealed too, but it is not numerical
        // correlation data and must retain its project-local representation.
        for directory in ["metadata", "metadata_source"] {
            let path = generation
                .head()
                .payload_path
                .join(directory)
                .join("samplesheet.tsv");
            fs::create_dir_all(path.parent().unwrap())?;
            fs::write(&path, b"run_accession\tcondition\nRUN\tprivate\n")?;
            paths.push(path);
        }
    }
    generation.seal(&paths, &"a".repeat(64))?;
    generation.commit(&records, |db| {
        if run.is_some() {
            db.set_run_state("RUN", RunState::QuantDone, None)?;
        }
        Ok(())
    })?;
    lease.finish(JobOutcome::Succeeded, None)?;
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
pub(super) fn blob_path(store: &Path, hash: &str) -> PathBuf {
    store
        .join("blobs/sha256")
        .join(&hash[..2])
        .join(&hash[2..4])
        .join(hash)
}
