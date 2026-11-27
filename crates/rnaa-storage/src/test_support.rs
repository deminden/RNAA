use crate::{
    ArtifactKind, ArtifactRecord, Database, LibraryLayout, ManifestArtifact, ProjectConfig,
    ProjectPaths, ReferenceBundle, RunRecord, RunState, generations::Generation,
};
use anyhow::{Context, Result};
use std::{
    path::Path,
    time::{Duration, Instant},
};

pub(crate) fn project_stage(db: &Database, stage: &str) -> Result<crate::ProjectStageRecord> {
    db.list_project_stage_states()?
        .into_iter()
        .find(|record| record.stage == stage)
        .with_context(|| format!("missing {stage} stage"))
}

pub(crate) fn retry_while_busy<T>(
    mut attempt: impl FnMut() -> Result<T>,
    busy: impl Fn(&T) -> bool,
) -> Result<T> {
    let started = Instant::now();
    loop {
        let result = attempt()?;
        if !busy(&result) {
            return Ok(result);
        }
        assert!(
            started.elapsed() < Duration::from_secs(5),
            "test fixture remained busy"
        );
        rnaa_runtime::test_wait::poll();
    }
}

pub(crate) fn run_record(db: &Database, accession: &str, state: RunState) -> RunRecord {
    RunRecord::new(
        db.project_id(),
        "study",
        accession,
        LibraryLayout::Single,
        state,
    )
}

pub(crate) fn artifact_record(
    db: &Database,
    kind: ArtifactKind,
    path: &Path,
    run: Option<&str>,
) -> Result<ArtifactRecord> {
    let file = ManifestArtifact::snapshot(kind.as_str(), path)?;
    Ok(ArtifactRecord::local(db.project_id(), run, kind, file))
}

pub(crate) fn write_witness(
    kind: &str,
    path: &Path,
    contents: impl AsRef<[u8]>,
) -> Result<ManifestArtifact> {
    std::fs::write(path, contents)?;
    ManifestArtifact::snapshot(kind, path)
}

pub(crate) fn write_artifact(
    db: &Database,
    kind: ArtifactKind,
    path: &Path,
    run: Option<&str>,
    contents: impl AsRef<[u8]>,
) -> Result<ArtifactRecord> {
    std::fs::create_dir_all(path.parent().context("fixture file has no parent")?)?;
    let witness = write_witness(kind.as_str(), path, contents)?;
    Ok(ArtifactRecord::local(db.project_id(), run, kind, witness))
}

pub(crate) fn reference_bundle(db: &Database, generation: &Generation) -> Result<ReferenceBundle> {
    let id = &generation.head().subject;
    let paths = generation.paths(&ProjectPaths::new(db.path().parent().unwrap()))?;
    let dir = paths.reference_dir(id);
    std::fs::create_dir_all(&dir)?;
    Ok(ReferenceBundle {
        id: id.clone(),
        organism: "human".into(),
        ensembl_release: "custom".into(),
        cdna_path: dir.join("transcriptome.fa"),
        gtf_path: dir.join("annotations.gtf"),
        kallisto_index_path: dir.join("kallisto.index"),
        tx2gene_path: dir.join("tx2gene.tsv"),
        gene_annotation_path: Some(dir.join("gene_annotation.tsv")),
        manifest_path: paths.manifest_path("refs", id),
    })
}

pub(crate) fn create_project(root: &Path) -> Result<Database> {
    std::fs::create_dir_all(root)?;
    Database::create(root, &ProjectConfig::default())
}

pub(crate) fn temp_project() -> Result<(tempfile::TempDir, Database)> {
    let root = tempfile::tempdir()?;
    let db = create_project(root.path())?;
    Ok((root, db))
}

pub(crate) fn temp_pool() -> Result<(tempfile::TempDir, crate::resources::ResourcePool)> {
    let root = tempfile::tempdir()?;
    let pool = crate::resources::ResourcePool::open(root.path())?;
    Ok((root, pool))
}
