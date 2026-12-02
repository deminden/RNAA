//! Publish native fixtures to exercise frozen export in isolation.
use anyhow::{Context, Result};
use rnaa_formats::edge_h5::{EdgePlan, EdgeWriter};
use rnaa_formats::matrix_h5::{CELL_WINDOW, MatrixKind, MatrixPlan, MatrixWriter};
use rnaa_storage::{
    ArtifactKind, ArtifactRecord, Database, Fence, ManifestArtifact, ProjectConfig, ProjectPaths,
    StageManifest,
    fingerprint::StageRequest,
    generations::{Generation, OutputGroup},
    jobs::{JobLease, JobOutcome, JobStage, lifecycle::Publication},
    util::{now_rfc3339, write_json_pretty_fenced},
};
use serde_json::json;
use std::{
    fs,
    io::{BufWriter, Write},
    num::NonZeroUsize,
    path::Path,
};

pub(super) fn matrix(root: &Path, genes: usize, samples: usize) -> Result<()> {
    publish(
        &create_project(root)?,
        JobStage::Normalize,
        OutputGroup::De,
        (ArtifactKind::NormalizedCounts, "gene_norm_counts.h5"),
        json!({"fixture": "export-matrix", "genes": genes, "samples": samples}),
        |path, fence| write_matrix(path, genes, samples, fence),
    )
}

pub(super) fn edges(root: &Path, rows: u64, generations: NonZeroUsize) -> Result<()> {
    let db = create_project(root)?;
    for version in 0..generations.get() {
        let mut parameters = json!({"fixture": "export-edges", "rows": rows});
        if version != 0 {
            parameters["version"] = json!(version);
        }
        publish(
            &db,
            JobStage::Corr,
            OutputGroup::Corr,
            (ArtifactKind::CorrEdges, "edges_topk.h5"),
            parameters,
            |path, fence| write_edges(path, rows, u64::try_from(version)?, fence),
        )?;
    }
    Ok(())
}

fn write_edges(path: &Path, rows: u64, gene_offset: u64, fence: &Fence<'_>) -> Result<()> {
    let limit = rows
        .checked_mul(128)
        .and_then(|bytes| bytes.checked_add(128))
        .context("benchmark edge table size overflow")?;
    let mut writer = BufWriter::new(EdgeWriter::create(path, EdgePlan::new(limit)?, fence)?);
    writeln!(writer, "gene_a\tgene_b\tr\tp_value\tq_value")?;
    for edge in 0..rows {
        let left = edge / 1000 + gene_offset;
        let right = left + edge % 1000 + 1;
        writeln!(writer, "GENE{left:06}\tGENE{right:06}\t0.625\t0.02\t0.04")?;
    }
    writer
        .into_inner()
        .map_err(|error| error.into_error())?
        .finish()
}

fn create_project(root: &Path) -> Result<Database> {
    fs::create_dir(root)?;
    let root = root.canonicalize()?;
    let paths = ProjectPaths::new(&root);
    paths.ensure_layout()?;
    let mut config = ProjectConfig::default();
    config.resources.pool_root = root.join("resources").display().to_string();
    config.resources.cpu_threads = 1;
    config.resources.memory_mb = 4096;
    config.save(&paths.config_path)?;
    Database::create(&root, &config)
}

fn publish(
    db: &Database,
    stage: JobStage,
    group: OutputGroup,
    (kind, name): (ArtifactKind, &str),
    parameters: serde_json::Value,
    write: impl FnOnce(&Path, &Fence<'_>) -> Result<()>,
) -> Result<()> {
    let mut lease = JobLease::try_acquire(db, stage, None, &[])?
        .context("could not claim benchmark producer job")?;
    let owned = lease.database();
    let fence = &owned.job_fence();
    let request = StageRequest::new(stage.as_str(), 1, parameters);
    let request_sha256 = request.digest()?;
    owned.set_job_request(&request_sha256)?;
    let mut generation = Generation::begin(&owned, group)?;
    let payload = &generation.head().payload_path;
    let manifest_path = payload.join(format!("{}.json", request.stage));
    let output_path = payload.join(name);

    let started_at = now_rfc3339();
    write(&output_path, fence)?;
    let file = ManifestArtifact::snapshot_checked(kind.as_str(), &output_path, fence)?;
    let envelope = StageManifest::completed(
        request.stage.clone(),
        generation.head().generation_id.clone(),
        started_at,
    );
    let mut manifest = StageManifest {
        output_artifacts: vec![file.clone()],
        notes: vec!["Synthetic source for export memory calibration.".into()],
        ..envelope
    };
    manifest.set_request(&request, &request_sha256)?;
    write_json_pretty_fenced(&manifest_path, &manifest, None, fence)?;
    let manifest = ManifestArtifact::snapshot_checked("MANIFEST", &manifest_path, fence)?;
    let records = [
        ArtifactRecord::local(db.project_id(), None, kind, file),
        ArtifactRecord::local(db.project_id(), None, ArtifactKind::Manifest, manifest),
    ];
    Publication::new(&mut generation, &request, &[]).commit(
        &records,
        fence,
        |_| Ok(()),
        |_, ()| Ok(()),
    )?;
    lease.finish(JobOutcome::Succeeded, None)?;
    println!("{}", records[0].path);
    Ok(())
}

fn write_matrix(path: &Path, genes: usize, samples: usize, fence: &Fence<'_>) -> Result<()> {
    let rows: Vec<_> = (0..genes).map(|i| format!("GENE{i:06}")).collect();
    let columns: Vec<_> = (0..samples).map(|i| format!("SAMPLE{i:04}")).collect();
    let annotations: Vec<_> = rows
        .iter()
        .map(|id| (id.as_str(), "protein_coding"))
        .collect();
    let plan =
        MatrixPlan::from_labels(MatrixKind::Expression, &rows, &columns, Some(&annotations))?;
    let mut writer = MatrixWriter::create(path, plan, plan.output_bytes, fence)?;
    let mut window = vec![0.0; CELL_WINDOW as usize];
    let mut rng = rnaa_bench::rng::Rng::new(42);
    let mut remaining = plan.cells();
    while remaining > 0 {
        let count = remaining.min(CELL_WINDOW);
        let values = &mut window[..count as usize];
        for value in values.iter_mut() {
            *value = rng.below(32_000) as f64 / 16.0;
        }
        writer.push_f64(values, fence)?;
        remaining -= count;
    }
    writer.finish(&rows, &columns, Some(&annotations), fence)
}
