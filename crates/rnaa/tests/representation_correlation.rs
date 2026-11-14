//! Real CLI/native count workflow consuming a controlled sealed legacy matrix.
//! The legacy text is a storage fixture, not a claimed DE fit or parity oracle.
#[path = "support/commands.rs"]
mod commands;
#[path = "support/native_count_fixture.rs"]
mod native_fixture;
#[path = "../../rnaa-stages/tests/scientific_representation_inputs/producer.rs"]
mod producer;
use anyhow::{Context, Result};
use rnaa_core::{
    Database,
    generations::{GenerationHead, OutputGroup},
};
use std::{fs, path::Path};

fn command(root: &Path, args: &[&str]) -> std::process::Output {
    std::process::Command::new(env!("CARGO_BIN_EXE_rnaa"))
        .arg("--root")
        .arg(root)
        .args(args)
        .env_remove("RNAA_SHARED_ROOT")
        .output()
        .unwrap()
}
fn success(root: &Path, args: &[&str]) {
    let result = command(root, args);
    assert!(
        result.status.success(),
        "{args:?}: {}\n{}",
        String::from_utf8_lossy(&result.stdout),
        String::from_utf8_lossy(&result.stderr)
    );
}

fn corr(root: &Path, matrix: &str, method: &str, out: &str) {
    success(
        root,
        &[
            "corr",
            "--matrix",
            matrix,
            "--adjust",
            "none",
            "--geneset",
            "all",
            "--method",
            method,
            "--out",
            out,
        ],
    );
}
fn adjusted(db: &Database, head: &GenerationHead) -> Result<Vec<u8>> {
    let file = db
        .generation_output_artifacts(head)?
        .into_iter()
        .find(|f| f.kind == "ADJUSTED_MATRIX")
        .context("adjusted output missing")?;
    assert!(file.matches_file()?);
    Ok(fs::read(file.path)?)
}
fn corr_head(db: &Database) -> Result<GenerationHead> {
    db.generation_head(OutputGroup::Corr, db.project_id())?
        .context("correlation head missing")
}

#[test]
fn normal_correlation_reads_local_then_shared_conversions_and_rejects_damaged_authority()
-> Result<()> {
    let root = tempfile::tempdir()?;
    let (paths, db) = native_fixture::setup(root.path());
    success(root.path(), &["quant", "--fastq-retention", "none"]);
    // Count publication used an explicit fixture store. Disable automatic
    // sharing for the first format migration, then enable it explicitly below.
    let mut config = rnaa_core::ProjectConfig::load(&paths.config_path)?;
    config.storage.shared_root.clear();
    config.save(&paths.config_path)?;
    db.set_project_config(&config)?;
    let quant_heads = db.generation_heads_for_group(OutputGroup::Quant)?;
    assert_eq!(quant_heads.len(), 8);
    let samples = db
        .list_active_runs()?
        .iter()
        .map(rnaa_core::cohorts::BiologicalSample::for_run)
        .map(|sample| sample.map(|s| s.id))
        .collect::<Result<Vec<_>>>()?;
    let mut text = format!("gene_id\t{}\n", samples.join("\t"));
    for gene in 0..3 {
        let values = (0..samples.len())
            .map(|i| match gene {
                0 => i + 1,
                1 => (i + 1).pow(2),
                _ => samples.len() - i,
            })
            .map(|v| v.to_string())
            .collect::<Vec<_>>();
        text.push_str(&format!("controlled_gene{gene}\t{}\n", values.join("\t")));
    }
    let (legacy, original) = producer::publish(&db, false, &text)?;
    let generation = legacy.generation_id.as_str();
    corr(root.path(), &original.path, "pearson", "edges:topk=1");
    let baseline = corr_head(&db)?;
    let expected = adjusted(&db, &baseline)?;
    assert!(
        !db.list_events(1000)?
            .iter()
            .any(|event| event.message == "converted adjustment resources admitted")
    );
    success(
        root.path(),
        &[
            "storage",
            "migrate-formats",
            "--apply",
            "--generation",
            generation,
        ],
    );
    corr(root.path(), &original.path, "spearman", "edges:topk=1");
    let local = corr_head(&db)?;
    assert_ne!(
        local.generation_id, baseline.generation_id,
        "the changed method must genuinely compute"
    );
    assert_eq!(adjusted(&db, &local)?, expected);
    let local_events = db.list_events(1000)?;
    let local_read = local_events
        .iter()
        .find(|event| event.message == "converted adjustment resources admitted")
        .context("normal CLI did not consume its local conversion")?;
    assert!(local_read.context["conversion"]["shared_state"].is_null());
    let operation = local_read.context["conversion"]["operation_id"]
        .as_str()
        .context("conversion operation missing")?
        .to_owned();
    let shared = root.path().join("shared");
    success(
        root.path(),
        &[
            "storage",
            "migrate-formats",
            "--apply",
            "--generation",
            generation,
            "--shared-root",
            shared.to_str().unwrap(),
        ],
    );
    corr(root.path(), &original.path, "pearson", "dense");
    let shared_head = corr_head(&db)?;
    assert_ne!(shared_head.generation_id, local.generation_id);
    assert_eq!(adjusted(&db, &shared_head)?, expected);
    let events = db.list_events(1000)?;
    let reads = events
        .iter()
        .filter(|event| event.message == "converted adjustment resources admitted")
        .collect::<Vec<_>>();
    assert_eq!(reads.len(), 2);
    let shared_read = reads
        .iter()
        .find(|event| event.context["conversion"]["shared_state"] == "COMMITTED")
        .context("normal CLI did not consume its shared conversion")?;
    assert_eq!(shared_read.context["conversion"]["operation_id"], operation);
    let physical = shared_read.context["conversion"]["physical"]["path"]
        .as_str()
        .context("physical read witness missing")?;
    assert!(Path::new(physical).extension().is_none());
    assert_ne!(
        shared_read.context["conversion"]["physical"]["checksum"],
        original.checksum
    );
    assert!(original.matches_file()?);
    assert_eq!(fs::read_to_string(&original.path)?, text);
    assert_eq!(
        db.generation_head(OutputGroup::De, db.project_id())?,
        Some(legacy.clone())
    );
    assert_eq!(
        db.generation_heads_for_group(OutputGroup::Quant)?,
        quant_heads
    );
    for head in [&legacy, &baseline, &local, &shared_head] {
        assert!(db.verify_generation_head(head)?);
    }
    let heads = db.generation_heads()?;
    corr(root.path(), &original.path, "pearson", "dense");
    assert_eq!(db.generation_heads()?, heads);
    assert_eq!(
        db.list_events(1000)?
            .iter()
            .filter(|event| event.message == "converted adjustment resources admitted")
            .count(),
        2,
        "healthy reuse must not invoke another adjustment"
    );
    rusqlite::Connection::open(db.path())?.execute(
        "UPDATE generation_shared_representations SET descriptor_sha256=?1 WHERE operation_id=?2",
        rusqlite::params!["f".repeat(64), operation],
    )?;
    let failed = command(
        root.path(),
        &[
            "corr",
            "--matrix",
            &original.path,
            "--adjust",
            "none",
            "--geneset",
            "all",
            "--method",
            "kendall",
            "--out",
            "dense",
        ],
    );
    assert!(
        !failed.status.success(),
        "damaged required conversion must not fall back to the healthy original"
    );
    assert_eq!(db.generation_heads()?, heads);
    assert_eq!(adjusted(&db, &shared_head)?, expected);
    assert!(original.matches_file()?);
    Ok(())
}
