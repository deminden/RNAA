//! Strict request validation must check native quantification, not just supplied tables.
use crate::support::catalog::generation_head;
use crate::support::commands;
use crate::support::native_count_fixture;
use crate::support::project::save_config;
use rnaa_storage::{ProjectConfig, error::Condition};
use std::fs;

#[test]
fn current_request_rejects_changed_native_quantification_settings() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let (paths, db) = native_count_fixture::setup(root);
    commands::success(root, &["quant", "--fastq-retention", "both"]);
    commands::success(root, &["normalize", "--design", "~ 1"]);
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    config.deseq2.design = "~ 1".into();
    config.save(&paths.config_path).unwrap();
    commands::success(root, &["export", "--what", "counts", "--require-current"]);
    config.quant.single_fragment_length += 20.0;
    save_config(&paths, &db, &config);
    let export_counts = &["export", "--what", "counts", "--require-current"];
    commands::fails_with_condition(root, export_counts, Condition::InputChanged);
    config.quant.single_fragment_length -= 20.0;
    save_config(&paths, &db, &config);
    let quant = generation_head(&db, rnaa_storage::generations::OutputGroup::Quant, "RUN1");
    let mut conn = rusqlite::Connection::open(db.path()).unwrap();
    let tx = conn.transaction().unwrap();
    let json: String = tx
        .query_row(
            "SELECT inventory_json FROM artifact_generations WHERE generation_id=?1",
            [&quant.generation_id],
            |row| row.get(0),
        )
        .unwrap();
    let mut seal: serde_json::Value = serde_json::from_str(&json).unwrap();
    seal.as_object_mut().unwrap().remove("lineage_version");
    seal.as_object_mut().unwrap().remove("dependencies");
    fs::write(
        quant.payload_path.parent().unwrap().join("seal.json"),
        serde_json::to_vec_pretty(&seal).unwrap(),
    )
    .unwrap();
    tx.execute(
        "DELETE FROM generation_dependencies WHERE consumer_generation_id=?1",
        [&quant.generation_id],
    )
    .unwrap();
    tx.execute(
        "UPDATE artifact_generations SET inventory_json=?1 WHERE generation_id=?2",
        rusqlite::params![serde_json::to_string(&seal).unwrap(), quant.generation_id],
    )
    .unwrap();
    tx.commit().unwrap();
    commands::fails_with_condition(root, export_counts, Condition::InputChanged);
}
