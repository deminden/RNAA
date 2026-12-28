//! Strict request validation must check native quantification, not just supplied tables.
use crate::support::catalog::{generation_head, seal_path};
use crate::support::commands;
use crate::support::native_count_fixture;
use crate::support::project::save_config;
use crate::support::project::temporary_project;
use rnaa_storage::error::Condition;
use std::fs;

#[test]
fn current_request_rejects_changed_native_quantification_settings() {
    let (temp, paths, db) = temporary_project(native_count_fixture::setup);
    let root = temp.path();
    commands::success(root, &["quant", "--fastq-retention", "both"]);
    commands::success(root, &["normalize", "--design", "~ 1"]);
    let mut config = crate::support::project::edit_project_config(&paths, |config| {
        config.deseq2.design = "~ 1".into()
    });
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
        seal_path(&quant.payload_path),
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

#[test]
fn counts_made_with_other_settings_survive_and_the_error_names_them() {
    let (temp, paths, db) = temporary_project(native_count_fixture::setup);
    let root = temp.path();
    commands::success(root, &["quant", "--fastq-retention", "both"]);
    let counts = generation_head(&db, rnaa_storage::generations::OutputGroup::Quant, "RUN1");
    let normalize = &["normalize", "--design", "~ 1"];
    let mut config = crate::support::project::edit_project_config(&paths, |_| {});
    let original = config.quant.single_fragment_length;
    config.quant.single_fragment_length = original + 20.0;
    save_config(&paths, &db, &config);
    let output = commands::command(root, normalize);
    assert!(!output.status.success());
    let message = String::from_utf8_lossy(&output.stderr);
    for part in [
        format!(
            "single_fragment_length: counts {original}, rnaa.toml {}",
            original + 20.0
        ),
        format!("set quant.single_fragment_length = {original} in rnaa.toml"),
    ] {
        assert!(message.contains(&part), "{message}");
    }
    // The refusal keeps the counts, so correcting the file is enough.
    config.quant.single_fragment_length = original;
    save_config(&paths, &db, &config);
    commands::success(root, normalize);
    assert_eq!(
        generation_head(&db, rnaa_storage::generations::OutputGroup::Quant, "RUN1"),
        counts
    );
}
