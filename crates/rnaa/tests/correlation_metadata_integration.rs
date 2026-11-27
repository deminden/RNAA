//! Large upstream metadata is admitted before decode and rechecked after waits.
use crate::support;
use crate::support::catalog::project_head;
use crate::support::commands::{corr_unadjusted, fails_with_condition, measured_command};
use crate::support::worker::{
    assert_no_reservations, assert_only_reservation, block_memory, fail_capacity_wait,
    private_pool, waiting_for_capacity,
};
use rnaa_storage::{
    ProjectConfig,
    error::{Condition, condition},
    generations::OutputGroup,
};
use std::fs;

fn exercise(custom: bool) {
    let root = tempfile::tempdir().unwrap();
    let matrix = root.path().join("external.tsv");
    let (paths, db, previous) =
        support::native::correlation_baseline(root.path(), custom.then_some(matrix.as_path()));
    let original = fs::read_to_string(paths.samplesheet_path()).unwrap();
    let mut larger = String::new();
    for (index, line) in original.lines().enumerate() {
        larger.push_str(line);
        larger.push('\t');
        larger.push_str(if index == 0 { "notes" } else { "N" });
        if index > 0 {
            larger.push_str(&"N".repeat(32 * 1024));
        }
        larger.push('\n');
    }
    fs::write(paths.samplesheet_path(), &larger).unwrap();
    let (mut config, pool) = private_pool(&paths, root.path(), 1, 512);
    // Leave room for the fixed-buffer scan and block the decoded table.
    let available = 72 * 1024 * 1024;
    let held_bytes = config.resources.memory_mb * 1024 * 1024 - available;
    let generations = || {
        support::catalog::read_catalog(&db)
            .query_row(
                "SELECT COUNT(*) FROM artifact_generations WHERE output_group='corr'",
                [],
                |row| row.get::<_, i64>(0),
            )
            .unwrap()
    };
    let mut args = corr_unadjusted("all", "edges:topk=6").to_vec();
    if custom {
        args.extend(["--matrix", matrix.to_str().unwrap()]);
    }
    for mode in ["cancel", "source", "catalog", "success"] {
        let held = block_memory(&pool, &config, root.path(), held_bytes);
        let before = generations();
        let metrics = root.path().join(format!("metadata-{mode}.json"));
        let (mut worker, attempt) = waiting_for_capacity(
            &db,
            root.path(),
            "corr",
            "corr.metadata-prepare",
            measured_command(root.path(), &metrics).args(&args),
        );
        assert!(
            db.list_events(1000).unwrap().iter().any(|event| {
                event.message == "metadata resources planned"
                    && event.context["attempt_id"] == attempt
                    && event.context["memory_bytes"].as_u64().unwrap() > available
            }),
            "metadata planning event missing for {attempt}"
        );
        assert_only_reservation(&pool, &held);
        assert_eq!(
            generations(),
            before,
            "generation created before metadata admission"
        );
        let staging = fs::read_dir(&paths.support_dir)
            .unwrap()
            .filter_map(Result::ok)
            .find(|entry| {
                entry
                    .file_name()
                    .to_string_lossy()
                    .starts_with("rnaa-corr-metadata-")
            })
            .expect("owned metadata staging directory missing");
        assert!(
            fs::read_dir(staging.path()).unwrap().next().is_none(),
            "metadata files were written before admission"
        );
        if mode == "success" {
            drop(held);
            worker.assert_success(root.path(), "metadata worker");
            assert_no_reservations(&pool);
            let current = project_head(&db, OutputGroup::Corr);
            assert_ne!(current, previous);
            assert!(db.verify_generation_head(&current).unwrap());
            assert!(
                db.list_events(1000)
                    .unwrap()
                    .iter()
                    .any(|event| event.message == "metadata resources admitted"
                        && event.context["attempt_id"] == attempt)
            );
        } else {
            let mut restore = None;
            fail_capacity_wait(
                (worker, attempt),
                (&db, &pool),
                held,
                &metrics,
                (mode != "cancel").then_some(|| match mode {
                    "source" => {
                        fs::write(paths.samplesheet_path(), larger.replacen('N', "M", 1)).unwrap();
                    }
                    "catalog" => {
                        let old = db.get_run("RUN1").unwrap().unwrap();
                        let mut changed = old.clone();
                        changed
                            .metadata
                            .insert("operational_note".into(), "x".repeat(4096));
                        db.upsert_run(&changed).unwrap();
                        restore = Some(old);
                    }
                    _ => unreachable!(),
                }),
            );
            if let Some(old) = restore {
                db.upsert_run(&old).unwrap();
            }
            fs::write(paths.samplesheet_path(), &larger).unwrap();
            assert_eq!(project_head(&db, OutputGroup::Corr), previous);
            assert_eq!(generations(), before);
        }
        assert!(db.verify_generation_head(&previous).unwrap());
    }
    let healthy = project_head(&db, OutputGroup::Corr);
    config = ProjectConfig::load(&paths.config_path).unwrap();
    config.resources.memory_mb = 1;
    config.save(&paths.config_path).unwrap();
    fails_with_condition(root.path(), &args, Condition::ResourceRefused);
    assert_eq!(project_head(&db, OutputGroup::Corr), healthy);
    assert!(db.verify_generation_head(&healthy).unwrap());
    assert_no_reservations(&pool);
}
#[test]
fn producer_metadata_waits_without_cpu_and_rejects_changed_sources_or_catalogs() {
    exercise(false);
}
#[test]
fn custom_metadata_waits_without_cpu_and_rejects_changed_sources_or_catalogs() {
    exercise(true);
}

#[test]
fn small_metadata_preparation_retries_with_admission_after_catalog_refusal() -> anyhow::Result<()> {
    let root = tempfile::tempdir()?;
    let (_paths, db, previous) = support::native::correlation_baseline(root.path(), None);
    let admissions = || -> anyhow::Result<usize> {
        Ok(db
            .list_events(200)?
            .iter()
            .filter(|event| event.message == "metadata resources admitted")
            .count())
    };
    let before = admissions()?;
    let catalog = rusqlite::Connection::open(db.path())?;
    catalog.execute(
        "INSERT INTO run_metadata (project_id, run_accession, field_name, field_value, updated_at)
         VALUES (?1, 'RUN1', 'operational_note', ?2, ?3)",
        rusqlite::params![
            db.project_id(),
            "x".repeat(128 * 1024),
            rnaa_storage::util::now_rfc3339()
        ],
    )?;
    let mut limits = db.publication_metadata_plan()?.limits;
    assert!(
        limits.max_json_bytes <= 768 * 1024,
        "fixture must try the startup allowance"
    );
    limits.max_json_bytes = 128 * 1024;
    let bounded = db.with_inspection_limits(limits)?;
    let error = bounded.get_run("RUN1").unwrap_err();
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));

    support::commands::success(root.path(), &corr_unadjusted("all", "edges:topk=5"));
    assert_eq!(admissions()?, before + 1);
    assert_eq!(project_head(&db, OutputGroup::Corr), previous);
    assert!(db.verify_generation_head(&previous)?);
    Ok(())
}
