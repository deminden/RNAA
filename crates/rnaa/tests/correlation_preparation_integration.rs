//! Native model admission waits retain scalar plans, never decoded model state.
use crate::support;
use crate::support::catalog::project_head;
use crate::support::commands::{corr_on_matrix, corr_residualized, measured_command};
use crate::support::project::edit_project_config;
use crate::support::worker::{
    assert_no_reservations, assert_only_reservation, block_memory, fail_capacity_wait,
    private_pool, waiting_for_capacity,
};
use rnaa_storage::{
    ProjectConfig,
    generations::OutputGroup,
    metadata::{ColumnSpec, ColumnType},
    resources::{ResourcePool, ResourceRequest},
};
use std::{fs, io::Read, path::Path};
use support::native::success;

#[test]
fn mincorr_methods_publish_native_edges_with_method_specific_columns() {
    let (root, paths, db) = crate::support::native::temporary_project();
    success(root.path(), &["normalize"]);
    for (method, header) in [
        ("gaussian-rank", "gene_a\tgene_b\tr\tp_value\tq_value"),
        ("dcor", "gene_a\tgene_b\tr"),
        ("xi", "gene_a\tgene_b\tr"),
    ] {
        success(
            root.path(),
            &[
                "corr",
                "--method",
                method,
                "--adjust",
                "none",
                "--geneset",
                "all",
                "--out",
                "edges:topk=2",
            ],
        );
        let head = project_head(&db, OutputGroup::Corr);
        let edges = head
            .paths(&paths)
            .unwrap()
            .corr_project_dir(db.project_id())
            .join("edges_topk.h5");
        let source = rnaa_storage::ManifestArtifact::snapshot("CORR_EDGES", &edges).unwrap();
        let fence = rnaa_storage::Fence::never();
        let mut reader =
            rnaa_stages::analysis_tables::TextTableReader::open(&source, &fence).unwrap();
        let mut table = String::new();
        reader.read_to_string(&mut table).unwrap();
        reader.finish().unwrap();
        assert_eq!(table.lines().next(), Some(header), "{method}");
        assert!(table.lines().count() > 1, "{method} produced no edges");
    }
}

#[test]
fn larger_exact_source_cache_validation_is_admitted_without_refitting_or_new_generation() {
    let (root, paths, db) = crate::support::native::temporary_project();
    success(root.path(), &["normalize"]);
    let original = fs::read_to_string(paths.samplesheet_path()).unwrap();
    let mut expanded = String::new();
    for (index, line) in original.lines().enumerate() {
        expanded.push_str(line);
        expanded.push('\t');
        if index == 0 {
            expanded.push_str("large_group");
        } else {
            expanded.push_str(if index <= 4 { "control_" } else { "treated_" });
            expanded.push_str(&"x".repeat(20 * 1024));
        }
        expanded.push('\n');
    }
    fs::write(paths.samplesheet_path(), expanded).unwrap();
    let mut config = ProjectConfig::load(&paths.config_path).unwrap();
    config
        .metadata
        .columns
        .insert("large_group".into(), ColumnSpec::new(ColumnType::Factor));
    config.resources =
        crate::support::worker::test_resources(&root.path().join("pool"), 1, 512, 20);
    config.save(&paths.config_path).unwrap();
    let args = corr_residualized("~ large_group", "all", "edges:topk=5");
    success(root.path(), &args);
    let head = project_head(&db, OutputGroup::Corr);
    let descriptor = head
        .paths(&paths)
        .unwrap()
        .corr_project_dir(db.project_id())
        .join("rnaa_corr_request.json");
    assert!(
        fs::metadata(descriptor).unwrap().len() > 128 * 1024,
        "fixture did not exceed the bounded-cache envelope"
    );
    let events = db.list_events(1000).unwrap();
    assert!(
        events
            .iter()
            .all(|event| event.message != "model cache resources admitted"),
        "first correlation should fit directly when there are no cached results"
    );
    let fitted = events
        .iter()
        .filter(|event| event.message == "model preparation resources admitted")
        .count();
    let pool = ResourcePool::open(Path::new(&config.resources.pool_root)).unwrap();
    let held = crate::support::worker::block_as(
        &pool,
        &config,
        root.path(),
        "cache-blocker",
        "test.cache",
        ResourceRequest::compute(1, 0),
    );
    let (mut worker, attempt) = waiting_for_capacity(
        &db,
        root.path(),
        "corr",
        "corr.metadata-inspect",
        support::commands::root_command(root.path()).args(args),
    );
    assert_only_reservation(&pool, &held);
    drop(held);
    worker.assert_success(root.path(), "cache validation worker");
    assert_no_reservations(&pool);
    assert_eq!(project_head(&db, OutputGroup::Corr), head);
    let events = db.list_events(1000).unwrap();
    assert!(
        events
            .iter()
            .any(|event| event.message == "model cache resources admitted"
                && event.context["attempt_id"] == attempt)
    );
    assert_eq!(
        events
            .iter()
            .filter(|event| event.message == "model preparation resources admitted")
            .count(),
        fitted,
        "a verified cache hit repeated the native correlation model fit"
    );
    assert!(db.verify_generation_head(&head).unwrap());
}
#[test]
fn model_planning_releases_claims_before_fitting_and_rechecks_sources_after_waits() {
    let root = tempfile::tempdir().unwrap();
    let matrix = root.path().join("external.tsv");
    let (paths, db, previous) = support::native::correlation_baseline(root.path(), Some(&matrix));
    let original = fs::read(&matrix).unwrap();
    let (config, pool) = private_pool(&paths, root.path(), 1, 512);
    let available = 72 * 1024 * 1024;
    let blocked = config.resources.memory_mb * 1024 * 1024 - available;
    let count = || {
        support::catalog::read_catalog(&db)
            .query_row("SELECT COUNT(*) FROM artifact_generations", [], |row| {
                row.get::<_, i64>(0)
            })
            .unwrap()
    };
    let args = corr_on_matrix(
        &matrix,
        corr_residualized("~ condition", "all", "edges:topk=6"),
    );
    for mode in ["cancel", "change", "success"] {
        let held = block_memory(&pool, &config, root.path(), blocked);
        let initial_generations = count();
        let metrics = root.path().join(format!("{mode}.json"));
        let (mut worker, attempt) = waiting_for_capacity(
            &db,
            root.path(),
            "corr",
            "corr.model-prepare",
            measured_command(root.path(), &metrics).args(&args),
        );
        assert!(db.list_events(1000).unwrap().iter().any(|event| {
            event.message == "model preparation resources planned"
                && event.context["attempt_id"] == attempt
                && event.context["memory_bytes"].as_u64().unwrap() > available
        }));
        assert_only_reservation(&pool, &held);
        assert_eq!(
            count(),
            initial_generations,
            "generation began before fitting capacity was admitted"
        );
        if mode != "success" {
            fail_capacity_wait(
                (worker, attempt),
                (&db, &pool),
                held,
                &metrics,
                (mode == "change").then_some(|| {
                    let mut altered = original.clone();
                    let begin = altered.iter().position(|b| *b == b'\n').unwrap() + 1;
                    let offset = altered[begin..]
                        .iter()
                        .position(u8::is_ascii_digit)
                        .unwrap()
                        + begin;
                    altered[offset] = if altered[offset] == b'1' { b'2' } else { b'1' };
                    fs::write(&matrix, altered).unwrap();
                }),
            );
            if mode == "change" {
                fs::write(&matrix, &original).unwrap();
            }
            assert_eq!(project_head(&db, OutputGroup::Corr), previous);
            assert_eq!(count(), initial_generations);
        } else {
            drop(held);
            worker.assert_success(root.path(), "model preparation worker");
            assert_no_reservations(&pool);
            let head = project_head(&db, OutputGroup::Corr);
            assert_ne!(head.generation_id, previous.generation_id);
            assert!(
                !head
                    .payload_path
                    .join("metadata/.rnaa_corr_request_work.json")
                    .exists()
            );
            assert!(head.payload_path.join("corr/model_design.json").is_file());
            assert!(db.verify_generation_head(&head).unwrap());
            // Exact-source cached models do not require a functioning work pool.
            let invalid = root.path().join("not-a-pool");
            fs::write(&invalid, "file").unwrap();
            edit_project_config(&paths, |config| {
                config.resources.pool_root = invalid.display().to_string();
                config.resources.memory_mb = 1;
            });
            success(root.path(), &args);
            assert_eq!(project_head(&db, OutputGroup::Corr), head);
        }
    }
}
