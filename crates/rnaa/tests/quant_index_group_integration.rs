//! Quant worker waves share one lazy index without changing scientific reuse.
use crate::support::catalog::assert_no_generation;
use crate::support::catalog::published_paths;
use crate::support::catalog::{assert_run_failure_conditions, generation_head, run_state};
use crate::support::commands;
use crate::support::quant as quant_support;
use commands::{command, success, success_metrics};
use quant_support::{FOUR_RUNS, QUANT_TWO_CPUS, record_raw, set_memory, setup};
use rnaa_storage::error::Condition;
use rnaa_storage::{Database, ProjectConfig, ProjectPaths, RunState, generations::OutputGroup};
use std::{collections::BTreeSet, fs};

fn index_groups(paths: &ProjectPaths, db: &Database, runs: &[&str]) -> BTreeSet<String> {
    let paths = published_paths(paths, db);
    let reference = db.selected_reference().unwrap().unwrap();
    runs.iter()
        .map(|run| {
            let manifest: serde_json::Value = serde_json::from_slice(
                &fs::read(
                    crate::support::tables::quant_manifest_path(&paths, run),
                )
                .unwrap_or_else(|error| {
                    panic!(
                        "cannot read quantification manifest for {run}: {error}; run: {:?}; head: {:?}",
                        db.get_run(run),
                        db.generation_head(OutputGroup::Quant, run),
                    )
                }),
            )
            .unwrap();
            let info = &manifest["parameters"]["index_execution"];
            assert_eq!(info["load_attempts"], 1);
            assert_eq!(info["successful_loads"], 1);
            assert_eq!(
                info["index_sha256"],
                reference.index.checksum
            );
            info["group_id"].as_str().unwrap().to_string()
        })
        .collect()
}

#[cfg(unix)]
fn concurrent_quant<'a>(options: &[&'a str]) -> Vec<&'a str> {
    let mut args = QUANT_TWO_CPUS.to_vec();
    args.extend(["--workers", "2"]);
    args.extend_from_slice(options);
    args
}

#[test]
fn committed_reference_index_cache_survives_restart_and_audit_rehashes() -> anyhow::Result<()> {
    use std::{path::Path, time::Duration};

    let root = tempfile::tempdir()?;
    let (_, db) = setup(root.path(), false);
    let selected = db.selected_reference()?.unwrap();
    let catalog = rusqlite::Connection::open(db.path())?;
    let generation = &selected.generation.generation_id;
    let (payload_files, payload_bytes): (i64, i64) = catalog.query_row(
        "SELECT count(*), sum(bytes) FROM generation_files WHERE generation_id=?1",
        [generation],
        |row| Ok((row.get(0)?, row.get(1)?)),
    )?;
    let payload_bytes = u64::try_from(payload_bytes)?;
    catalog.execute("DELETE FROM reference_index_digests", [])?;

    let measure = |args: &[&str]| {
        let counters = success_metrics(root.path(), args).counters;
        (counters.digest_bytes_index, counters.sha256_bytes)
    };

    // Very recent writes are deliberately ineligible for caching. Repeat
    // preparation until the observed identity is old enough on this filesystem.
    assert!(measure(&["refs", "prepare"]).1 >= payload_bytes);
    let warm = |generation: &str| -> anyhow::Result<()> {
        let start = std::time::Instant::now();
        loop {
            let present: i64 = catalog.query_row(
                "SELECT count(*) FROM reference_index_digests WHERE generation_id=?1",
                [generation],
                |row| row.get(0),
            )?;
            if present == payload_files {
                return Ok(());
            }
            anyhow::ensure!(
                start.elapsed() < Duration::from_secs(5),
                "reference digest cache never warmed"
            );
            measure(&["refs", "prepare"]);
        }
    };
    warm(generation)?;
    assert_eq!(measure(&["quant", "--threads", "1"]).0, 0);
    let (index_bytes, all_bytes) = measure(&["lineage", "--group", "refs", "--verify"]);
    assert_eq!(index_bytes, selected.index.bytes);
    assert!(all_bytes >= payload_bytes);
    catalog.execute(
        "UPDATE reference_index_digests SET sha256=?1",
        ["0".repeat(64)],
    )?;
    assert_eq!(measure(&["refs", "prepare"]).0, selected.index.bytes);
    assert_eq!(measure(&["refs", "prepare"]).0, 0);

    let index = Path::new(&selected.index.path);
    let written_at = fs::metadata(index)?.modified()?;
    let mut damaged = fs::read(index)?;
    damaged[0] ^= 1;
    crate::support::shared_analysis::make_writable(index);
    fs::write(index, damaged)?;
    fs::File::open(index)?.set_modified(written_at + Duration::from_secs(3))?;
    assert!(
        !command(root.path(), &["lineage", "--group", "refs", "--verify"])
            .status
            .success()
    );
    assert!(measure(&["refs", "prepare"]).0 >= selected.index.bytes);
    let repaired = db.selected_reference()?.unwrap();
    assert_ne!(repaired.generation, selected.generation);
    warm(&repaired.generation.generation_id)?;

    let mapping = Path::new(&repaired.mapping.path);
    let original = fs::read(mapping)?;
    let mut damaged = original.clone();
    damaged[0] ^= 1;
    let metadata = fs::metadata(mapping)?;
    crate::support::shared_analysis::make_writable(mapping);
    fs::write(mapping, damaged)?;
    fs::File::open(mapping)?.set_modified(metadata.modified()?)?;
    fs::set_permissions(mapping, metadata.permissions())?;
    success(root.path(), &["refs", "prepare"]);
    let repaired_again = db.selected_reference()?.unwrap();
    assert_ne!(repaired_again.generation, repaired.generation);
    assert_eq!(fs::read(repaired_again.mapping.path)?, original);
    Ok(())
}

#[test]
fn index_peak_limit_rejects_new_quantification_and_preserves_healthy_reuse() {
    let root = tempfile::tempdir().unwrap();
    let (paths, db) = setup(root.path(), false);
    set_memory(&paths, &db, 1);
    let args = QUANT_TWO_CPUS;
    let runs = FOUR_RUNS;
    let before = db
        .list_events(1)
        .unwrap()
        .first()
        .map_or(0, |event| event.id);
    commands::failure(root.path(), args);
    assert_run_failure_conditions(&db, before, "quant", &runs, Condition::ResourceRefused);
    for run in runs {
        assert_eq!(run_state(&db, run), RunState::QuantFailed);
        assert_no_generation(&db, OutputGroup::Quant, run);
    }
    set_memory(&paths, &db, 512);
    success(root.path(), args);
    let current = published_paths(&paths, &db);
    let manifest: serde_json::Value = crate::support::tables::quant_manifest(&current, "RUN1");
    assert_eq!(
        manifest["parameters"]["index_execution"]["layout_plan"]["transcripts"],
        1
    );
    let heads = db.generation_heads().unwrap();
    let attempts = db.list_job_attempts(100).unwrap().len();
    set_memory(&paths, &db, 1);
    success(root.path(), args);
    assert_eq!(db.generation_heads().unwrap(), heads);
    assert_eq!(db.list_job_attempts(100).unwrap().len(), attempts);
}

#[test]
fn all_worker_waves_share_one_index_and_resource_changes_preserve_reuse() {
    let root = tempfile::tempdir().unwrap();
    let (paths, db) = setup(root.path(), false);
    success(root.path(), &concurrent_quant(&[]));
    let runs = FOUR_RUNS;
    assert_eq!(index_groups(&paths, &db, &runs).len(), 1);
    for run in runs {
        assert_eq!(run_state(&db, run), RunState::QuantDone);
    }
    let heads = db.generation_heads().unwrap();
    let attempts = db.list_job_attempts(100).unwrap().len();
    let rejected = command(root.path(), &["quant", "--match-cache-mb", "0"]);
    assert!(!rejected.status.success());
    assert_eq!(db.generation_heads().unwrap(), heads);
    assert_eq!(
        ProjectConfig::load(&paths.config_path)
            .unwrap()
            .quant
            .match_cache_mb,
        64
    );
    success(
        root.path(),
        &[
            "quant",
            "--worker-budget",
            "1",
            "--threads",
            "1",
            "--workers",
            "1",
            "--match-cache-mb",
            "4",
        ],
    );
    assert_eq!(db.generation_heads().unwrap(), heads);
    assert_eq!(db.list_job_attempts(100).unwrap().len(), attempts);
    let original = index_groups(&paths, &db, &runs);
    success(root.path(), &concurrent_quant(&["--strand", "forward"]));
    let changed = index_groups(&paths, &db, &runs);
    assert_eq!(changed.len(), 1);
    assert_ne!(changed, original);
    success(root.path(), &["quant", "--strand", "unstranded"]);
    assert_eq!(index_groups(&paths, &db, &runs), original);
    for head in heads
        .into_iter()
        .filter(|head| head.output_group == OutputGroup::Quant)
    {
        assert_eq!(
            generation_head(&db, OutputGroup::Quant, &head.subject),
            head
        );
    }
}

#[test]
fn auto_strand_replays_the_sample_and_records_the_applied_orientation() -> anyhow::Result<()> {
    let root = tempfile::tempdir()?;
    let (paths, db) = setup(root.path(), false);
    let runs = FOUR_RUNS;
    for run in runs {
        let raw = paths.raw_run_dir(run).join("reads.fastq");
        let reads = fs::read_to_string(&raw)?.repeat(150);
        fs::write(&raw, reads)?;
        record_raw(&db, run, &raw);
    }
    let execution = success_metrics(
        root.path(),
        &[
            "quant",
            "--strand",
            "auto",
            "--worker-budget",
            "1",
            "--threads",
            "1",
        ],
    );
    assert_eq!(execution.counters.fastq_decode_passes, 4);
    let paths = paths.with_generation_heads(&db)?;
    for run in runs {
        let manifest: serde_json::Value = crate::support::tables::quant_manifest(&paths, run);
        let parameters = &manifest["parameters"];
        let orientation = &parameters["library_orientation"];
        assert_eq!(parameters["strand"], "auto");
        assert_eq!(orientation["sampled_fragments"], 150);
        assert_eq!(orientation["forward_only"], 150);
        assert_eq!(orientation["inferred"], "forward");
        assert_eq!(orientation["applied"], "forward");
        assert_eq!(parameters["fastq_execution"]["fragments"], 150);
        assert!(db.verify_generation(OutputGroup::Quant, run)?);
    }
    Ok(())
}

#[test]
fn one_bad_input_does_not_discard_other_workers_shared_index_or_successful_outputs() {
    let root = tempfile::tempdir().unwrap();
    let (paths, db) = setup(root.path(), true);
    let result = command(root.path(), &concurrent_quant(&[]));
    assert!(!result.status.success());
    let good = ["RUN1", "RUN2", "RUN3"];
    for run in good {
        let record = db.get_run(run).unwrap().unwrap();
        assert_eq!(
            record.state,
            RunState::QuantDone,
            "healthy worker {run} did not complete: {record:?}\nstdout: {}\nstderr: {}\nquant log: {}",
            String::from_utf8_lossy(&result.stdout),
            String::from_utf8_lossy(&result.stderr),
            fs::read_to_string(root.path().join("logs/quant.log")).unwrap_or_default(),
        );
    }
    let groups = index_groups(&paths, &db, &good);
    assert_eq!(groups.len(), 1);
    let heads = good
        .iter()
        .map(|run| generation_head(&db, OutputGroup::Quant, run))
        .collect::<Vec<_>>();
    assert_eq!(run_state(&db, "RUN4"), RunState::QuantFailed);
    let raw = paths.raw_run_dir("RUN4").join("reads.fastq");
    fs::copy(paths.raw_run_dir("RUN1").join("reads.fastq"), &raw).unwrap();
    record_raw(&db, "RUN4", &raw);
    db.set_run_state("RUN4", RunState::Verified, None).unwrap();
    success(
        root.path(),
        &["quant", "--worker-budget", "1", "--threads", "1"],
    );
    assert_eq!(run_state(&db, "RUN4"), RunState::QuantDone);
    assert_eq!(index_groups(&paths, &db, &good), groups);
    for head in heads {
        assert_eq!(
            generation_head(&db, OutputGroup::Quant, &head.subject),
            head
        );
    }
}
