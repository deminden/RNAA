//! Pruned-input recovery through real HTTP, preprocessing and quantification.
use crate::support::catalog::{
    assert_verified_heads, attempt_count, eligibility, input_binding, run_state,
};
use crate::support::commands;
use crate::support::project::configure_project;
use crate::support::recovery_fixture as fixture;
use commands::{command, success};
use fixture::{Source, altered_reads, assert_history, head, replace};
use rnaa_storage::{ArtifactKind, Database, ProjectConfig, RunState, generations::OutputGroup};
use std::{
    fs,
    path::Path,
    sync::{Arc, atomic::Ordering},
    thread,
};

fn select_alternate_reads(root: &Path, db: &Database, source: &Source) {
    source.alternate.store(true, Ordering::SeqCst);
    let mut run = db.get_run("RUN1").unwrap().unwrap();
    run.remote_files[0].md5 = Some(crate::support::http::publisher_md5(root, &altered_reads()));
    db.upsert_run(&run).unwrap();
}

fn has_fastqs(db: &Database) -> bool {
    db.list_artifacts_for_run(Some("RUN1"))
        .unwrap()
        .iter()
        .any(|item| item.kind.is_raw_fastq() || item.kind.is_trimmed_fastq())
}

#[test]
fn historical_counts_return_without_redownload_after_all_inputs_were_pruned() {
    let (temp, source, paths, db) = fixture::remote_project("none");
    let root = temp.path();
    let original = head(&db, OutputGroup::Quant);
    let seal = original.payload_path.parent().unwrap().join("seal.json");
    let original_seal = fs::read(&seal).unwrap();
    replace(root, "none");
    let replacement = head(&db, OutputGroup::Quant);
    assert_ne!(original, replacement);
    let requests = source.request_count();
    source.failed.store(true, Ordering::SeqCst);
    success(root, &["quant", "--single-fragment-length", "200"]);
    assert_eq!(head(&db, OutputGroup::Quant), original);
    source.assert_requests(requests, &db);
    assert_eq!(fs::read(seal).unwrap(), original_seal);
    assert_verified_heads(&db, &[&replacement]);
    let binding = input_binding(&db, OutputGroup::Quant, "RUN1");
    assert_eq!(binding.generation_id, original.generation_id);
    assert!(
        binding
            .inputs
            .iter()
            .all(|input| !Path::new(&input.path).exists())
    );
    assert!(eligibility(&db, "RUN1").descriptor.eligible());
    success(root, &["quant"]);
    assert_eq!(head(&db, OutputGroup::Quant), original);
    source.assert_requests(requests, &db);
    assert_history(&db, 2, &[OutputGroup::Quant]);
    success(
        root,
        &[
            "lineage",
            "--group",
            "quant",
            "--all-requests",
            "--history",
            "--verify",
        ],
    );
    assert!(
        ProjectConfig::load(&paths.config_path)
            .unwrap()
            .quant
            .preprocess
    );
}

#[test]
fn historical_selection_retains_newer_equivalent_inputs_with_durable_binding_receipts() {
    let (temp, source, _paths, db) = fixture::remote_project("none");
    let root = temp.path();
    let original = head(&db, OutputGroup::Quant);
    replace(root, "both");
    let replacement = head(&db, OutputGroup::Quant);
    let download = head(&db, OutputGroup::Download);
    let preprocessing = head(&db, OutputGroup::Preprocess);
    assert!(has_fastqs(&db));
    let requests = source.request_count();
    success(
        root,
        &[
            "quant",
            "--single-fragment-length",
            "200",
            "--fastq-retention",
            "none",
        ],
    );
    assert_eq!(head(&db, OutputGroup::Quant), original);
    source.assert_requests(requests, &db);
    assert!(!has_fastqs(&db));
    assert_verified_heads(&db, &[&download, &preprocessing]);
    assert!(eligibility(&db, "RUN1").descriptor.eligible());
    success(root, &["quant"]);
    assert_eq!(head(&db, OutputGroup::Quant), original);
    replace(root, "none");
    assert_eq!(head(&db, OutputGroup::Quant), replacement);
    source.assert_requests(requests, &db);
    assert_verified_heads(&db, &[&download, &preprocessing]);
    assert_history(&db, 2, &[OutputGroup::Quant]);
}

#[test]
fn restoring_preprocessing_reuses_old_counts_and_rebinds_its_pruned_report_sources() {
    let (temp, source, _paths, db) = fixture::remote_project("none");
    let root = temp.path();
    let original = head(&db, OutputGroup::Quant);
    let preprocessing = head(&db, OutputGroup::Preprocess);
    success(
        root,
        &["quant", "--no-preprocess", "--fastq-retention", "both"],
    );
    let raw_counts = head(&db, OutputGroup::Quant);
    assert_ne!(raw_counts, original);
    let requests = source.request_count();
    success(
        root,
        &["quant", "--preprocess", "--fastq-retention", "none"],
    );
    assert_eq!(head(&db, OutputGroup::Quant), original);
    assert_eq!(head(&db, OutputGroup::Preprocess), preprocessing);
    source.assert_requests(requests, &db);
    assert!(
        db.generation_input_binding(OutputGroup::Preprocess, "RUN1")
            .unwrap()
            .is_some()
    );
    assert!(eligibility(&db, "RUN1").descriptor.eligible());
    success(root, &["quant"]);
    assert_eq!(head(&db, OutputGroup::Quant), original);
    assert_history(&db, 2, &[OutputGroup::Quant]);
}

#[test]
fn corrupt_historical_counts_cannot_replace_current_counts_when_recovery_fails() {
    let (temp, source, paths, db) = fixture::remote_project("none");
    let root = temp.path();
    let original = head(&db, OutputGroup::Quant);
    replace(root, "none");
    let replacement = head(&db, OutputGroup::Quant);
    let corrupt = original
        .paths(&paths)
        .unwrap()
        .quant_run_dir("RUN1")
        .join("abundance.h5");
    crate::support::shared_analysis::make_writable(&corrupt);
    fs::write(&corrupt, "corrupt historical table").unwrap();
    source.failed.store(true, Ordering::SeqCst);
    let failed = command(root, &["quant", "--single-fragment-length", "200"]);
    assert!(!failed.status.success());
    assert_eq!(head(&db, OutputGroup::Quant), replacement);
    assert_verified_heads(&db, &[&replacement]);
    source.failed.store(false, Ordering::SeqCst);
    success(root, &["quant"]);
    let rebuilt = head(&db, OutputGroup::Quant);
    assert_ne!(rebuilt, original);
    assert_ne!(rebuilt, replacement);
    assert_eq!(rebuilt.request_sha256, original.request_sha256);
    assert_eq!(
        fs::read_to_string(corrupt).unwrap(),
        "corrupt historical table"
    );
    assert_verified_heads(&db, &[&rebuilt]);
}

#[test]
fn an_older_healthy_report_repairs_current_qc_evidence_without_reads_or_network() {
    let (temp, source, _, db) = fixture::remote_project("none");
    let root = temp.path();
    let old_preprocessing = head(&db, OutputGroup::Preprocess);
    replace(root, "none");
    let current_counts = head(&db, OutputGroup::Quant);
    let bad_preprocessing = head(&db, OutputGroup::Preprocess);
    assert_ne!(old_preprocessing, bad_preprocessing);
    let corrupt = bad_preprocessing.preprocess_dir().join("fasterp.json");
    crate::support::shared_analysis::make_writable(&corrupt);
    fs::write(&corrupt, "corrupt current report").unwrap();
    let requests = source.request_count();
    source.failed.store(true, Ordering::SeqCst);
    replace(root, "none");
    assert_eq!(head(&db, OutputGroup::Preprocess), old_preprocessing);
    assert_eq!(head(&db, OutputGroup::Quant), current_counts);
    source.assert_requests(requests, &db);
    assert!(eligibility(&db, "RUN1").descriptor.eligible());
    assert_eq!(
        fs::read_to_string(corrupt).unwrap(),
        "corrupt current report"
    );
}

#[test]
fn changed_local_read_bytes_do_not_reuse_an_earlier_request_with_the_same_options() {
    let (temp, _, db) = fixture::local_project("both");
    let root = temp.path();
    let original = head(&db, OutputGroup::Quant);
    replace(root, "both");
    let raw = db
        .list_artifacts_for_run(Some("RUN1"))
        .unwrap()
        .into_iter()
        .find(|item| item.kind == ArtifactKind::FastqSingle)
        .unwrap();
    let mut changed = fs::read(&raw.path).unwrap();
    fixture::alter_first_base(&mut changed);
    crate::support::shared_analysis::make_writable(std::path::Path::new(&raw.path));
    fs::write(&raw.path, changed).unwrap();
    let metrics = commands::success_metrics(root, &["quant", "--single-fragment-length", "200"]);
    // Recovery validates the original once, followed by preprocessing and mapping.
    assert_eq!(metrics.counters.fastq_decode_passes, 3);
    let current = head(&db, OutputGroup::Quant);
    assert_ne!(current, original);
    assert_ne!(current.request_sha256, original.request_sha256);
    assert_verified_heads(&db, &[&current]);
}

#[test]
fn historical_reuse_preserves_requests_computed_from_retained_trimmed_inputs_only() {
    let (temp, source, paths, db) = fixture::remote_project("trimmed");
    let root = temp.path();
    let original = head(&db, OutputGroup::Quant);
    let requests = source.request_count();
    replace(root, "trimmed");
    let trimmed_only = head(&db, OutputGroup::Quant);
    let manifest: rnaa_storage::StageManifest =
        crate::support::tables::quant_manifest(&trimmed_only.paths(&paths).unwrap(), "RUN1");
    assert_eq!(
        manifest.request_sha256(),
        Some(trimmed_only.request_sha256.as_str())
    );
    assert!(
        manifest
            .input_artifacts
            .iter()
            .all(|input| input.kind.starts_with("FASTQ_TRIMMED_"))
    );
    let preprocess = head(&db, OutputGroup::Preprocess).preprocess_dir();
    let producer: rnaa_storage::StageManifest =
        crate::support::tables::read_json(preprocess.join("rnaa_preprocess_manifest.json"));
    assert_eq!(
        manifest.parameters["input_lineage"],
        serde_json::json!([manifest.input_artifacts, producer.input_artifacts].concat())
    );
    success(root, &["quant", "--single-fragment-length", "200"]);
    assert_eq!(head(&db, OutputGroup::Quant), original);
    replace(root, "none");
    assert_eq!(head(&db, OutputGroup::Quant), trimmed_only);
    source.assert_requests(requests, &db);
    replace(root, "none");
    assert_eq!(head(&db, OutputGroup::Quant), trimmed_only);
    assert_history(&db, 2, &[OutputGroup::Quant]);
}

#[test]
fn competing_history_requests_select_one_result_without_recovery_or_new_payloads() {
    let (temp, source, _paths, db) = fixture::remote_project("none");
    let root = temp.path();
    let original = head(&db, OutputGroup::Quant);
    replace(root, "none");
    let jobs = attempt_count(&db, "quant");
    let requests = source.request_count();
    source.failed.store(true, Ordering::SeqCst);
    let barrier = Arc::new(std::sync::Barrier::new(2));
    let mut handles = Vec::new();
    for _ in 0..2 {
        let root = root.to_path_buf();
        let barrier = barrier.clone();
        handles.push(thread::spawn(move || {
            barrier.wait();
            success(&root, &["quant", "--single-fragment-length", "200"]);
        }));
    }
    for handle in handles {
        handle.join().unwrap();
    }
    assert_eq!(head(&db, OutputGroup::Quant), original);
    source.assert_requests(requests, &db);
    assert_eq!(attempt_count(&db, "quant"), jobs + 1);
    assert_history(&db, 2, &[OutputGroup::Quant]);
}

#[test]
fn local_trimmed_only_history_keeps_its_original_source_proof_after_all_reads_are_pruned() {
    let (temp, _, db) = fixture::local_project("trimmed");
    let root = temp.path();
    let original = head(&db, OutputGroup::Quant);
    replace(root, "none");
    let trimmed_only = head(&db, OutputGroup::Quant);
    replace(root, "none");
    assert_eq!(head(&db, OutputGroup::Quant), trimmed_only);
    success(root, &["quant", "--single-fragment-length", "200"]);
    assert_eq!(head(&db, OutputGroup::Quant), original);
    replace(root, "none");
    assert_eq!(head(&db, OutputGroup::Quant), trimmed_only);
    assert_history(&db, 2, &[OutputGroup::Quant]);
}

#[test]
fn current_source_content_is_checked_against_pruned_count_history_not_only_source_selection() {
    let (temp, source, _paths, db) = fixture::remote_project("none");
    let root = temp.path();
    let original = head(&db, OutputGroup::Quant);
    select_alternate_reads(root, &db, &source);
    success(root, &["quant"]);
    let current = head(&db, OutputGroup::Quant);
    assert_ne!(current, original);
    assert_ne!(current.request_sha256, original.request_sha256);
    // Simulate a retained old head from an earlier version after a new source
    // has been selected and both generations' reads have been lawfully pruned.
    let run = db.get_run("RUN1").unwrap().unwrap();
    let mut lease = rnaa_storage::jobs::JobLease::try_acquire(
        &db,
        rnaa_storage::jobs::JobStage::Quant,
        Some("RUN1"),
        &[run.state],
    )
    .unwrap()
    .unwrap();
    let owned = lease.database();
    owned.set_job_request(&original.request_sha256).unwrap();
    let verified = owned
        .prepare_generation_reuse(&original, &rnaa_storage::Fence::never())
        .unwrap()
        .unwrap();
    owned
        .reattach_generation(verified, &rnaa_storage::Fence::never(), |db| {
            db.set_run_state("RUN1", RunState::QuantDone, None)
        })
        .unwrap();
    lease
        .finish(rnaa_storage::jobs::JobOutcome::Succeeded, None)
        .unwrap();
    drop(lease);
    assert_eq!(head(&db, OutputGroup::Quant), original);
    let requests = source.request_count();
    success(root, &["quant"]);
    assert_eq!(head(&db, OutputGroup::Quant), current);
    source.assert_requests(requests, &db);
    assert_history(&db, 2, &[OutputGroup::Quant]);
}

#[test]
fn restored_download_source_reselects_the_original_preprocessing_and_counts_offline() {
    let (temp, source, _paths, db) = fixture::remote_project("both");
    let root = temp.path();
    let original_download = head(&db, OutputGroup::Download);
    let original_preprocessing = head(&db, OutputGroup::Preprocess);
    let original_counts = head(&db, OutputGroup::Quant);
    let original_sources = db.get_run("RUN1").unwrap().unwrap().remote_files;
    select_alternate_reads(root, &db, &source);
    success(root, &["quant"]);
    let replacement = head(&db, OutputGroup::Quant);
    assert_ne!(replacement, original_counts);
    let requests = source.request_count();
    source.failed.store(true, Ordering::SeqCst);
    let mut run = db.get_run("RUN1").unwrap().unwrap();
    run.remote_files = original_sources;
    db.upsert_run(&run).unwrap();
    success(root, &["download"]);
    assert_eq!(head(&db, OutputGroup::Download), original_download);
    success(root, &["quant"]);
    assert_eq!(head(&db, OutputGroup::Preprocess), original_preprocessing);
    assert_eq!(head(&db, OutputGroup::Quant), original_counts);
    source.assert_requests(requests, &db);
    assert_history(
        &db,
        2,
        &[
            OutputGroup::Download,
            OutputGroup::Preprocess,
            OutputGroup::Quant,
        ],
    );
    assert_verified_heads(&db, &[&replacement]);
}

#[test]
fn pruned_reads_recover_from_a_durable_pending_state_and_publish_exact_dependency_edges() {
    let (temp, source, paths, db) = fixture::remote_project("none");
    let root = temp.path();
    let old = head(&db, OutputGroup::Quant);
    let raw = head(&db, OutputGroup::Download);
    assert!(!has_fastqs(&db));
    configure_project(&paths, &db, |config| {
        config.quant.single_fragment_length = 180.0
    });
    db.set_run_state(
        "RUN1",
        RunState::Resolved,
        Some("simulated stop after recovery planning"),
    )
    .unwrap();
    success(root, &["quant"]);
    let new = head(&db, OutputGroup::Quant);
    let download = head(&db, OutputGroup::Download);
    let preprocess = head(&db, OutputGroup::Preprocess);
    assert_ne!(new.generation_id, old.generation_id);
    assert_ne!(download.generation_id, raw.generation_id);
    source.assert_requests(2, &db);
    let lineage = db.generation_lineage(&new).unwrap();
    assert!(lineage.recorded);
    assert!(
        lineage
            .dependencies
            .iter()
            .any(|d| d.producer_generation_id == download.generation_id)
    );
    assert!(
        lineage
            .dependencies
            .iter()
            .any(|d| d.producer_generation_id == preprocess.generation_id)
    );
    assert!(
        lineage
            .dependencies
            .iter()
            .any(|d| d.input.kind == "REFERENCE_INDEX")
    );
    assert!(
        db.generation_lineage(&preprocess)
            .unwrap()
            .dependencies
            .iter()
            .any(|d| d.producer_generation_id == download.generation_id)
    );
    assert_verified_heads(&db, &[&old, &raw, &new]);
    let report = commands::json_output(
        root,
        &commands::quant_lineage_args("RUN1", &["--history", "--verify"]),
    );
    let entries = report["generations"].as_array().unwrap();
    assert!(entries.len() >= 4);
    assert!(
        entries
            .iter()
            .all(|entry| entry["payload_verified"] == true)
    );
    assert!(
        entries
            .iter()
            .any(|entry| entry["lineage"]["head"]["generation_id"] == new.generation_id)
    );
    success(root, &["quant"]);
    assert_eq!(head(&db, OutputGroup::Quant), new);
    source.assert_requests(2, &db);
}

#[test]
fn retained_trimmed_reads_avoid_redownload_and_reprocessing() {
    let (temp, source, _, db) = fixture::remote_project("trimmed");
    let root = temp.path();
    let old = head(&db, OutputGroup::Quant);
    let processed = head(&db, OutputGroup::Preprocess);
    source.failed.store(true, Ordering::SeqCst);
    let metrics = commands::success_metrics(
        root,
        &[
            "quant",
            "--single-fragment-length",
            "180",
            "--fastq-retention",
            "trimmed",
        ],
    );
    assert_eq!(metrics.counters.fastq_decode_passes, 1);
    assert_eq!(metrics.counters.temp_bytes_written, 0);
    let new = head(&db, OutputGroup::Quant);
    assert_ne!(new.generation_id, old.generation_id);
    assert_eq!(head(&db, OutputGroup::Preprocess), processed);
    source.assert_requests(1, &db);
    assert!(
        db.generation_lineage(&new)
            .unwrap()
            .dependencies
            .iter()
            .any(|d| d.producer_generation_id == processed.generation_id)
    );
    assert_verified_heads(&db, &[&old]);
    replace(root, "trimmed");
    assert_eq!(head(&db, OutputGroup::Quant), new);
    let report_path = processed.preprocess_dir().join("fasterp.json");
    crate::support::shared_analysis::make_writable(&report_path);
    fs::write(report_path, b"corrupt QC report").unwrap();
    let rejected = command(
        root,
        &commands::quant_lineage_args("RUN1", &["--history", "--verify"]),
    );
    assert!(!rejected.status.success());
    let report: serde_json::Value = serde_json::from_slice(&rejected.stdout).unwrap();
    assert!(
        report["generations"]
            .as_array()
            .unwrap()
            .iter()
            .any(|entry| entry["payload_verified"] == false)
    );
    assert!(
        db.verify_generation_head(&new).unwrap(),
        "QC report admission is independent of count payload validity"
    );
}

#[test]
fn disabling_preprocessing_recovers_originals_instead_of_treating_trimmed_reads_as_raw() {
    let (temp, source, paths, db) = fixture::remote_project("trimmed");
    let root = temp.path();
    let previous = head(&db, OutputGroup::Quant);
    let processed = head(&db, OutputGroup::Preprocess);
    success(
        root,
        &["quant", "--no-preprocess", "--fastq-retention", "both"],
    );
    let current = head(&db, OutputGroup::Quant);
    assert_ne!(current.generation_id, previous.generation_id);
    assert_eq!(
        source.request_count(),
        2,
        "{}",
        fs::read_to_string(paths.logs_dir.join("quant.log")).unwrap_or_default()
    );
    assert_eq!(head(&db, OutputGroup::Preprocess), processed);
    let manifest: rnaa_storage::StageManifest =
        crate::support::tables::quant_manifest(&current.paths(&paths).unwrap(), "RUN1");
    assert!(
        manifest
            .input_artifacts
            .iter()
            .all(|file| file.kind == "FASTQ_SINGLE")
    );
    assert_eq!(
        manifest.parameters["request"]["parameters"]["preprocess"],
        false
    );
    assert_verified_heads(&db, &[&previous]);
}

#[test]
fn failed_restaging_preserves_prior_results_and_retry_recovers() {
    let (temp, source, _paths, db) = fixture::remote_project("none");
    let root = temp.path();
    let old = head(&db, OutputGroup::Quant);
    let download = head(&db, OutputGroup::Download);
    source.failed.store(true, Ordering::SeqCst);
    let failed = command(root, &["quant", "--single-fragment-length", "180"]);
    assert!(!failed.status.success());
    assert_eq!(head(&db, OutputGroup::Quant), old);
    assert_eq!(head(&db, OutputGroup::Download), download);
    assert_verified_heads(&db, &[&old]);
    assert!(
        db.list_job_attempts(100)
            .unwrap()
            .iter()
            .any(|a| a.stage.as_str() == "download" && a.state == "FAILED")
    );
    source.failed.store(false, Ordering::SeqCst);
    replace(root, "none");
    assert_ne!(
        head(&db, OutputGroup::Quant).generation_id,
        old.generation_id
    );
    assert_verified_heads(&db, &[&old]);
}

#[test]
fn missing_local_inputs_block_without_erasing_counts_or_running_a_false_replacement() {
    let (temp, _, db) = fixture::local_project("none");
    let root = temp.path();
    let old = head(&db, OutputGroup::Quant);
    let jobs = attempt_count(&db, "quant");
    let failed = command(root, &["quant", "--single-fragment-length", "180"]);
    assert!(!failed.status.success());
    assert_eq!(head(&db, OutputGroup::Quant), old);
    assert_verified_heads(&db, &[&old]);
    assert_eq!(attempt_count(&db, "quant"), jobs);
    fixture::assert_blocked(&db, "counts");
}

#[test]
fn competing_recovery_commands_wait_for_one_replacement_producer() {
    let (temp, source, _paths, db) = fixture::remote_project("none");
    let root = temp.path();
    fixture::compete_for_recovery(
        root,
        &["quant", "--single-fragment-length", "180"],
        &db,
        &source,
    );
    source.assert_requests(2, &db);
    assert_eq!(attempt_count(&db, "quant"), 2);
    assert_eq!(run_state(&db, "RUN1"), RunState::QuantDone);
    assert_eq!(attempt_count(&db, "download"), 2);
}
