//! Reconstruct missing QC evidence independently of valid count payloads.
use crate::support::catalog::{
    assert_verified_heads, committed_history, eligibility, preprocess_qc,
};
use crate::support::commands;
use crate::support::recovery_fixture as fixture;
use commands::{command, success};
use fixture::{Source, head, setup, setup_with_checksum};
use rnaa_storage::{Database, generations::OutputGroup};
use std::{fs, path::Path, sync::atomic::Ordering};

fn report(db: &Database) -> std::path::PathBuf {
    head(db, OutputGroup::Preprocess)
        .preprocess_dir()
        .join("fasterp.json")
}
fn assert_admitted(db: &Database) {
    assert!(eligibility(db, "RUN1").descriptor.eligible());
}
fn recover(root: &Path) {
    let output = command(root, &["quant"]);
    assert!(
        output.status.success(),
        "{}\n{}\n{:?}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr),
        Database::open(root).unwrap().list_job_attempts(50).unwrap(),
    );
}

#[test]
fn missing_or_corrupt_only_report_is_rebuilt_after_all_reads_are_pruned_without_refitting_counts() {
    for corrupt in [false, true] {
        let (temp, source, _, db) = fixture::remote_project("none");
        let root = temp.path();
        let counts = head(&db, OutputGroup::Quant);
        let original = head(&db, OutputGroup::Preprocess);
        let damaged = report(&db);
        let seal = counts.payload_path.parent().unwrap().join("seal.json");
        let sealed = fs::read(&seal).unwrap();
        if corrupt {
            crate::support::shared_analysis::make_writable(&damaged);
            fs::write(&damaged, "damaged report").unwrap();
        } else {
            fs::remove_file(&damaged).unwrap();
        }
        recover(root);
        assert_eq!(head(&db, OutputGroup::Quant), counts);
        fixture::assert_history(&db, 1, &[OutputGroup::Quant]);
        assert_eq!(fs::read(&seal).unwrap(), sealed);
        assert_ne!(head(&db, OutputGroup::Preprocess), original);
        assert!(
            db.verify_generation(OutputGroup::Preprocess, "RUN1")
                .unwrap()
        );
        assert_verified_heads(&db, &[&counts]);
        assert_admitted(&db);
        source.assert_requests(2, &db);
        let plan = db
            .list_events(100)
            .unwrap()
            .into_iter()
            .find(|event| event.message == "planned QC report recovery")
            .unwrap();
        assert_eq!(plan.context["purpose"], "qc_report");
        assert_eq!(plan.context["action"], "download");
        assert_eq!(damaged.exists(), corrupt);
        if corrupt {
            assert_eq!(fs::read_to_string(&damaged).unwrap(), "damaged report");
        }
        success(root, &["quant"]);
        assert_eq!(head(&db, OutputGroup::Quant), counts);
        source.assert_requests(2, &db);
    }
}

#[test]
fn retained_originals_rebuild_report_locally_and_preserve_original_counts() {
    let source = Source::new();
    for origin in [None, Some(&source)] {
        let temp = tempfile::tempdir().unwrap();
        let root = temp.path();
        let (_, db) = setup(root, origin, "both");
        let counts = head(&db, OutputGroup::Quant);
        let original = head(&db, OutputGroup::Preprocess);
        let damaged = report(&db);
        crate::support::shared_analysis::make_writable(&damaged);
        fs::write(damaged, "damaged report").unwrap();
        let metrics = commands::success_metrics(root, &["quant"]);
        if let Some(origin) = origin {
            assert_eq!(metrics.counters.fastq_decode_passes, 1);
            assert_eq!(origin.request_count(), 1);
        }
        assert_eq!(head(&db, OutputGroup::Quant), counts);
        fixture::assert_history(&db, 1, &[OutputGroup::Quant]);
        assert_ne!(head(&db, OutputGroup::Preprocess), original);
        assert_admitted(&db);
    }
}

#[test]
fn retained_trimmed_reads_do_not_substitute_for_original_qc_inputs() {
    let (temp, _, db) = fixture::local_project("trimmed");
    let root = temp.path();
    let counts = head(&db, OutputGroup::Quant);
    let processed = head(&db, OutputGroup::Preprocess);
    fs::remove_file(report(&db)).unwrap();
    assert!(!command(root, &["quant"]).status.success());
    assert_eq!(head(&db, OutputGroup::Quant), counts);
    assert_eq!(head(&db, OutputGroup::Preprocess), processed);
    fixture::assert_history(&db, 1, &[OutputGroup::Quant]);
    assert!(!eligibility(&db, "RUN1").descriptor.eligible());
    fixture::assert_blocked(&db, "qc_report");
}

#[test]
fn failed_report_input_recovery_preserves_count_and_report_heads_then_retry_repairs_evidence() {
    let (temp, source, _, db) = fixture::remote_project("none");
    let root = temp.path();
    let counts = head(&db, OutputGroup::Quant);
    let processed = head(&db, OutputGroup::Preprocess);
    let downloaded = head(&db, OutputGroup::Download);
    crate::support::shared_analysis::make_writable(&report(&db));
    fs::write(report(&db), "damaged report").unwrap();
    source.failed.store(true, Ordering::SeqCst);
    assert!(!command(root, &["quant"]).status.success());
    assert_eq!(head(&db, OutputGroup::Quant), counts);
    assert_eq!(head(&db, OutputGroup::Preprocess), processed);
    assert_eq!(head(&db, OutputGroup::Download), downloaded);
    assert_verified_heads(&db, &[&counts]);
    source.failed.store(false, Ordering::SeqCst);
    recover(root);
    assert_eq!(head(&db, OutputGroup::Quant), counts);
    fixture::assert_history(&db, 1, &[OutputGroup::Quant]);
    assert_admitted(&db);
}

#[test]
fn changed_unchecksummed_origin_during_report_recovery_invalidates_old_counts() {
    let source = Source::new();
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let (_, db) = setup_with_checksum(root, Some(&source), "none", false);
    let counts = head(&db, OutputGroup::Quant);
    fs::remove_file(report(&db)).unwrap();
    source.alternate.store(true, Ordering::SeqCst);
    recover(root);
    assert_ne!(head(&db, OutputGroup::Quant), counts);
    fixture::assert_history(&db, 2, &[OutputGroup::Quant]);
    assert_verified_heads(&db, &[&counts]);
    assert_admitted(&db);
    source.assert_requests(2, &db);
}

#[test]
fn reconstructed_report_applies_current_gate_and_never_bypasses_rejected_reads() {
    let source = Source::new();
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let (_, db) = setup_with_checksum(root, Some(&source), "none", false);
    let counts = head(&db, OutputGroup::Quant);
    let processed = head(&db, OutputGroup::Preprocess);
    fs::remove_file(report(&db)).unwrap();
    source.low_quality.store(true, Ordering::SeqCst);
    assert!(
        !command(root, &["quant", "--preprocess-bypass"])
            .status
            .success()
    );
    let rejected = head(&db, OutputGroup::Preprocess);
    assert_ne!(rejected, processed);
    assert_eq!(head(&db, OutputGroup::Quant), counts);
    fixture::assert_history(&db, 1, &[OutputGroup::Quant]);
    assert_eq!(
        eligibility(&db, "RUN1").descriptor.state,
        rnaa_storage::eligibility::EligibilityState::Rejected,
    );
    assert_eq!(preprocess_qc(&db, "RUN1").passed_reads, 0);
    let requests = source.request_count();
    assert!(!command(root, &["quant"]).status.success());
    source.assert_requests(requests, &db);
    assert_eq!(head(&db, OutputGroup::Preprocess), rejected);
    assert_eq!(head(&db, OutputGroup::Quant), counts);
}

#[test]
fn competing_report_recoveries_share_one_download_and_one_reconstructed_report() {
    let (temp, source, _, db) = fixture::remote_project("none");
    let root = temp.path();
    let counts = head(&db, OutputGroup::Quant);
    fs::remove_file(report(&db)).unwrap();
    fixture::compete_for_recovery(root, &["quant"], &db, &source);
    assert_eq!(head(&db, OutputGroup::Quant), counts);
    fixture::assert_history(&db, 1, &[OutputGroup::Quant]);
    source.assert_requests(2, &db);
    assert_eq!(
        committed_history(&db, OutputGroup::Preprocess, "RUN1").len(),
        2,
    );
    assert_admitted(&db);
}
