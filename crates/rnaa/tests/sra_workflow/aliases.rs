//! Equivalent archive provenance after lawful input pruning.
use super::*;
use crate::support::catalog::run_state;

pub(super) fn alias(f: &Fixture, paired: bool) {
    f.server
        .origin("/alias.sra", archive(paired), Some("\"same-archive\""), 200);
    let mut remote = f.server.remote(f.root(), "/alias.sra", "renamed.sra", true);
    remote.kind = RemoteFileKind::Sra;
    let mut run = f.db.get_run("RUN1").unwrap().unwrap();
    run.remote_files = vec![remote];
    f.db.upsert_run(&run).unwrap();
    success(f.root(), &["download"]);
}

pub(super) fn small_budget(config: &mut ProjectConfig) {
    config.quant.worker_budget = 1;
    config.extract.max_output_bytes = 1;
    config.extract.max_line_bytes = 1;
    config.extract.child_memory_bytes = 1;
    config.extract.timeout_seconds = 1;
}

#[test]
fn pruned_single_and_paired_reads_reuse_counts_across_archive_aliases_without_decoding() {
    for paired in [false, true] {
        for preprocess in [false, true] {
            let f = Fixture::new(paired);
            f.configure(|config| {
                config.quant.preprocess = preprocess;
                config.quant.fastq_retention = FastqRetention::None;
            });
            f.quant();
            let counts = f.head(OutputGroup::Quant);
            let extracted = f.head(OutputGroup::Extract);
            let seal = extracted.payload_path.parent().unwrap().join("seal.json");
            let original_seal = fs::read(&seal).unwrap();
            f.assert_extraction_pruned(&extracted);
            let attempts = f.attempts(JobStage::Extract).len();
            alias(&f, paired);
            f.configure(small_budget);
            let requests = f.server.count("GET");
            f.quant();
            f.assert_quant_sources(&counts, &extracted);
            assert_eq!(fs::read(seal).unwrap(), original_seal);
            assert_eq!(f.server.count("GET"), requests);
            f.assert_extraction_pruned(&extracted);
            assert_eq!(f.attempts(JobStage::Extract).len(), attempts);
            assert!(
                f.attempts(JobStage::ExtractSource)
                    .iter()
                    .any(|job| job.state == "SUCCEEDED")
            );
            f.assert_archive_binding();
            assert!(f.db.verify_generation_head(&counts).unwrap());
            f.quant();
            assert_eq!(f.head(OutputGroup::Quant), counts);
        }
    }
}

#[test]
fn a_new_count_request_reconstructs_reads_instead_of_using_source_evidence_as_input() {
    let f = Fixture::new(false);
    f.configure(|config| {
        config.quant.preprocess = false;
        config.quant.fastq_retention = FastqRetention::None;
    });
    f.quant();
    let counts = f.head(OutputGroup::Quant);
    let extracted = f.head(OutputGroup::Extract);
    alias(&f, false);
    f.configure(small_budget);
    f.configure(|config| config.quant.single_fragment_length = 180.0);
    assert!(!command(f.root(), &["quant"]).status.success());
    f.assert_quant_sources(&counts, &extracted);
    assert_eq!(run_state(&f.db, "RUN1"), RunState::ExtractFailed);
    assert!(
        f.db.generation_input_binding(OutputGroup::Extract, "RUN1")
            .unwrap()
            .is_some()
    );
    f.configure(|config| {
        config.quant.worker_budget = 3;
        config.extract = rnaa_storage::ExtractionConfig {
            executable: config.extract.executable.clone(),
            ..Default::default()
        };
    });
    f.quant();
    assert_ne!(f.head(OutputGroup::Quant), counts);
    assert_ne!(f.head(OutputGroup::Extract), extracted);
    assert!(f.db.verify_generation_head(&counts).unwrap());
}

#[test]
fn original_archive_purge_does_not_destroy_alias_reuse_proof_for_pruned_reads() {
    let f = Fixture::new(true);
    f.configure(|config| {
        config.quant.fastq_retention = FastqRetention::None;
        config.quant.cleanup = rnaa_storage::CleanupMode::Sra;
        config.quant.trash_days = 0;
    });
    f.quant();
    let counts = f.head(OutputGroup::Quant);
    let extracted = f.head(OutputGroup::Extract);
    success(
        f.root(),
        &["storage", "files", "gc", "--apply", "--purge-expired"],
    );
    f.configure(|config| config.quant.cleanup = rnaa_storage::CleanupMode::None);
    alias(&f, true);
    f.configure(small_budget);
    f.quant();
    f.assert_quant_sources(&counts, &extracted);
    assert!(f.db.verify_generation_head(&counts).unwrap());
}
