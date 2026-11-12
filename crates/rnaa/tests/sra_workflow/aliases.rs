//! Equivalent archive provenance after lawful input pruning.
use super::*;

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

pub(super) fn small_budget(f: &Fixture) {
    f.configure(|config| {
        config.quant.worker_budget = 1;
        config.extract.max_output_bytes = 1;
        config.extract.max_line_bytes = 1;
        config.extract.child_memory_bytes = 1;
        config.extract.timeout_seconds = 1;
    });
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
            let reads = f.db.generation_output_artifacts(&extracted).unwrap();
            assert!(
                reads
                    .iter()
                    .filter(|file| file.kind.starts_with("FASTQ"))
                    .all(|file| !Path::new(&file.path).exists())
            );
            let attempts =
                f.db.list_job_attempts(100)
                    .unwrap()
                    .iter()
                    .filter(|job| job.stage == "extract")
                    .count();
            alias(&f, paired);
            small_budget(&f);
            let requests = f.server.count("GET");
            f.quant();
            assert_eq!(f.head(OutputGroup::Quant), counts);
            assert_eq!(f.head(OutputGroup::Extract), extracted);
            assert_eq!(fs::read(seal).unwrap(), original_seal);
            assert_eq!(f.server.count("GET"), requests);
            assert!(
                reads
                    .iter()
                    .filter(|file| file.kind.starts_with("FASTQ"))
                    .all(|file| !Path::new(&file.path).exists())
            );
            let jobs = f.db.list_job_attempts(100).unwrap();
            assert_eq!(
                jobs.iter().filter(|job| job.stage == "extract").count(),
                attempts
            );
            assert!(
                jobs.iter()
                    .any(|job| job.stage == "extract_source" && job.state == "SUCCEEDED")
            );
            let binding =
                f.db.generation_input_binding(OutputGroup::Extract, "RUN1")
                    .unwrap()
                    .unwrap();
            assert_eq!(
                binding.dependencies[0].producer_generation_id,
                f.head(OutputGroup::Download).generation_id
            );
            f.db.verify_input_binding(&binding).unwrap();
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
    small_budget(&f);
    f.configure(|config| config.quant.single_fragment_length = 180.0);
    assert!(!command(f.root(), &["quant"]).status.success());
    assert_eq!(f.head(OutputGroup::Quant), counts);
    assert_eq!(f.head(OutputGroup::Extract), extracted);
    assert_eq!(
        f.db.get_run("RUN1").unwrap().unwrap().state,
        RunState::ExtractFailed
    );
    assert!(
        f.db.generation_input_binding(OutputGroup::Extract, "RUN1")
            .unwrap()
            .is_some()
    );
    f.configure(|config| {
        config.quant.worker_budget = 3;
        config.extract = rnaa_core::ExtractionConfig {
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
        config.quant.cleanup = rnaa_core::CleanupMode::Sra;
        config.quant.trash_days = 0;
    });
    f.quant();
    let counts = f.head(OutputGroup::Quant);
    let extracted = f.head(OutputGroup::Extract);
    success(
        f.root(),
        &["storage", "files", "gc", "--apply", "--purge-expired"],
    );
    f.configure(|config| config.quant.cleanup = rnaa_core::CleanupMode::None);
    alias(&f, true);
    small_budget(&f);
    f.quant();
    assert_eq!(f.head(OutputGroup::Quant), counts);
    assert_eq!(f.head(OutputGroup::Extract), extracted);
    assert!(f.db.verify_generation_head(&counts).unwrap());
}
