//! SRA through actual CLI workers, reference preparation and native quantification.
#![cfg(unix)]
#[path = "sra_workflow/aliases.rs"]
mod aliases;
use crate::support::catalog::{
    annotated_run, assert_no_generation, assert_verified_heads, eligibility, generation_head,
    input_binding, read_seal, run_state,
};
use crate::support::commands;
use crate::support::download;
use crate::support::project::temporary_project;
use crate::support::project::{configure_project, save_config};
use crate::support::recovery_fixture as native;
#[path = "sra_workflow/incomplete.rs"]
mod incomplete;
#[path = "sra_workflow/restart.rs"]
mod restart;
#[path = "sra_workflow/shared.rs"]
mod shared;
#[path = "sra_workflow/source_owners.rs"]
mod source_owners;
#[path = "sra_workflow/streamed.rs"]
mod streamed;
#[path = "sra_workflow/worker.rs"]
mod worker;
use commands::success;
use download::Server;
use rnaa_storage::{
    Database, FastqRetention, LibraryLayout, ProjectConfig, ProjectPaths, RemoteFileKind, RunState,
    config::DownloadPreference,
    error::Condition,
    generations::{GenerationHead, OutputGroup},
    jobs::{JobAttempt, JobStage},
};
use std::{fs, path::Path};

struct Fixture {
    _root: tempfile::TempDir,
    server: Server,
    paths: ProjectPaths,
    db: Database,
}
impl Fixture {
    fn new(paired: bool) -> Self {
        Self::new_with_config(paired, |_| {})
    }
    fn new_with_config(paired: bool, configure: impl FnOnce(&mut ProjectConfig)) -> Self {
        Self::described(paired, true, archive(paired), configure)
    }
    /// Without read lengths in the description, reads are extracted to files
    /// before they are trimmed.
    fn extracting_to_files(paired: bool) -> Self {
        Self::described(paired, false, archive(paired), |_| {})
    }
    /// A paired run with these reads in its archive of 32 spots.
    fn archived(reads: Vec<u8>, configure: impl FnOnce(&mut ProjectConfig)) -> Self {
        Self::described(true, true, reads, configure)
    }
    fn described(
        paired: bool,
        lengths: bool,
        reads: Vec<u8>,
        configure: impl FnOnce(&mut ProjectConfig),
    ) -> Self {
        use std::os::unix::fs::PermissionsExt;
        let (root, paths, db) = temporary_project(download::setup);
        let tool = root.path().join("fake-xsra");
        let read = r#"{"segment_type":"Biological","mean_length":100.0}"#;
        let mates = usize::from(lengths) * (1 + usize::from(paired));
        let stats = vec![read; mates].join(",");
        fs::write(&tool, format!("#!/bin/sh\ncase \"$1\" in\n--version) printf 'xsra 0.2.29\\n';;\ndescribe) printf '%s' '{{\"total_spots\":32,\"stats\":[{stats}]}}';;\ndump) for last do :; done; /bin/cat \"$last\";;\nesac\n")).unwrap();
        fs::set_permissions(&tool, fs::Permissions::from_mode(0o700)).unwrap();
        let mut config = ProjectConfig::load(&paths.config_path).unwrap();
        native::reference_sources(root.path(), &mut config);
        config.quant.preprocess = true;
        config.quant.preprocess_threads = 1;
        config.quant.worker_budget = 3;
        config.quant.threads = 1;
        config.quant.fastq_retention = FastqRetention::Both;
        config.resources.cpu_threads = 3;
        config.resources.memory_mb = 2048;
        config.resources.disk_headroom_mb = 0;
        config.resources.wait_seconds = 3;
        config.download.prefer = DownloadPreference::Sra;
        config.download.retries = 0;
        config.extract.executable = tool.display().to_string();
        config.extract.timeout_seconds = 10;
        configure(&mut config);
        save_config(&paths, &db, &config);
        let server = Server::new();
        server.origin("/reads.sra", reads, Some("\"archive-v1\""), 200);
        let mut remote = server.remote(root.path(), "/reads.sra", "RUN1.sra", true);
        remote.kind = RemoteFileKind::Sra;
        download::choose(&db, vec![remote]);
        if paired {
            let mut run = annotated_run(&db, "RUN1");
            run.library_layout = LibraryLayout::Paired;
            db.upsert_run(&run).unwrap();
        }
        success(root.path(), &["download"]);
        assert_eq!(run_state(&db, "RUN1"), RunState::ExtractPending);
        Self {
            _root: root,
            server,
            paths,
            db,
        }
    }
    fn root(&self) -> &Path {
        &self.paths.root
    }
    fn head(&self, group: OutputGroup) -> GenerationHead {
        generation_head(&self.db, group, "RUN1")
    }
    fn count_and_extraction(&self) -> [GenerationHead; 2] {
        [
            self.head(OutputGroup::Quant),
            self.head(OutputGroup::Extract),
        ]
    }
    fn quantify_and_read_heads(&self) -> [GenerationHead; 2] {
        self.quant();
        self.count_and_extraction()
    }
    #[track_caller]
    fn assert_quant_sources(&self, counts: &GenerationHead, extraction: &GenerationHead) {
        assert_eq!(&self.head(OutputGroup::Quant), counts);
        assert_eq!(&self.head(OutputGroup::Extract), extraction);
    }
    #[track_caller]
    fn assert_failed_extraction(&self, counts: &GenerationHead, extraction: &GenerationHead) {
        self.assert_quant_sources(counts, extraction);
        assert_eq!(run_state(&self.db, "RUN1"), RunState::ExtractFailed);
        assert_verified_heads(&self.db, &[counts]);
    }
    fn assert_archive_binding(&self) {
        let binding = input_binding(&self.db, OutputGroup::Extract, "RUN1");
        assert_eq!(
            binding.dependencies[0].producer_generation_id,
            self.head(OutputGroup::Download).generation_id
        );
        self.db
            .verify_input_binding(&binding, &rnaa_storage::Fence::never())
            .unwrap();
    }
    fn assert_extraction_pruned(&self, extraction: &GenerationHead) {
        let files = self.db.generation_output_artifacts(extraction).unwrap();
        let mut reads = files.iter().filter(|file| file.is_raw_fastq()).peekable();
        assert!(reads.peek().is_some(), "extraction has no registered reads");
        assert!(reads.all(|file| !Path::new(&file.path).exists()));
    }
    fn attempts(&self, stage: JobStage) -> Vec<JobAttempt> {
        crate::support::catalog::stage_attempts(&self.db, stage.as_str()).collect()
    }
    fn change_source_policy(&self, change_layout: bool) {
        if change_layout {
            let mut run = annotated_run(&self.db, "RUN1");
            run.library_layout = LibraryLayout::Paired;
            self.db.upsert_run(&run).unwrap();
        } else {
            self.configure(|config| {
                config.extract.executable = self.root().join("changed-tool").display().to_string();
            });
        }
    }
    fn quant(&self) {
        success(self.root(), &["quant"]);
    }
    fn configure(&self, change: impl FnOnce(&mut ProjectConfig)) {
        configure_project(&self.paths, &self.db, change);
    }
    fn tool(&self) -> std::path::PathBuf {
        ProjectConfig::load(&self.paths.config_path)
            .unwrap()
            .extract
            .executable
            .into()
    }
    fn add_ready_fastq(&self) {
        let mut run = annotated_run(&self.db, "RUN1");
        run.run_accession = "READY".into();
        run.remote_files.clear();
        run.library_layout = LibraryLayout::Single;
        run.state = RunState::Verified;
        self.db.upsert_run(&run).unwrap();
        let path = self.paths.raw_run_dir("READY").join("reads.fastq");
        fs::create_dir_all(path.parent().unwrap()).unwrap();
        fs::write(&path, native::reads()).unwrap();
        crate::support::quant::record_raw(&self.db, "READY", &path);
    }
}
fn archive(paired: bool) -> Vec<u8> {
    let seq = native::sequence();
    let mut body = String::new();
    for spot in 1..=32 {
        let start = 50 + (spot - 1) * 13;
        for sid in if paired { vec![1, 3] } else { vec![0] } {
            body += &format!(
                "@archive.{spot}.{sid}\n{}\n+\n{}\n",
                &seq[start..start + 100],
                "I".repeat(100)
            );
        }
    }
    body.into_bytes()
}

#[test]
fn single_and_paired_archives_reach_counts_and_reuse_without_more_downloads_or_extraction() {
    for paired in [false, true] {
        let f = Fixture::new(paired);
        let [counts, extraction] = f.quantify_and_read_heads();
        assert_eq!(run_state(&f.db, "RUN1"), RunState::QuantDone);
        assert_verified_heads(&f.db, &[&extraction, &counts]);
        assert_eq!(
            f.db.generation_lineage(&extraction).unwrap().dependencies[0].producer_generation_id,
            f.head(OutputGroup::Download).generation_id
        );
        assert!(!f.paths.root.join("extract").exists());
        let requests = f.server.count("GET");
        f.quant();
        f.assert_quant_sources(&counts, &extraction);
        assert_eq!(f.server.count("GET"), requests);
        assert_eq!(f.attempts(JobStage::Extract).len(), 1);
        success(
            f.root(),
            &["lineage", "--group", "quant", "--history", "--verify"],
        );
    }
}

#[test]
fn qc_reuses_sealed_extracted_reads_and_rechecks_after_a_same_size_edit() {
    use crate::support::commands::success_metrics;
    use rnaa_storage::eligibility::EligibilityState::PreprocessRequired;

    let f = Fixture::extracting_to_files(true);
    let [counts, extraction] = f.quantify_and_read_heads();
    let reads = f.db.generation_output_artifacts(&extraction).unwrap();
    let raw = reads.iter().find(|file| file.is_raw_fastq()).unwrap();
    let path = Path::new(&raw.path);
    let qc = ["qc", "reevaluate"];
    let qualified = rnaa_storage::filesystem::type_name(path).as_deref() == Some("apfs");
    let warm = success_metrics(f.root(), &qc);
    if qualified {
        assert_eq!(warm.counters.digest_bytes_fastq, 0);
    }

    let permissions = fs::metadata(path).unwrap().permissions();
    let original = fs::read(path).unwrap();
    let mut changed = original.clone();
    changed[0] ^= 1;
    crate::support::shared_analysis::overwrite(path, changed);
    fs::set_permissions(path, permissions.clone()).unwrap();
    success(f.root(), &qc);
    let decision = f.db.eligibility("RUN1").unwrap().unwrap().descriptor;
    assert_eq!(decision.state, PreprocessRequired);
    f.assert_quant_sources(&counts, &extraction);

    crate::support::shared_analysis::overwrite(path, original);
    fs::set_permissions(path, permissions).unwrap();
    let cold = success_metrics(f.root(), &qc);
    if qualified {
        assert_eq!(cold.counters.digest_bytes_fastq, raw.bytes);
        assert_eq!(
            success_metrics(f.root(), &qc).counters.digest_bytes_fastq,
            0
        );
    }
    assert!(eligibility(&f.db, "RUN1").descriptor.eligible());
}

#[test]
fn operational_caps_tool_path_alias_and_one_worker_preserve_completed_sources_and_counts() {
    let f = Fixture::new(false);
    let [counts, extracted] = f.quantify_and_read_heads();
    let alias = f.root().join("same-tool-bytes");
    fs::copy(f.tool(), &alias).unwrap();
    f.configure(|config| {
        config.extract.executable = alias.display().to_string();
        aliases::small_budget(config);
    });
    let attempts = f.db.list_job_attempts(100).unwrap().len();
    f.quant();
    f.assert_quant_sources(&counts, &extracted);
    assert_eq!(f.db.list_job_attempts(100).unwrap().len(), attempts);
    // A new archive alias requires an owned binding, which is still a one-CPU
    // cache operation; the tiny execution limits must not trigger decoding.
    aliases::alias(&f, false);
    f.quant();
    f.assert_quant_sources(&counts, &extracted);
    f.assert_archive_binding();
}

#[test]
fn a_missing_sra_tool_preserves_old_counts_and_allows_an_independent_fastq_run_to_complete() {
    let f = Fixture::new(false);
    let [counts, extraction] = f.quantify_and_read_heads();
    let seal = read_seal(&counts);
    f.add_ready_fastq();
    f.configure(|config| {
        config.extract.executable = f.root().join("missing-xsra").display().to_string()
    });
    commands::failure(f.root(), &["quant"]);
    f.assert_failed_extraction(&counts, &extraction);
    assert_eq!(read_seal(&counts), seal);
    assert_eq!(run_state(&f.db, "READY"), RunState::QuantDone);
    assert!(
        f.db.generation_head(OutputGroup::Quant, "READY")
            .unwrap()
            .is_some()
    );
}

#[test]
fn changed_tool_with_unsupported_version_or_refused_output_cannot_replace_prior_counts() {
    for unsupported in [false, true] {
        let f = Fixture::extracting_to_files(false);
        let [counts, extraction] = f.quantify_and_read_heads();
        let mut script = fs::read_to_string(f.tool()).unwrap();
        if unsupported {
            script = script.replace("xsra 0.2.29", "xsra 99.0.0");
        } else {
            script.push_str("\n# new executable identity\n");
            f.configure(|config| config.extract.max_output_bytes = 1);
        }
        fs::write(f.tool(), script).unwrap();
        commands::failure(f.root(), &["quant"]);
        f.assert_failed_extraction(&counts, &extraction);
    }
}

#[test]
fn invalid_extraction_policy_is_refused_before_catalog_jobs_or_cleanup_change() {
    let f = Fixture::new(false);
    let before = f.db.project().unwrap().config_json;
    let jobs = f.db.list_job_attempts(100).unwrap().len();
    fs::write(
        &f.paths.config_path,
        "[project]\nname = \"fixture\"\nschema_version = 1\n[extract]\ntimeout_seconds = 0\n",
    )
    .unwrap();
    commands::fails_with_condition(f.root(), &["quant"], Condition::InvalidConfiguration);
    assert_eq!(f.db.project().unwrap().config_json, before);
    assert_eq!(f.db.list_job_attempts(100).unwrap().len(), jobs);
    assert_eq!(run_state(&f.db, "RUN1"), RunState::ExtractPending);
    assert_no_generation(&f.db, OutputGroup::Extract, "RUN1");
}

#[test]
fn permanently_pruned_sra_reads_reuse_counts_or_extract_again_without_http_for_a_new_model() {
    let f = Fixture::new(false);
    f.configure(|config| config.quant.fastq_retention = FastqRetention::None);
    let [counts, extraction] = f.quantify_and_read_heads();
    let requests = f.server.count("GET");
    f.assert_extraction_pruned(&extraction);
    f.quant();
    assert_eq!(f.head(OutputGroup::Quant), counts);
    success(f.root(), &native::REPLACEMENT_QUANT);
    assert_ne!(f.head(OutputGroup::Quant), counts);
    assert_ne!(f.head(OutputGroup::Extract), extraction);
    assert_eq!(f.server.count("GET"), requests);
    assert_verified_heads(&f.db, &[&counts]);
}

#[test]
fn single_and_paired_sra_quantify_without_preprocessing_and_reuse_pruned_raw_inputs() {
    for paired in [false, true] {
        let f = Fixture::new(paired);
        f.configure(|config| {
            config.quant.preprocess = false;
            config.quant.fastq_retention = FastqRetention::None;
        });
        let [counts, extraction] = f.quantify_and_read_heads();
        assert_no_generation(&f.db, OutputGroup::Preprocess, "RUN1");
        assert_eq!(run_state(&f.db, "RUN1"), RunState::QuantDone);
        f.assert_extraction_pruned(&extraction);
        f.quant();
        f.assert_quant_sources(&counts, &extraction);
        assert_verified_heads(&f.db, &[&counts]);
    }
}

#[test]
fn trashed_archive_only_or_complete_input_groups_restore_for_a_new_request_without_network() {
    for archive_only in [false, true] {
        let f = Fixture::new(false);
        f.configure(|config| {
            config.quant.cleanup = if archive_only {
                rnaa_storage::CleanupMode::Sra
            } else {
                rnaa_storage::CleanupMode::All
            };
            config.quant.cleanup_on = rnaa_storage::CleanupWhen::Success;
            if archive_only {
                config.quant.fastq_retention = FastqRetention::None;
            }
        });
        f.quant();
        let counts = f.head(OutputGroup::Quant);
        let requests = f.server.count("GET");
        let archive =
            f.db.generation_output_artifacts(&f.head(OutputGroup::Download))
                .unwrap()
                .into_iter()
                .find(|file| file.kind == "SRA")
                .unwrap();
        assert!(!Path::new(&archive.path).exists());
        f.quant();
        assert_eq!(f.head(OutputGroup::Quant), counts);
        success(f.root(), &native::REPLACEMENT_QUANT);
        assert_ne!(f.head(OutputGroup::Quant), counts);
        assert_eq!(f.server.count("GET"), requests);
        assert_verified_heads(&f.db, &[&counts]);
        assert!(!Path::new(&archive.path).exists());
    }
}

#[test]
fn expired_archive_and_transfer_purge_uses_the_selected_download_to_recover_new_counts() {
    let f = Fixture::new(false);
    f.configure(|config| {
        config.quant.fastq_retention = FastqRetention::None;
        config.quant.cleanup = rnaa_storage::CleanupMode::Sra;
        config.quant.cleanup_on = rnaa_storage::CleanupWhen::Success;
        config.quant.trash_days = 0;
    });
    f.quant();
    let before = f.head(OutputGroup::Quant);
    let download = f.head(OutputGroup::Download);
    let requests = f.server.count("GET");
    success(
        f.root(),
        &["storage", "files", "gc", "--apply", "--purge-expired"],
    );
    fs::remove_dir_all(&f.paths.transfers_dir).unwrap();
    success(f.root(), &native::REPLACEMENT_QUANT);
    assert_ne!(f.head(OutputGroup::Quant), before);
    assert_ne!(f.head(OutputGroup::Download), download);
    assert_eq!(f.server.count("GET"), requests + 1);
    assert_verified_heads(&f.db, &[&before]);
}

#[test]
fn a_partial_pair_is_refused_before_preprocessing_even_when_bypass_is_enabled() {
    let f = Fixture::new(true);
    f.configure(|config| config.quant.preprocess_strict = false);
    let script = fs::read_to_string(f.tool())
        .unwrap()
        .replace("/bin/cat \"$last\"", "/usr/bin/head -n 4 \"$last\"");
    fs::write(f.tool(), script).unwrap();
    commands::failure(f.root(), &["quant"]);
    for group in [
        OutputGroup::Extract,
        OutputGroup::Preprocess,
        OutputGroup::Quant,
    ] {
        assert!(f.db.generation_head(group, "RUN1").unwrap().is_none());
    }
    assert_eq!(run_state(&f.db, "RUN1"), RunState::ExtractFailed);
}

#[test]
fn switching_to_direct_fastq_retires_extraction_registrations_without_deleting_history() {
    let f = Fixture::new(false);
    let [old, extraction] = f.quantify_and_read_heads();
    f.server
        .origin("/direct.fastq", native::reads(), Some("\"direct\""), 200);
    let remote = f
        .server
        .remote(f.root(), "/direct.fastq", "RUN1.fastq", true);
    let mut run = annotated_run(&f.db, "RUN1");
    run.remote_files = vec![remote];
    run.state = RunState::Resolved;
    f.db.upsert_run(&run).unwrap();
    f.configure(|config| {
        config.download.prefer = DownloadPreference::Fastq;
        config.extract.executable = f.root().join("not-needed").display().to_string();
    });
    success(f.root(), &["download"]);
    f.quant();
    assert_ne!(f.head(OutputGroup::Quant), old);
    assert_eq!(run_state(&f.db, "RUN1"), RunState::QuantDone);
    assert!(f.db.verify_generation_head(&extraction).unwrap());
    assert!(
        f.db.list_artifacts_for_run(Some("RUN1"))
            .unwrap()
            .iter()
            .all(|file| !Path::new(&file.path).starts_with(&extraction.payload_path))
    );
}

#[test]
fn restoring_superseded_extracted_reads_keeps_them_out_of_the_active_registry() {
    let f = Fixture::new_with_config(false, |config| config.quant.preprocess = false);
    f.server
        .origin("/direct.fastq", native::reads(), Some("\"direct\""), 200);
    let mut run = annotated_run(&f.db, "RUN1");
    run.remote_files.push(
        f.server
            .remote(f.root(), "/direct.fastq", "RUN1.fastq", true),
    );
    f.db.upsert_run(&run).unwrap();
    let [_, extracted] = f.quantify_and_read_heads();
    let archived = commands::trash_inputs_now(f.root(), "fastq");
    let trash_id = archived["entries"][0]["trash_id"].as_str().unwrap();
    f.assert_extraction_pruned(&extracted);

    f.configure(|config| config.download.prefer = DownloadPreference::Fastq);
    run.state = RunState::Resolved;
    f.db.upsert_run(&run).unwrap();
    success(f.root(), &["download"]);
    f.quant();
    let counts = f.head(OutputGroup::Quant);
    commands::trash_inputs_now(f.root(), "fastq");

    success(f.root(), &["storage", "files", "restore", trash_id]);
    let extracted_reads = f.db.generation_output_artifacts(&extracted).unwrap();
    assert!(
        extracted_reads
            .iter()
            .filter(|file| file.is_raw_fastq())
            .all(|file| file.path().is_file())
    );
    assert!(
        f.db.run_artifacts_by_kind(["RUN1"], &rnaa_storage::ArtifactKind::RAW_FASTQS)
            .unwrap()
            .is_empty()
    );
    f.quant();
    assert_eq!(f.head(OutputGroup::Quant), counts);
}

#[test]
fn unsupported_layout_and_insufficient_decode_budget_fail_without_silent_skips() {
    for unknown in [false, true] {
        let f = Fixture::new(false);
        if unknown {
            let mut run = annotated_run(&f.db, "RUN1");
            run.library_layout = LibraryLayout::Unknown;
            f.db.upsert_run(&run).unwrap();
        } else {
            f.configure(|config| config.quant.worker_budget = 1);
        }
        commands::failure(f.root(), &["quant"]);
        assert!(
            f.db.generation_head(OutputGroup::Extract, "RUN1")
                .unwrap()
                .is_none()
        );
        assert!(matches!(
            run_state(&f.db, "RUN1"),
            RunState::ExtractFailed | RunState::DownloadFailed
        ));
    }
}
