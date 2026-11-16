//! SRA through actual CLI workers, reference preparation and native quantification.
#![cfg(unix)]
#[path = "sra_workflow/aliases.rs"]
mod aliases;
#[path = "support/commands.rs"]
mod commands;
#[allow(dead_code)]
#[path = "support/download.rs"]
mod download;
#[path = "support/recovery_fixture.rs"]
mod native;
#[path = "sra_workflow/restart.rs"]
mod restart;
#[path = "sra_workflow/shared.rs"]
mod shared;
#[path = "sra_workflow/source_owners.rs"]
mod source_owners;
#[path = "sra_workflow/worker.rs"]
mod worker;
use commands::{command, success};
use download::Server;
use rnaa_core::{
    Database, FastqRetention, LibraryLayout, ProjectConfig, ProjectPaths, RemoteFileKind, RunState,
    config::DownloadPreference,
    generations::{GenerationHead, OutputGroup},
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
        use std::os::unix::fs::PermissionsExt;
        let root = tempfile::tempdir().unwrap();
        let (paths, db) = download::setup(root.path());
        let cdna = root.path().join("source.fa");
        let gtf = root.path().join("source.gtf");
        fs::write(&cdna, format!(">tx1\n{}\n", native::sequence())).unwrap();
        fs::write(&gtf,"chr1\tsynthetic\ttranscript\t1\t1024\t.\t+\t.\tgene_id \"G1\"; transcript_id \"tx1\"; gene_name \"Gene1\";\n").unwrap();
        let tool = root.path().join("fake-xsra");
        fs::write(&tool,"#!/bin/sh\ncase \"$1\" in\n--version) printf 'xsra 0.2.29\\n';;\ndescribe) printf '{\"total_spots\":32}';;\ndump) for last do :; done; /bin/cat \"$last\";;\nesac\n").unwrap();
        fs::set_permissions(&tool, fs::Permissions::from_mode(0o700)).unwrap();
        let mut config = ProjectConfig::load(&paths.config_path).unwrap();
        config.refs.custom_cdna = cdna.display().to_string();
        config.refs.custom_gtf = gtf.display().to_string();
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
        config.save(&paths.config_path).unwrap();
        db.set_project_config(&config).unwrap();
        let server = Server::new();
        server.origin("/reads.sra", archive(paired), Some("\"archive-v1\""), 200);
        let mut remote = server.remote(root.path(), "/reads.sra", "RUN1.sra", true);
        remote.kind = RemoteFileKind::Sra;
        download::choose(&db, vec![remote]);
        if paired {
            let mut run = db.get_run("RUN1").unwrap().unwrap();
            run.library_layout = LibraryLayout::Paired;
            db.upsert_run(&run).unwrap();
        }
        success(root.path(), &["download"]);
        assert_eq!(
            db.get_run("RUN1").unwrap().unwrap().state,
            RunState::ExtractPending
        );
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
        self.db.generation_head(group, "RUN1").unwrap().unwrap()
    }
    fn quant(&self) {
        success(self.root(), &["quant"]);
    }
    fn configure(&self, change: impl FnOnce(&mut ProjectConfig)) {
        let mut config = ProjectConfig::load(&self.paths.config_path).unwrap();
        change(&mut config);
        config.save(&self.paths.config_path).unwrap();
        self.db.set_project_config(&config).unwrap();
    }
    fn tool(&self) -> std::path::PathBuf {
        ProjectConfig::load(&self.paths.config_path)
            .unwrap()
            .extract
            .executable
            .into()
    }
    fn add_ready_fastq(&self) {
        let mut run = self.db.get_run("RUN1").unwrap().unwrap();
        run.run_accession = "READY".into();
        run.remote_files.clear();
        run.library_layout = LibraryLayout::Single;
        run.state = RunState::Verified;
        self.db.upsert_run(&run).unwrap();
        let path = self.paths.raw_run_dir("READY").join("reads.fastq");
        fs::create_dir_all(path.parent().unwrap()).unwrap();
        fs::write(&path, native::reads()).unwrap();
        let file = rnaa_core::ManifestArtifact::snapshot("FASTQ_SINGLE", &path).unwrap();
        self.db
            .record_artifact(&rnaa_core::ArtifactRecord {
                project_id: self.db.project_id().into(),
                run_accession: Some("READY".into()),
                kind: rnaa_core::ArtifactKind::FastqSingle,
                path: file.path,
                blob_id: None,
                shared_path: None,
                checksum_type: file.checksum_type,
                checksum: file.checksum,
                bytes: file.bytes,
                created_at: rnaa_core::util::now_rfc3339(),
            })
            .unwrap();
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
        f.quant();
        assert_eq!(
            f.db.get_run("RUN1").unwrap().unwrap().state,
            RunState::QuantDone
        );
        let extraction = f.head(OutputGroup::Extract);
        let counts = f.head(OutputGroup::Quant);
        assert!(f.db.verify_generation_head(&extraction).unwrap());
        assert!(f.db.verify_generation_head(&counts).unwrap());
        assert_eq!(
            f.db.generation_lineage(&extraction).unwrap().dependencies[0].producer_generation_id,
            f.head(OutputGroup::Download).generation_id
        );
        assert!(!f.paths.root.join("extract").exists());
        let requests = f.server.count("GET");
        f.quant();
        assert_eq!(f.head(OutputGroup::Extract), extraction);
        assert_eq!(f.head(OutputGroup::Quant), counts);
        assert_eq!(f.server.count("GET"), requests);
        assert_eq!(
            f.db.list_job_attempts(50)
                .unwrap()
                .iter()
                .filter(|job| job.stage == "extract")
                .count(),
            1
        );
        let inspected = command(
            f.root(),
            &["lineage", "--group", "quant", "--history", "--verify"],
        );
        assert!(
            inspected.status.success(),
            "{}",
            String::from_utf8_lossy(&inspected.stderr)
        );
    }
}

#[test]
fn operational_caps_tool_path_alias_and_one_worker_preserve_completed_sources_and_counts() {
    let f = Fixture::new(false);
    f.quant();
    let counts = f.head(OutputGroup::Quant);
    let extracted = f.head(OutputGroup::Extract);
    let alias = f.root().join("same-tool-bytes");
    fs::copy(f.tool(), &alias).unwrap();
    f.configure(|config| {
        config.extract.executable = alias.display().to_string();
        config.extract.max_output_bytes = 1;
        config.extract.max_line_bytes = 1;
        config.extract.child_memory_bytes = 1;
        config.extract.timeout_seconds = 1;
        config.quant.worker_budget = 1;
    });
    let attempts = f.db.list_job_attempts(100).unwrap().len();
    f.quant();
    assert_eq!(f.head(OutputGroup::Quant), counts);
    assert_eq!(f.head(OutputGroup::Extract), extracted);
    assert_eq!(f.db.list_job_attempts(100).unwrap().len(), attempts);
    // A new archive alias requires an owned binding, which is still a one-CPU
    // cache operation; the tiny execution limits must not trigger decoding.
    f.server
        .origin("/alias.sra", archive(false), Some("\"same-archive\""), 200);
    let mut remote = f.server.remote(f.root(), "/alias.sra", "renamed.sra", true);
    remote.kind = RemoteFileKind::Sra;
    let mut run = f.db.get_run("RUN1").unwrap().unwrap();
    run.remote_files = vec![remote];
    run.state = RunState::Resolved;
    f.db.upsert_run(&run).unwrap();
    success(f.root(), &["download"]);
    f.quant();
    assert_eq!(f.head(OutputGroup::Quant), counts);
    assert_eq!(f.head(OutputGroup::Extract), extracted);
    let binding =
        f.db.generation_input_binding(OutputGroup::Extract, "RUN1")
            .unwrap()
            .unwrap();
    assert_eq!(
        binding.dependencies[0].producer_generation_id,
        f.head(OutputGroup::Download).generation_id
    );
}

#[test]
fn a_missing_sra_tool_preserves_old_counts_and_allows_an_independent_fastq_run_to_complete() {
    let f = Fixture::new(false);
    f.quant();
    let counts = f.head(OutputGroup::Quant);
    let extraction = f.head(OutputGroup::Extract);
    let seal = fs::read(counts.payload_path.parent().unwrap().join("seal.json")).unwrap();
    f.add_ready_fastq();
    f.configure(|config| {
        config.extract.executable = f.root().join("missing-xsra").display().to_string()
    });
    let result = command(f.root(), &["quant"]);
    assert!(!result.status.success());
    assert_eq!(f.head(OutputGroup::Quant), counts);
    assert_eq!(f.head(OutputGroup::Extract), extraction);
    assert_eq!(
        fs::read(counts.payload_path.parent().unwrap().join("seal.json")).unwrap(),
        seal
    );
    assert_eq!(
        f.db.get_run("READY").unwrap().unwrap().state,
        RunState::QuantDone
    );
    assert!(
        f.db.generation_head(OutputGroup::Quant, "READY")
            .unwrap()
            .is_some()
    );
    assert_eq!(
        f.db.get_run("RUN1").unwrap().unwrap().state,
        RunState::ExtractFailed
    );
    assert!(f.db.verify_generation_head(&counts).unwrap());
}

#[test]
fn changed_tool_with_unsupported_version_or_refused_output_cannot_replace_prior_counts() {
    for unsupported in [false, true] {
        let f = Fixture::new(false);
        f.quant();
        let counts = f.head(OutputGroup::Quant);
        let extraction = f.head(OutputGroup::Extract);
        let mut script = fs::read_to_string(f.tool()).unwrap();
        if unsupported {
            script = script.replace("xsra 0.2.29", "xsra 99.0.0");
        } else {
            script.push_str("\n# new executable identity\n");
            f.configure(|config| config.extract.max_output_bytes = 1);
        }
        fs::write(f.tool(), script).unwrap();
        let result = command(f.root(), &["quant"]);
        assert!(!result.status.success());
        assert_eq!(f.head(OutputGroup::Quant), counts);
        assert_eq!(f.head(OutputGroup::Extract), extraction);
        assert_eq!(
            f.db.get_run("RUN1").unwrap().unwrap().state,
            RunState::ExtractFailed
        );
        assert!(f.db.verify_generation_head(&counts).unwrap());
    }
}

#[test]
fn invalid_extraction_policy_is_refused_before_catalog_jobs_or_cleanup_change() {
    let f = Fixture::new(false);
    let before = f.db.project().unwrap().config_json;
    let jobs = f.db.list_job_attempts(100).unwrap().len();
    let text = fs::read_to_string(&f.paths.config_path).unwrap();
    assert!(text.contains("\ntimeout_seconds = 10\n"));
    fs::write(
        &f.paths.config_path,
        text.replace("\ntimeout_seconds = 10\n", "\ntimeout_seconds = 0\n"),
    )
    .unwrap();
    assert!(!command(f.root(), &["quant"]).status.success());
    assert_eq!(f.db.project().unwrap().config_json, before);
    assert_eq!(f.db.list_job_attempts(100).unwrap().len(), jobs);
    assert_eq!(
        f.db.get_run("RUN1").unwrap().unwrap().state,
        RunState::ExtractPending
    );
    assert!(
        f.db.generation_head(OutputGroup::Extract, "RUN1")
            .unwrap()
            .is_none()
    );
}

#[test]
fn permanently_pruned_sra_reads_reuse_counts_or_extract_again_without_http_for_a_new_model() {
    let f = Fixture::new(false);
    f.configure(|config| config.quant.fastq_retention = FastqRetention::None);
    f.quant();
    let counts = f.head(OutputGroup::Quant);
    let extraction = f.head(OutputGroup::Extract);
    let requests = f.server.count("GET");
    assert!(
        f.db.generation_output_artifacts(&extraction)
            .unwrap()
            .iter()
            .filter(|file| file.kind.starts_with("FASTQ"))
            .all(|file| !Path::new(&file.path).exists())
    );
    f.quant();
    assert_eq!(f.head(OutputGroup::Quant), counts);
    success(f.root(), &["quant", "--single-fragment-length", "180"]);
    assert_ne!(f.head(OutputGroup::Quant), counts);
    assert_ne!(f.head(OutputGroup::Extract), extraction);
    assert_eq!(f.server.count("GET"), requests);
    assert!(f.db.verify_generation_head(&counts).unwrap());
}

#[test]
fn single_and_paired_sra_quantify_without_preprocessing_and_reuse_pruned_raw_inputs() {
    for paired in [false, true] {
        let f = Fixture::new(paired);
        f.configure(|config| {
            config.quant.preprocess = false;
            config.quant.fastq_retention = FastqRetention::None;
        });
        f.quant();
        let counts = f.head(OutputGroup::Quant);
        let extraction = f.head(OutputGroup::Extract);
        assert!(
            f.db.generation_head(OutputGroup::Preprocess, "RUN1")
                .unwrap()
                .is_none()
        );
        assert_eq!(
            f.db.get_run("RUN1").unwrap().unwrap().state,
            RunState::QuantDone
        );
        assert!(
            f.db.generation_output_artifacts(&extraction)
                .unwrap()
                .iter()
                .filter(|file| file.kind.starts_with("FASTQ"))
                .all(|file| !Path::new(&file.path).exists())
        );
        f.quant();
        assert_eq!(f.head(OutputGroup::Quant), counts);
        assert_eq!(f.head(OutputGroup::Extract), extraction);
        assert!(f.db.verify_generation_head(&counts).unwrap());
    }
}

#[test]
fn trashed_archive_only_or_complete_input_groups_restore_for_a_new_request_without_network() {
    for archive_only in [false, true] {
        let f = Fixture::new(false);
        f.configure(|config| {
            config.quant.cleanup = if archive_only {
                rnaa_core::CleanupMode::Sra
            } else {
                rnaa_core::CleanupMode::All
            };
            config.quant.cleanup_on = rnaa_core::CleanupWhen::Success;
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
        success(f.root(), &["quant", "--single-fragment-length", "180"]);
        assert_ne!(f.head(OutputGroup::Quant), counts);
        assert_eq!(f.server.count("GET"), requests);
        assert!(f.db.verify_generation_head(&counts).unwrap());
        assert!(!Path::new(&archive.path).exists());
    }
}

#[test]
fn expired_archive_and_transfer_purge_uses_the_selected_download_to_recover_new_counts() {
    let f = Fixture::new(false);
    f.configure(|config| {
        config.quant.fastq_retention = FastqRetention::None;
        config.quant.cleanup = rnaa_core::CleanupMode::Sra;
        config.quant.cleanup_on = rnaa_core::CleanupWhen::Success;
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
    success(f.root(), &["quant", "--single-fragment-length", "180"]);
    assert_ne!(f.head(OutputGroup::Quant), before);
    assert_ne!(f.head(OutputGroup::Download), download);
    assert_eq!(f.server.count("GET"), requests + 1);
    assert!(f.db.verify_generation_head(&before).unwrap());
}

#[test]
fn a_partial_pair_is_refused_before_preprocessing_even_when_bypass_is_enabled() {
    let f = Fixture::new(true);
    f.configure(|config| config.quant.preprocess_strict = false);
    let script = fs::read_to_string(f.tool())
        .unwrap()
        .replace("/bin/cat \"$last\"", "/usr/bin/head -n 4 \"$last\"");
    fs::write(f.tool(), script).unwrap();
    assert!(!command(f.root(), &["quant"]).status.success());
    for group in [
        OutputGroup::Extract,
        OutputGroup::Preprocess,
        OutputGroup::Quant,
    ] {
        assert!(f.db.generation_head(group, "RUN1").unwrap().is_none());
    }
    assert_eq!(
        f.db.get_run("RUN1").unwrap().unwrap().state,
        RunState::ExtractFailed
    );
}

#[test]
fn switching_to_direct_fastq_retires_extraction_registrations_without_deleting_history() {
    let f = Fixture::new(false);
    f.quant();
    let old = f.head(OutputGroup::Quant);
    let extraction = f.head(OutputGroup::Extract);
    f.server
        .origin("/direct.fastq", native::reads(), Some("\"direct\""), 200);
    let remote = f
        .server
        .remote(f.root(), "/direct.fastq", "RUN1.fastq", true);
    let mut run = f.db.get_run("RUN1").unwrap().unwrap();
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
    assert_eq!(
        f.db.get_run("RUN1").unwrap().unwrap().state,
        RunState::QuantDone
    );
    assert!(f.db.verify_generation_head(&extraction).unwrap());
    assert!(
        f.db.list_artifacts_for_run(Some("RUN1"))
            .unwrap()
            .iter()
            .all(|file| !Path::new(&file.path).starts_with(&extraction.payload_path))
    );
}

#[test]
fn unsupported_layout_and_insufficient_decode_budget_fail_without_silent_skips() {
    for unknown in [false, true] {
        let f = Fixture::new(false);
        if unknown {
            let mut run = f.db.get_run("RUN1").unwrap().unwrap();
            run.library_layout = LibraryLayout::Unknown;
            f.db.upsert_run(&run).unwrap();
        } else {
            f.configure(|config| config.quant.worker_budget = 1);
        }
        assert!(!command(f.root(), &["quant"]).status.success());
        assert!(
            f.db.generation_head(OutputGroup::Extract, "RUN1")
                .unwrap()
                .is_none()
        );
        assert!(matches!(
            f.db.get_run("RUN1").unwrap().unwrap().state,
            RunState::ExtractFailed | RunState::VerifyFailed | RunState::DownloadFailed
        ));
    }
}
