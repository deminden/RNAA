use super::*;
use rnaa_core::{
    ArtifactKind, ArtifactRecord, Database, ProjectConfig, RemoteFile, RemoteFileKind,
    config::DownloadPreference,
    generations::{Generation, GenerationHead, OutputGroup},
    jobs::{JobLease, JobOutcome},
    util::now_rfc3339,
};
use rnaa_stages::{download::ReqwestDownloader, extract::extract_owned};
#[path = "control.rs"]
mod control;
#[path = "owned_selection.rs"]
mod selection;
#[path = "owned_source.rs"]
mod source;
use control::{check_control, isolated_maintenance_case, quote, wait_for};

struct Fixture {
    _root: tempfile::TempDir,
    paths: ProjectPaths,
    db: Database,
    config: ProjectConfig,
    run: RunRecord,
    archive: ManifestArtifact,
    options: XsraOptions,
}
impl Fixture {
    fn new(body: &[u8], layout: LibraryLayout) -> Result<Self> {
        let (root, paths, archive, options, _) = fixture(body)?;
        let mut config = ProjectConfig::default();
        config.download.prefer = DownloadPreference::Sra;
        config.resources = rnaa_core::resources::ResourceConfig {
            pool_root: paths.root.join("pool").display().to_string(),
            cpu_threads: 3,
            memory_mb: 2048,
            disk_headroom_mb: 0,
            wait_seconds: 2,
        };
        let db = Database::create(&paths.root, &config)?;
        config.save(&paths.config_path)?;
        let mut run = run(layout);
        run.project_id = db.project_id().into();
        run.remote_files = vec![RemoteFile {
            url: "https://example.invalid/RUN1.sra".into(),
            md5: None,
            bytes: None,
            kind: RemoteFileKind::Sra,
            basename: "RUN1.sra".into(),
        }];
        db.upsert_run(&run)?;
        let mut f = Self {
            _root: root,
            paths,
            db,
            config,
            run,
            archive,
            options,
        };
        f.publish_archive(body, "RUN1.sra")?;
        Ok(f)
    }
    fn publish_archive(&mut self, body: &[u8], name: &str) -> Result<()> {
        self.run.remote_files[0].basename = name.into();
        self.db.upsert_run(&self.run)?;
        let mut lease = JobLease::try_acquire(
            &self.db,
            rnaa_core::jobs::JobStage::Download,
            Some("RUN1"),
            &[RunState::Verified],
        )?
        .context("download lease")?;
        let db = lease.database();
        let mut generation = Generation::begin(&db, OutputGroup::Download, "download")?;
        let paths = generation.paths(&self.paths)?;
        let path = paths.raw_run_dir("RUN1").join(name);
        fs::create_dir_all(path.parent().unwrap())?;
        fs::write(&path, body)?;
        self.archive = ManifestArtifact::snapshot("SRA", &path)?;
        let digest =
            ReqwestDownloader.source_request_digest(&self.run, self.config.download.prefer)?;
        db.set_job_request(&digest)?;
        generation.seal(std::slice::from_ref(&path), &digest)?;
        generation.commit(&[record(&db, ArtifactKind::Sra, &self.archive)], |db| {
            db.set_run_state("RUN1", RunState::Downloaded, None)
        })?;
        lease.finish(JobOutcome::Succeeded, None)
    }
    fn lease(&self) -> Result<JobLease> {
        JobLease::try_acquire(
            &self.db,
            rnaa_core::jobs::JobStage::Extract,
            Some("RUN1"),
            &[
                RunState::Downloaded,
                RunState::Verified,
                RunState::ExtractFailed,
            ],
        )?
        .context("extraction lease")
    }
    fn extract(&self) -> Result<GenerationHead> {
        extract_owned(
            self.lease()?,
            &self.paths,
            &self.config,
            &self.run,
            &self.archive,
            &self.options,
        )
    }
    fn assert_preserved(&self, head: &GenerationHead) -> Result<()> {
        assert_eq!(
            self.db
                .generation_head(OutputGroup::Extract, "RUN1")?
                .as_ref(),
            Some(head)
        );
        assert!(self.db.verify_generation_head(head)?);
        assert_eq!(
            self.db.get_run("RUN1")?.unwrap().state,
            RunState::ExtractFailed
        );
        Ok(())
    }
}
fn record(db: &Database, kind: ArtifactKind, file: &ManifestArtifact) -> ArtifactRecord {
    ArtifactRecord {
        project_id: db.project_id().into(),
        run_accession: Some("RUN1".into()),
        kind,
        path: file.path.clone(),
        blob_id: None,
        shared_path: None,
        checksum_type: file.checksum_type.clone(),
        checksum: file.checksum.clone(),
        bytes: file.bytes,
        created_at: now_rfc3339(),
    }
}

#[test]
fn single_and_paired_publication_keep_archives_and_reads_in_separate_sealed_producers() -> Result<()>
{
    for (body, layout) in [
        (SINGLE, LibraryLayout::Single),
        (PAIRED, LibraryLayout::Paired),
    ] {
        let f = Fixture::new(body, layout)?;
        let download =
            f.db.generation_head(OutputGroup::Download, "RUN1")?
                .unwrap();
        let head = f.extract()?;
        assert_eq!(f.db.get_run("RUN1")?.unwrap().state, RunState::Verified);
        assert!(f.db.verify_generation_head(&head)?);
        assert!(
            !f.paths.root.join("extract").exists(),
            "unpublished project-root output leaked"
        );
        let paths = head.paths(&f.paths)?;
        assert_eq!(paths.root, f.paths.root);
        assert!(
            paths
                .extract_run_dir("RUN1")
                .starts_with(&head.payload_path)
        );
        let lineage = f.db.generation_lineage(&head)?;
        assert_eq!(lineage.dependencies.len(), 1);
        assert_eq!(
            lineage.dependencies[0].producer_generation_id,
            download.generation_id
        );
        assert_eq!(lineage.dependencies[0].input, f.archive);
        let outputs = f.db.generation_output_artifacts(&head)?;
        assert_eq!(
            outputs.len(),
            if layout == LibraryLayout::Single {
                2
            } else {
                3
            }
        );
        assert!(outputs.iter().all(|file| file.kind != "SRA"));
        let registered = f.db.list_artifacts_for_run(Some("RUN1"))?;
        assert!(
            registered
                .iter()
                .any(|file| file.kind == ArtifactKind::Sra && file.path == f.archive.path)
        );
        assert_eq!(
            f.db.scientific_request(&head.request_sha256)?
                .unwrap()
                .stage,
            "extract"
        );
        assert!(
            fs::read_dir(head.payload_path.join("extract"))?
                .all(|entry| entry.unwrap().file_name() == "RUN1")
        );
        assert_eq!(f.db.list_job_attempts(1)?[0].state, "SUCCEEDED");
    }
    Ok(())
}

#[test]
fn archive_alias_and_operational_caps_reuse_the_verified_result_with_current_lineage() -> Result<()>
{
    let mut f = Fixture::new(SINGLE, LibraryLayout::Single)?;
    let head = f.extract()?;
    f.publish_archive(SINGLE, "alias.sra")?;
    let archive_head =
        f.db.generation_head(OutputGroup::Download, "RUN1")?
            .unwrap();
    f.options.max_output_bytes = 1;
    f.options.timeout = Duration::from_millis(1);
    f.options.max_cpu_threads = 1;
    assert_eq!(f.extract()?, head);
    let binding =
        f.db.generation_input_binding(OutputGroup::Extract, "RUN1")?
            .unwrap();
    assert_eq!(binding.inputs, vec![f.archive.clone()]);
    assert_eq!(
        binding.dependencies[0].producer_generation_id,
        archive_head.generation_id
    );
    f.db.verify_input_binding(&binding)?;
    assert_eq!(f.db.get_run("RUN1")?.unwrap().state, RunState::Verified);
    Ok(())
}

#[test]
fn an_impossible_metadata_and_execution_total_fails_before_creating_a_generation() -> Result<()> {
    if !isolated_maintenance_case(
        "owned::an_impossible_metadata_and_execution_total_fails_before_creating_a_generation",
    )? {
        return Ok(());
    }
    let mut f = Fixture::new(SINGLE, LibraryLayout::Single)?;
    f.config.resources.memory_mb = 1024;
    f.config.save(&f.paths.config_path)?;
    f.db.set_project_config(&f.config)?;
    let error = f.extract().unwrap_err();
    assert!(
        format!("{error:#}").contains("metadata and execution cannot fit"),
        "{error:#}"
    );
    assert!(
        f.db.generation_head(OutputGroup::Extract, "RUN1")?
            .is_none()
    );
    let preview =
        f.db.unpublished_generation_gc(rnaa_core::generations::GenerationGcOptions {
            apply: false,
            purge_expired: false,
            trash_days: 7,
        })?;
    assert!(!preview.busy);
    assert!(preview.entries.is_empty());
    assert_eq!(f.db.latest_run_job("RUN1")?.unwrap().state, "FAILED");
    Ok(())
}

#[test]
fn missing_or_changed_executable_cannot_silently_select_the_previous_request() -> Result<()> {
    let mut f = Fixture::new(SINGLE, LibraryLayout::Single)?;
    let head = f.extract()?;
    let executable = f.options.executable.clone();
    f.options.executable = f.paths.root.join("missing-xsra");
    assert!(f.extract().is_err());
    f.assert_preserved(&head)?;
    f.options.executable = executable;
    let mut script = fs::read(&f.options.executable)?;
    script.extend_from_slice(b"\n# changed qualified executable bytes\n");
    fs::write(&f.options.executable, script)?;
    f.options.max_output_bytes = 1;
    assert!(f.extract().is_err());
    f.assert_preserved(&head)?;
    f.options.max_output_bytes = 1024 * 1024;
    let changed = f.extract()?;
    assert_ne!(changed.generation_id, head.generation_id);
    assert_ne!(changed.request_sha256, head.request_sha256);
    assert!(f.db.verify_generation_head(&head)?);
    Ok(())
}

#[test]
fn unowned_or_incomplete_archive_inputs_and_wrong_job_scope_are_refused() -> Result<()> {
    let f = Fixture::new(SINGLE, LibraryLayout::Single)?;
    let copied = f.paths.root.join("same-bytes.sra");
    fs::write(&copied, SINGLE)?;
    let unowned = ManifestArtifact::snapshot("SRA", &copied)?;
    assert!(
        extract_owned(
            f.lease()?,
            &f.paths,
            &f.config,
            &f.run,
            &unowned,
            &f.options
        )
        .is_err()
    );
    assert!(
        f.db.generation_head(OutputGroup::Extract, "RUN1")?
            .is_none()
    );
    let wrong = JobLease::try_acquire(
        &f.db,
        rnaa_core::jobs::JobStage::Quant,
        Some("RUN1"),
        &[RunState::ExtractFailed],
    )?
    .unwrap();
    assert!(extract_owned(wrong, &f.paths, &f.config, &f.run, &f.archive, &f.options).is_err());
    assert!(
        f.db.generation_head(OutputGroup::Extract, "RUN1")?
            .is_none()
    );
    assert!(
        f.db.list_job_attempts(2)?
            .iter()
            .all(|job| job.request_sha256.is_none())
    );
    Ok(())
}

#[test]
fn multi_archive_or_mixed_download_outputs_cannot_be_mistaken_for_one_complete_archive()
-> Result<()> {
    for extra_kind in [ArtifactKind::Sra, ArtifactKind::Counts] {
        let mut f = Fixture::new(SINGLE, LibraryLayout::Single)?;
        let mut lease = JobLease::try_acquire(
            &f.db,
            rnaa_core::jobs::JobStage::Download,
            Some("RUN1"),
            &[RunState::Downloaded],
        )?
        .unwrap();
        let db = lease.database();
        let digest = ReqwestDownloader.source_request_digest(&f.run, f.config.download.prefer)?;
        db.set_job_request(&digest)?;
        let mut generation = Generation::begin(&db, OutputGroup::Download, "download")?;
        let raw = generation.paths(&f.paths)?.raw_run_dir("RUN1");
        fs::create_dir_all(&raw)?;
        let mut records = Vec::new();
        let mut required = Vec::new();
        for (kind, name) in [(ArtifactKind::Sra, "archive.sra"), (extra_kind, "extra")] {
            let path = raw.join(name);
            fs::write(&path, SINGLE)?;
            let witness = ManifestArtifact::snapshot(kind.as_str(), &path)?;
            if name == "archive.sra" {
                f.archive = witness.clone();
            }
            records.push(record(&db, kind, &witness));
            required.push(path);
        }
        generation.seal(&required, &digest)?;
        generation.commit(&records, |db| {
            db.set_run_state("RUN1", RunState::Downloaded, None)
        })?;
        lease.finish(JobOutcome::Succeeded, None)?;
        drop(generation);
        drop(lease);
        let error = f.extract().unwrap_err();
        assert!(
            format!("{error:#}").contains("complete selected SRA-only download"),
            "{error:#}"
        );
        assert!(
            f.db.generation_head(OutputGroup::Extract, "RUN1")?
                .is_none()
        );
    }
    Ok(())
}

#[test]
fn malformed_new_archive_preserves_previous_outputs_and_records_failed_attempt() -> Result<()> {
    if !isolated_maintenance_case(
        "owned::malformed_new_archive_preserves_previous_outputs_and_records_failed_attempt",
    )? {
        return Ok(());
    }
    let mut f = Fixture::new(SINGLE, LibraryLayout::Single)?;
    let head = f.extract()?;
    f.publish_archive(b"@archive.1.0\nAC\n+\nII\n", "new.sra")?;
    assert!(f.extract().is_err());
    f.assert_preserved(&head)?;
    assert_eq!(f.db.list_job_attempts(1)?[0].state, "FAILED");
    assert_eq!(
        f.db.committed_generation_history(OutputGroup::Extract, "RUN1")?
            .len(),
        1
    );
    assert_eq!(f.db.recover_generations()?, 0); // Normal unwind already abandoned it.
    let unpublished =
        f.db.unpublished_generation_gc(rnaa_core::generations::GenerationGcOptions {
            apply: false,
            purge_expired: false,
            trash_days: 7,
        })?;
    assert!(!unpublished.busy);
    assert!(unpublished.errors.is_empty(), "{:?}", unpublished.errors);
    assert_eq!(unpublished.entries.len(), 1);
    assert_eq!(unpublished.entries[0].state, "ABANDONED");
    Ok(())
}

#[test]
fn a_pre_execution_failure_keeps_its_actual_error_when_the_control_point_is_never_reached()
-> Result<()> {
    let f = Fixture::new(SINGLE, LibraryLayout::Single)?;
    let head = f.extract()?;
    let script =
        fs::read_to_string(&f.options.executable)?.replace("xsra 0.2.29", "xsra unsupported");
    fs::write(&f.options.executable, script)?;
    let marker = f.paths.root.join("native-started");
    let control = std::thread::spawn(move || wait_for(&marker));
    let result = f.extract();
    let error = check_control(control.join().expect("control thread"), &result)
        .expect_err("failed tool must not satisfy the execution handshake");
    let diagnostic = format!("{error:#}");
    assert!(
        diagnostic.contains("unsupported xsra version"),
        "{diagnostic}"
    );
    assert!(
        diagnostic.contains("fake extractor did not reach its controlled boundary"),
        "{diagnostic}"
    );
    f.assert_preserved(&head)?;
    assert_eq!(f.db.list_job_attempts(1)?[0].state, "FAILED");
    assert_eq!(
        f.db.committed_generation_history(OutputGroup::Extract, "RUN1")?
            .len(),
        1
    );
    Ok(())
}

#[test]
fn cancellation_during_native_execution_closes_the_attempt_without_publishing() -> Result<()> {
    let f = Fixture::new(SINGLE, LibraryLayout::Single)?;
    let head = f.extract()?;
    let marker = f.paths.root.join("native-started");
    let script = fs::read_to_string(&f.options.executable)?.replace(
        "dump) for last do :; done; /bin/cat \"$last\";;",
        &format!("dump) printf started > {}; exec sleep 30;;", quote(&marker)),
    );
    fs::write(&f.options.executable, script)?;
    let lease = f.lease()?;
    let attempt = lease.attempt_id().to_string();
    let db = f.db.clone();
    let cancel = std::thread::spawn(move || -> Result<()> {
        wait_for(&marker)?;
        assert!(db.cancel_job(&attempt)?);
        Ok(())
    });
    let result = extract_owned(lease, &f.paths, &f.config, &f.run, &f.archive, &f.options);
    check_control(cancel.join().expect("cancellation thread"), &result)?;
    assert!(result.is_err());
    f.assert_preserved(&head)?;
    assert_eq!(f.db.list_job_attempts(1)?[0].state, "CANCELLED");
    Ok(())
}

#[test]
fn changed_layout_or_disk_source_policy_during_extraction_refuses_publication() -> Result<()> {
    for change_layout in [false, true] {
        let f = Fixture::new(SINGLE, LibraryLayout::Single)?;
        let head = f.extract()?;
        let marker = f.paths.root.join("native-started");
        let gate = f.paths.root.join("release-native");
        let script = fs::read_to_string(&f.options.executable)?.replace(
            "dump) for last do :; done; /bin/cat \"$last\";;",
            &format!("dump) for last do :; done; printf started > {}; while [ ! -e {} ]; do sleep 0.01; done; /bin/cat \"$last\";;", quote(&marker), quote(&gate)),
        );
        fs::write(&f.options.executable, script)?;
        let db = f.db.clone();
        let config_path = f.paths.config_path.clone();
        let mutate = std::thread::spawn(move || -> Result<()> {
            wait_for(&marker)?;
            if change_layout {
                let mut run = db.get_run("RUN1")?.unwrap();
                run.library_layout = LibraryLayout::Paired;
                db.upsert_run(&run)?;
            } else {
                let mut config = ProjectConfig::load(&config_path)?;
                config.download.prefer = DownloadPreference::Fastq;
                config.save(&config_path)?;
            }
            fs::write(&gate, b"continue")?;
            Ok(())
        });
        let result = f.extract();
        check_control(mutate.join().expect("source mutation thread"), &result)?;
        assert!(result.is_err());
        f.assert_preserved(&head)?;
        assert_eq!(
            f.db.committed_generation_history(OutputGroup::Extract, "RUN1")?
                .len(),
            1
        );
    }
    Ok(())
}

#[test]
fn retargeting_the_executable_during_decoding_cannot_publish_under_its_old_digest() -> Result<()> {
    use std::os::unix::fs::symlink;
    let mut f = Fixture::new(SINGLE, LibraryLayout::Single)?;
    let head = f.extract()?;
    let original = f.options.executable.clone();
    let marker = f.paths.root.join("native-started");
    let gate = f.paths.root.join("release-native");
    let script = fs::read_to_string(&original)?.replace(
        "dump) for last do :; done; /bin/cat \"$last\";;",
        &format!("dump) for last do :; done; printf started > {}; while [ ! -e {} ]; do sleep 0.01; done; /bin/cat \"$last\";;", quote(&marker), quote(&gate)),
    );
    fs::write(&original, &script)?;
    let replacement = f.paths.root.join("replacement-xsra");
    fs::write(&replacement, format!("{script}\n# different tool\n"))?;
    let alias = f.paths.root.join("selected-xsra");
    symlink(&original, &alias)?;
    f.options.executable = alias.clone();
    let mutation = std::thread::spawn(move || -> Result<()> {
        wait_for(&marker)?;
        fs::remove_file(&alias)?;
        symlink(&replacement, &alias)?;
        fs::write(&gate, b"continue")?;
        Ok(())
    });
    let result = f.extract();
    check_control(mutation.join().expect("tool mutation thread"), &result)?;
    assert!(result.is_err());
    f.assert_preserved(&head)?;
    Ok(())
}
