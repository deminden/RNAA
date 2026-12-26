use super::*;
use rnaa_ingest::{
    download,
    extract::{ReadDemand, extract_owned},
};
use rnaa_storage::{
    ArtifactKind, ArtifactRecord, Database, ProjectConfig, RemoteFile, RemoteFileKind,
    config::DownloadPreference,
    error::{Condition, FailureClass, condition},
    generations::{Generation, GenerationHead, OutputGroup},
    jobs::{JobLease, JobOutcome},
};
#[path = "control.rs"]
mod control;
#[path = "owned_selection.rs"]
mod selection;
#[path = "owned_source.rs"]
mod source;
use control::{DecoderGate, isolated_extraction_case};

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
    fn extracted(body: &[u8], layout: LibraryLayout) -> Result<(Self, GenerationHead)> {
        let fixture = Self::new(body, layout)?;
        let head = fixture.extract()?;
        Ok((fixture, head))
    }

    fn new(body: &[u8], layout: LibraryLayout) -> Result<Self> {
        let root = tempfile::tempdir()?;
        let paths = ProjectPaths::new(root.path());
        let options = fake_tool(&paths.root)?;
        let mut config = ProjectConfig::default();
        config.download.prefer = DownloadPreference::Sra;
        config.resources = archive_fixture::resources(&paths.root, 2);
        let mut run = run(layout);
        run.remote_files = vec![RemoteFile {
            url: "https://example.invalid/RUN1.sra".into(),
            md5: None,
            bytes: None,
            kind: RemoteFileKind::Sra,
            basename: "RUN1.sra".into(),
        }];
        let db = archive_fixture::create_project(&paths, &config, &mut run)?;
        let archive = seed_archive(&db, &paths, &config, &run, body)?;
        Ok(Self {
            _root: root,
            paths,
            db,
            config,
            run,
            archive,
            options,
        })
    }
    fn publish_archive(&mut self, body: &[u8], name: &str) -> Result<()> {
        self.run.remote_files[0].basename = name.into();
        self.db.upsert_run(&self.run)?;
        self.archive = seed_archive(&self.db, &self.paths, &self.config, &self.run, body)?;
        Ok(())
    }

    fn lease(&self) -> Result<JobLease> {
        archive_fixture::extraction_lease(&self.db, "RUN1")
    }
    fn extract(&self) -> Result<GenerationHead> {
        archive_fixture::extract(
            self.lease()?,
            &self.paths,
            &self.config,
            &self.run,
            &self.archive,
            &self.options,
        )
    }

    fn head(&self) -> Result<Option<GenerationHead>> {
        self.db.generation_head(OutputGroup::Extract, "RUN1")
    }

    #[track_caller]
    fn assert_current_archive_binding(&self) -> Result<()> {
        let binding = self
            .db
            .generation_input_binding(OutputGroup::Extract, "RUN1")?
            .context("expected a binding to the current archive")?;
        assert_eq!(
            binding.inputs.as_slice(),
            std::slice::from_ref(&self.archive)
        );
        let download = self
            .db
            .generation_head(OutputGroup::Download, "RUN1")?
            .context("expected a selected download generation")?;
        assert_eq!(
            binding.dependencies[0].producer_generation_id,
            download.generation_id
        );
        self.db.verify_input_binding(&binding, &Fence::never())
    }

    fn gate_decoder(
        &self,
        configure: impl FnOnce(String) -> String,
    ) -> Result<(DecoderGate, String)> {
        let original = configure(fs::read_to_string(&self.options.executable)?);
        let (gate, script) = DecoderGate::new(&self.paths.root, &original)?;
        fs::write(&self.options.executable, &script)?;
        Ok((gate, script))
    }

    #[track_caller]
    fn assert_only_result(&self, head: &GenerationHead) -> Result<()> {
        self.assert_preserved(head)?;
        assert_eq!(
            self.db
                .committed_generation_history(OutputGroup::Extract, "RUN1")?
                .len(),
            1
        );
        Ok(())
    }

    fn assert_preserved(&self, head: &GenerationHead) -> Result<()> {
        assert_eq!(self.head()?.as_ref(), Some(head));
        assert!(self.db.verify_generation_head(head)?);
        assert_eq!(self.db.run_state("RUN1")?.unwrap(), RunState::ExtractFailed);
        Ok(())
    }
}
fn seed_archive(
    db: &Database,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    run: &RunRecord,
    body: &[u8],
) -> Result<ManifestArtifact> {
    let lease = archive_fixture::download_lease(db, run)?;
    archive_fixture::seed_archive(lease, paths, config, run, &[], |path, _| {
        Ok(fs::write(path, body)?)
    })
}

fn record(db: &Database, kind: ArtifactKind, file: &ManifestArtifact) -> ArtifactRecord {
    ArtifactRecord::local(db.project_id(), Some("RUN1"), kind, file.clone())
}

#[test]
fn single_and_paired_publication_keep_archives_and_reads_in_separate_sealed_producers() -> Result<()>
{
    for (body, layout) in [
        (SINGLE, LibraryLayout::Single),
        (PAIRED, LibraryLayout::Paired),
    ] {
        let crlf = std::str::from_utf8(body)?.replace('\n', "\r\n");
        let mut f = Fixture::new(crlf.as_bytes(), layout)?;
        f.config.resources.memory_mb = 768;
        f.options.child_memory_bytes = 512 * 1024 * 1024;
        f.config.save(&f.paths.config_path)?;
        f.db.set_project_config(&f.config)?;
        let download =
            f.db.generation_head(OutputGroup::Download, "RUN1")?
                .unwrap();
        let head = f.extract()?;
        assert_eq!(f.db.run_state("RUN1")?.unwrap(), RunState::Verified);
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
        for output in outputs
            .iter()
            .filter(|file| file.kind.starts_with("FASTQ_"))
        {
            let expected = match output.kind.as_str() {
                "FASTQ_SINGLE" => "@RUN1.1\nACGT\n+\nIIII\n@RUN1.2\nTGCA\n+\nJJJJ\n",
                "FASTQ_R1" => "@RUN1.1/1\nACGT\n+\nIIII\n@RUN1.2/1\nACGT\n+\nJJJJ\n",
                "FASTQ_R2" => "@RUN1.1/2\nTGCA\n+\nIIII\n@RUN1.2/2\nTGCA\n+\nJJJJ\n",
                kind => panic!("unexpected extraction artifact {kind}"),
            };
            assert_eq!(fs::read_to_string(&output.path)?, expected);
            use sha2::{Digest, Sha256};
            assert_eq!(output.bytes, expected.len() as u64);
            assert_eq!(output.checksum, hex::encode(Sha256::digest(expected)));
        }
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
    if !isolated_extraction_case(
        "owned::archive_alias_and_operational_caps_reuse_the_verified_result_with_current_lineage",
    )? {
        return Ok(());
    }
    let (mut f, head) = Fixture::extracted(SINGLE, LibraryLayout::Single)?;
    f.publish_archive(SINGLE, "alias.sra")?;
    f.options.max_output_bytes = 1;
    f.options.timeout = Duration::from_millis(1);
    f.options.max_cpu_threads = 1;
    assert_eq!(f.extract()?, head);
    f.assert_current_archive_binding()?;
    assert_eq!(f.db.run_state("RUN1")?.unwrap(), RunState::Verified);
    Ok(())
}

#[test]
fn an_impossible_metadata_and_execution_total_fails_before_creating_a_generation() -> Result<()> {
    if !isolated_extraction_case(
        "owned::an_impossible_metadata_and_execution_total_fails_before_creating_a_generation",
    )? {
        return Ok(());
    }
    let mut f = Fixture::new(SINGLE, LibraryLayout::Single)?;
    f.config.resources.memory_mb = 608;
    f.config.save(&f.paths.config_path)?;
    f.db.set_project_config(&f.config)?;
    let error = f.extract().unwrap_err();
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    assert!(f.head()?.is_none());
    let preview =
        f.db.unpublished_generation_gc(rnaa_storage::generations::GenerationGcOptions {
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
    if !isolated_extraction_case(
        "owned::missing_or_changed_executable_cannot_silently_select_the_previous_request",
    )? {
        return Ok(());
    }
    let (mut f, head) = Fixture::extracted(SINGLE, LibraryLayout::Single)?;
    let executable = f.options.executable.clone();
    f.options.executable = f.paths.root.join("missing-xsra");
    let error = f.extract().unwrap_err();
    assert_eq!(
        condition(&error),
        Some(Condition::InvalidConfiguration),
        "{error:#}"
    );
    f.assert_preserved(&head)?;
    f.options.executable = executable;
    let mut script = fs::read(&f.options.executable)?;
    script.extend_from_slice(b"\n# changed qualified executable bytes\n");
    fs::write(&f.options.executable, script)?;
    f.options.max_output_bytes = 1;
    assert_eq!(
        condition(&f.extract().unwrap_err()),
        Some(Condition::ResourceRefused)
    );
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
    if !isolated_extraction_case(
        "owned::unowned_or_incomplete_archive_inputs_and_wrong_job_scope_are_refused",
    )? {
        return Ok(());
    }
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
            &f.options,
            ReadDemand::Physical,
        )
        .is_err()
    );
    assert!(f.head()?.is_none());
    let wrong = JobLease::try_acquire(
        &f.db,
        rnaa_storage::jobs::JobStage::Quant,
        Some("RUN1"),
        &[RunState::ExtractFailed],
    )?
    .unwrap();
    assert!(
        extract_owned(
            wrong,
            &f.paths,
            &f.config,
            &f.run,
            &f.archive,
            &f.options,
            ReadDemand::Physical
        )
        .is_err()
    );
    assert!(f.head()?.is_none());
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
    if !isolated_extraction_case(
        "owned::multi_archive_or_mixed_download_outputs_cannot_be_mistaken_for_one_complete_archive",
    )? {
        return Ok(());
    }
    for extra_kind in [ArtifactKind::Sra, ArtifactKind::Counts] {
        let mut f = Fixture::new(SINGLE, LibraryLayout::Single)?;
        let mut lease = JobLease::try_acquire(
            &f.db,
            rnaa_storage::jobs::JobStage::Download,
            Some("RUN1"),
            &[RunState::ExtractPending],
        )?
        .unwrap();
        let db = lease.database();
        let digest = download::source_request_digest(&f.run, f.config.download.prefer)?;
        db.set_job_request(&digest)?;
        let mut generation = Generation::begin(&db, OutputGroup::Download)?;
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
            db.set_run_state("RUN1", RunState::ExtractPending, None)
        })?;
        lease.finish(JobOutcome::Succeeded, None)?;
        drop(generation);
        drop(lease);
        let error = f.extract().unwrap_err();
        assert_eq!(
            condition(&error),
            Some(Condition::InvalidInput),
            "{error:#}"
        );
        assert!(f.head()?.is_none());
    }
    Ok(())
}

#[test]
fn malformed_new_archive_preserves_previous_outputs_and_records_failed_attempt() -> Result<()> {
    if !isolated_extraction_case(
        "owned::malformed_new_archive_preserves_previous_outputs_and_records_failed_attempt",
    )? {
        return Ok(());
    }
    let (mut f, head) = Fixture::extracted(SINGLE, LibraryLayout::Single)?;
    f.publish_archive(b"@archive.1.0\nAC\n+\nII\n", "new.sra")?;
    assert_eq!(
        condition(&f.extract().unwrap_err()),
        Some(Condition::InvalidInput)
    );
    f.assert_only_result(&head)?;
    assert_eq!(f.db.list_job_attempts(1)?[0].state, "FAILED");
    assert_eq!(f.db.recover_generations()?, 0); // Normal unwind already abandoned it.
    let unpublished =
        f.db.unpublished_generation_gc(rnaa_storage::generations::GenerationGcOptions {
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
    if !isolated_extraction_case(
        "owned::a_pre_execution_failure_keeps_its_actual_error_when_the_control_point_is_never_reached",
    )? {
        return Ok(());
    }
    let (f, head) = Fixture::extracted(SINGLE, LibraryLayout::Single)?;
    let (gate, _) = f.gate_decoder(|script| script.replace("xsra 0.2.29", "xsra unsupported"))?;
    let error = gate
        .during(|| f.extract(), || panic!("unsupported tool reached decode"))
        .expect_err("failed tool must not satisfy the execution handshake");
    assert_eq!(condition(&error), Some(Condition::InvalidConfiguration));
    f.assert_only_result(&head)?;
    assert_eq!(f.db.list_job_attempts(1)?[0].state, "FAILED");
    Ok(())
}

#[test]
fn cancellation_and_deadline_close_the_native_attempt_without_publishing() -> Result<()> {
    if !isolated_extraction_case(
        "owned::cancellation_and_deadline_close_the_native_attempt_without_publishing",
    )? {
        return Ok(());
    }
    for (cancel, expected, state) in [
        (true, Condition::Cancelled, "CANCELLED"),
        (false, Condition::ResourceRefused, "FAILED"),
    ] {
        let (mut f, head) = Fixture::extracted(SINGLE, LibraryLayout::Single)?;
        let (gate, _) = f.gate_decoder(std::convert::identity)?;
        if !cancel {
            f.options.timeout = Duration::from_secs(3);
        }
        let lease = f.lease()?;
        let attempt = lease.attempt_id().to_string();
        let result = gate.during(
            || archive_fixture::extract(lease, &f.paths, &f.config, &f.run, &f.archive, &f.options),
            || {
                if cancel {
                    assert!(f.db.cancel_job(&attempt)?);
                }
                Ok(false)
            },
        )?;
        assert_eq!(condition(&result.unwrap_err()), Some(expected));
        f.assert_preserved(&head)?;
        assert_eq!(f.db.list_job_attempts(1)?[0].state, state);
    }
    Ok(())
}

#[test]
fn changed_sources_during_extraction_refuse_publication() -> Result<()> {
    use std::os::unix::fs::PermissionsExt;
    if !isolated_extraction_case("owned::changed_sources_during_extraction_refuse_publication")? {
        return Ok(());
    }
    for change in ["layout", "policy", "archive"] {
        let (f, head) = Fixture::extracted(SINGLE, LibraryLayout::Single)?;
        let (gate, _) = f.gate_decoder(std::convert::identity)?;
        let result = gate.during(
            || f.extract(),
            || {
                match change {
                    "layout" => {
                        let mut run = f.db.get_run_for_ingest("RUN1")?.unwrap();
                        run.library_layout = LibraryLayout::Paired;
                        f.db.upsert_run(&run)?;
                    }
                    "policy" => {
                        let mut config = ProjectConfig::load(&f.paths.config_path)?;
                        config.download.prefer = DownloadPreference::Fastq;
                        config.save(&f.paths.config_path)?;
                    }
                    "archive" => {
                        fs::set_permissions(&f.archive.path, fs::Permissions::from_mode(0o600))?;
                        let changed = String::from_utf8_lossy(SINGLE).replace("ACGT", "TCGT");
                        fs::write(&f.archive.path, changed)?;
                    }
                    _ => unreachable!(),
                }
                Ok(true)
            },
        )?;
        let error = result.unwrap_err();
        assert_eq!(
            condition(&error),
            Some(Condition::InputChanged),
            "{error:#}"
        );
        f.assert_only_result(&head)?;
    }
    Ok(())
}

#[test]
fn invalid_biological_records_fail_before_publication() -> Result<()> {
    if !isolated_extraction_case("owned::invalid_biological_records_fail_before_publication")? {
        return Ok(());
    }
    for body in [
        b"@archive.1.0\nACGT\n+\nIIII\n".as_slice(),
        b"@archive.extra.1.0\nACGT\n+\nIIII\n@archive.extra.2.0\nACGT\n+\nIIII\n",
        b"@archive.1.0\nACGT\n+\n    \n@archive.2.0\nACGT\n+\nIIII\n",
        b"@archive.2.0\nACGT\n+\nIIII\n@archive.1.0\nACGT\n+\nIIII\n",
        b"@archive.1.0\nACGT\n+\nIIII\n@archive.2.0\nACGT\n+\nIIII\n@archive.3.0\nACGT\n+\nIIII\n",
        b"@archive.1.0\nACGT\n+\nIIII\n@archive.2.0\nACGT\n+\nIIII",
        b"@archive.1.0\nACG\r\r\n+\nIIII\n@archive.2.0\nACGT\n+\nIIII\n",
    ] {
        let f = Fixture::new(body, LibraryLayout::Single)?;
        let error = f.extract().unwrap_err();
        assert_eq!(
            condition(&error),
            Some(Condition::InvalidInput),
            "{error:#}"
        );
        assert!(f.head()?.is_none());
    }
    Ok(())
}

#[test]
fn invalid_run_names_cannot_create_private_outputs() -> Result<()> {
    if !isolated_extraction_case("owned::invalid_run_names_cannot_create_private_outputs")? {
        return Ok(());
    }
    let mut f = Fixture::new(SINGLE, LibraryLayout::Single)?;
    for name in [
        "../outside",
        "space name",
        "line\nname",
        ".",
        "",
        &"a".repeat(241),
    ] {
        f.run.run_accession = name.into();
        assert_eq!(
            condition(&f.extract().unwrap_err()),
            Some(Condition::InvalidInput)
        );
        assert!(f.head()?.is_none());
        assert!(!f.paths.root.join("extract").exists());
    }
    Ok(())
}

#[test]
fn retargeting_the_executable_during_decoding_cannot_publish_under_its_old_digest() -> Result<()> {
    use std::os::unix::fs::symlink;
    if !isolated_extraction_case(
        "owned::retargeting_the_executable_during_decoding_cannot_publish_under_its_old_digest",
    )? {
        return Ok(());
    }
    let (mut f, head) = Fixture::extracted(SINGLE, LibraryLayout::Single)?;
    let original = f.options.executable.clone();
    let (gate, script) = f.gate_decoder(std::convert::identity)?;
    let replacement = f.paths.root.join("replacement-xsra");
    fs::write(&replacement, format!("{script}\n# different tool\n"))?;
    let alias = f.paths.root.join("selected-xsra");
    symlink(&original, &alias)?;
    f.options.executable = alias.clone();
    let result = gate.during(
        || f.extract(),
        || {
            fs::remove_file(&alias)?;
            symlink(&replacement, &alias)?;
            Ok(true)
        },
    )?;
    assert!(result.is_err());
    f.assert_preserved(&head)?;
    Ok(())
}

/// Let the fake decoder describe its segments like xsra does.
fn describe_segments(f: &Fixture, segments: &[(&str, u32)]) -> Result<()> {
    let stats = segments
        .iter()
        .map(|(kind, length)| format!("{{\"segment_type\":\"{kind}\",\"mean_length\":{length}}}"))
        .collect::<Vec<_>>()
        .join(",");
    let script = fs::read_to_string(&f.options.executable)?;
    let plain = "{\"total_spots\":2}";
    assert!(script.contains(plain));
    Ok(fs::write(
        &f.options.executable,
        script.replace(plain, &format!("{{\"total_spots\":2,\"stats\":[{stats}]}}")),
    )?)
}

#[test]
fn a_wrong_layout_and_a_small_limit_are_reported_before_decoding() -> Result<()> {
    if !isolated_extraction_case(
        "owned::a_wrong_layout_and_a_small_limit_are_reported_before_decoding",
    )? {
        return Ok(());
    }
    let f = Fixture::new(SINGLE, LibraryLayout::Paired)?;
    describe_segments(&f, &[("Biological", 4), ("Technical", 0)])?;
    let error = f.extract().unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InvalidInput));
    let message = format!("{error:#}");
    assert!(
        message.contains("RUN1 is declared PAIRED, but its archive has 1 biological read"),
        "{message}"
    );
    let failure = f.db.run_failure("RUN1", &message)?;
    assert_eq!(failure.class, FailureClass::NeedsSetting);
    assert_eq!(failure.setting.as_deref(), Some("library_layout"));

    let mut f = Fixture::new(PAIRED, LibraryLayout::Paired)?;
    describe_segments(&f, &[("Biological", 4), ("Biological", 4)])?;
    f.options.max_output_bytes = 50;
    let error = f.extract().unwrap_err();
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    assert!(format!("{error:#}").contains("extract.max_output_bytes = 50"));
    // Zero leaves the size to the archive's description and the free space.
    f.options.max_output_bytes = 0;
    let head = f.extract()?;
    assert!(f.db.verify_generation_head(&head)?);
    Ok(())
}

#[test]
fn an_archive_that_needs_references_says_so_and_fetching_them_keeps_the_request() -> Result<()> {
    if !isolated_extraction_case(
        "owned::an_archive_that_needs_references_says_so_and_fetching_them_keeps_the_request",
    )? {
        return Ok(());
    }
    let (mut f, head) = Fixture::extracted(SINGLE, LibraryLayout::Single)?;
    f.options.fetch_references = !f.options.fetch_references;
    assert_eq!(f.extract()?.generation_id, head.generation_id);

    let f = Fixture::new(SINGLE, LibraryLayout::Single)?;
    let script = fs::read_to_string(&f.options.executable)?;
    fs::write(
        &f.options.executable,
        script.replace(
            "describe) printf",
            "describe) echo 'Error: VDB error: directory not found while opening manager within virtual file system module' >&2; exit 1; printf",
        ),
    )?;
    let error = f.extract().unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InvalidInput));
    assert!(
        format!("{error:#}").contains("fetch_references = true"),
        "{error:#}"
    );
    Ok(())
}

#[test]
fn a_decoder_that_outgrows_its_memory_names_the_setting() -> Result<()> {
    if !isolated_extraction_case("owned::a_decoder_that_outgrows_its_memory_names_the_setting")? {
        return Ok(());
    }
    let mut f = Fixture::new(SINGLE, LibraryLayout::Single)?;
    let script = fs::read_to_string(&f.options.executable)?;
    fs::write(
        &f.options.executable,
        script.replace("describe) printf", "describe) sleep 2; printf"),
    )?;
    f.options.child_memory_bytes = 4096;
    let error = f.extract().unwrap_err();
    let failure = rnaa_storage::error::Failure::of(&error);
    assert_eq!(failure.resource.as_deref(), Some("memory"), "{error:#}");
    assert!(
        format!("{error:#}").contains("child_memory_bytes under [extract]"),
        "{error:#}"
    );
    Ok(())
}

#[test]
fn output_larger_than_its_blocks_is_complete_and_hashed_in_order() -> Result<()> {
    if !isolated_extraction_case(
        "owned::output_larger_than_its_blocks_is_complete_and_hashed_in_order",
    )? {
        return Ok(());
    }
    use sha2::{Digest, Sha256};
    use std::fmt::Write as _;
    const SPOTS: usize = 12_000;
    let (mut body, mut expected) = (String::new(), [String::new(), String::new()]);
    for spot in 1..=SPOTS {
        for mate in 0..2 {
            let base = ["ACGT", "TTGC"][mate].repeat(40 + spot % 7);
            let quality = ["I", "J"][mate].repeat(base.len());
            write!(body, "@archive.{spot}.{mate}\n{base}\n+\n{quality}\n")?;
            write!(
                expected[mate],
                "@RUN1.{spot}/{}\n{base}\n+\n{quality}\n",
                mate + 1
            )?;
        }
    }
    let f = Fixture::new(body.as_bytes(), LibraryLayout::Paired)?;
    let script = fs::read_to_string(&f.options.executable)?;
    fs::write(
        &f.options.executable,
        script.replace("\"total_spots\":2", &format!("\"total_spots\":{SPOTS}")),
    )?;
    let mut f = f;
    f.options.max_output_bytes = 0;
    let head = f.extract()?;
    let outputs = f.db.generation_output_artifacts(&head)?;
    for (kind, expected) in ["FASTQ_R1", "FASTQ_R2"].into_iter().zip(&expected) {
        assert!(expected.len() > 3 * 1024 * 1024);
        let output = outputs.iter().find(|file| file.kind == kind).unwrap();
        assert!(fs::read(&output.path)? == expected.as_bytes(), "{kind}");
        assert_eq!(output.checksum, hex::encode(Sha256::digest(expected)));
        assert_eq!(output.bytes, expected.len() as u64);
    }
    Ok(())
}
