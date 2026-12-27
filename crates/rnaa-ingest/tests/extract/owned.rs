use super::*;
use rnaa_ingest::{
    download,
    extract::{BeforeDecoding, ReadDemand, extract_owned},
};
use rnaa_storage::{
    ArtifactKind, ArtifactRecord, Database, ProjectConfig, RemoteFile, RemoteFileKind,
    config::DownloadPreference,
    error::{Condition, FailureClass, condition},
    generations::{Generation, GenerationHead, OutputGroup},
    jobs::{JobLease, JobOutcome},
};
use std::sync::Arc;
#[path = "owned_selection.rs"]
mod selection;
#[path = "owned_source.rs"]
mod source;

struct Fixture {
    _root: tempfile::TempDir,
    paths: ProjectPaths,
    db: Database,
    config: ProjectConfig,
    run: RunRecord,
    archive: ManifestArtifact,
    options: ExtractOptions,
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
        let options = ExtractOptions {
            timeout: Duration::from_secs(20),
            ..ExtractOptions::from_config(&rnaa_storage::ExtractionConfig::default())?
        };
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
            layout_change: None,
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

    /// Extract, and call `act` once before the first read is decoded.
    fn extract_during(&self, act: impl Fn(&Self, &str) + Send + Sync) -> Result<GenerationHead> {
        let (started, wait) = std::sync::mpsc::channel();
        let (go_on, resume) = std::sync::mpsc::channel();
        let resume = std::sync::Mutex::new(resume);
        let mut options = self.options.clone();
        options.before_decoding = Some(BeforeDecoding(Arc::new(move || {
            started.send(()).unwrap();
            resume.lock().unwrap().recv().unwrap();
        })));
        let lease = self.lease()?;
        let attempt = lease.attempt_id().to_owned();
        let act = &act;
        std::thread::scope(|scope| {
            scope.spawn(move || {
                // An extraction that ends early drops the other side.
                if wait.recv().is_ok() {
                    act(self, &attempt);
                    go_on.send(()).unwrap();
                }
            });
            let result = archive_fixture::extract(
                lease,
                &self.paths,
                &self.config,
                &self.run,
                &self.archive,
                &options,
            );
            drop(options);
            result
        })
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
        (single(), LibraryLayout::Single),
        (paired(), LibraryLayout::Paired),
    ] {
        let mut f = Fixture::new(&body, layout)?;
        f.config.resources.memory_mb = 768;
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
    let (mut f, head) = Fixture::extracted(&single(), LibraryLayout::Single)?;
    f.publish_archive(&single(), "alias.sra")?;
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
    let mut f = Fixture::new(&single(), LibraryLayout::Single)?;
    // Less than one decoding thread needs.
    f.config.resources.memory_mb = 96;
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
fn unowned_or_incomplete_archive_inputs_and_wrong_job_scope_are_refused() -> Result<()> {
    let f = Fixture::new(&single(), LibraryLayout::Single)?;
    let copied = f.paths.root.join("same-bytes.sra");
    fs::write(&copied, single())?;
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
    for extra_kind in [ArtifactKind::Sra, ArtifactKind::Counts] {
        let mut f = Fixture::new(&single(), LibraryLayout::Single)?;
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
            fs::write(&path, single())?;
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
    let (mut f, head) = Fixture::extracted(&single(), LibraryLayout::Single)?;
    f.publish_archive(b"not an archive", "new.sra")?;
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
    assert!(unpublished.entries.is_empty()); // It failed before it had outputs.
    Ok(())
}

#[test]
fn invalid_run_names_cannot_create_private_outputs() -> Result<()> {
    let mut f = Fixture::new(&single(), LibraryLayout::Single)?;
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
fn cancellation_and_deadline_close_the_attempt_without_publishing() -> Result<()> {
    for (cancel, expected, state) in [
        (true, Condition::Cancelled, "CANCELLED"),
        (false, Condition::ResourceRefused, "FAILED"),
    ] {
        let (mut f, head) = Fixture::extracted(&single(), LibraryLayout::Single)?;
        f.run.library_layout = LibraryLayout::Paired;
        f.publish_archive(&paired(), "other.sra")?;
        let wait = Duration::from_secs(2);
        if !cancel {
            f.options.timeout = wait;
        }
        let error = f
            .extract_during(|f, attempt| {
                if cancel {
                    assert!(f.db.cancel_job(attempt).unwrap());
                } else {
                    let started = std::time::Instant::now();
                    rnaa_runtime::test_wait::until(2 * wait, "the deadline", || {
                        started.elapsed() > wait
                    });
                }
            })
            .unwrap_err();
        assert_eq!(condition(&error), Some(expected), "{error:#}");
        f.assert_preserved(&head)?;
        assert_eq!(f.db.list_job_attempts(1)?[0].state, state);
    }
    Ok(())
}

#[test]
fn changed_sources_during_extraction_refuse_publication() -> Result<()> {
    for change in ["layout", "policy", "archive"] {
        let f = Fixture::new(&single(), LibraryLayout::Single)?;
        let error = f
            .extract_during(|f, _| match change {
                "layout" => {
                    let mut run = f.db.get_run_for_ingest("RUN1").unwrap().unwrap();
                    run.library_layout = LibraryLayout::Paired;
                    f.db.upsert_run(&run).unwrap();
                }
                "policy" => {
                    let mut config = ProjectConfig::load(&f.paths.config_path).unwrap();
                    config.download.prefer = DownloadPreference::Fastq;
                    config.save(&f.paths.config_path).unwrap();
                }
                _ => {
                    // Another file with the same bytes is a change, too.
                    let copy = f.paths.root.join("copy.sra");
                    fs::copy(&f.archive.path, &copy).unwrap();
                    fs::rename(&copy, &f.archive.path).unwrap();
                }
            })
            .unwrap_err();
        assert_eq!(
            condition(&error),
            Some(Condition::InputChanged),
            "{change}: {error:#}"
        );
        assert!(f.head()?.is_none());
    }
    Ok(())
}

#[test]
fn damaged_archives_and_impossible_qualities_fail_before_publication() -> Result<()> {
    let mut damaged = single();
    let last = damaged.len() - 1;
    damaged[last - 60] ^= 1;
    let mut truncated = single();
    truncated.truncate(last);
    let quality = fixture::archive(&[vec![Read::new("ACGT", "III\u{7f}")]]);
    for body in [damaged, truncated, quality, fixture::archive(&[])] {
        let f = Fixture::new(&body, LibraryLayout::Single)?;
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
fn a_wrong_layout_and_a_small_limit_are_reported_before_decoding() -> Result<()> {
    let f = Fixture::new(&single(), LibraryLayout::Paired)?;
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

    let mut f = Fixture::new(&paired(), LibraryLayout::Paired)?;
    f.options.max_output_bytes = 50;
    let error = f.extract().unwrap_err();
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    assert!(format!("{error:#}").contains("extract.max_output_bytes = 50"));
    // Zero leaves the size to the archive and the free space.
    f.options.max_output_bytes = 0;
    let head = f.extract()?;
    assert!(f.db.verify_generation_head(&head)?);
    Ok(())
}

/// Publish the reads of `donor` in `f` as if another program made them.
fn publish_as(f: &Fixture, donor: &Fixture, engines: &[(&str, &str)]) -> Result<GenerationHead> {
    let head = donor.head()?.context("donor extraction")?;
    let mut request = donor
        .db
        .scientific_request(&head.request_sha256)?
        .context("donor request")?;
    request.engines = engines
        .iter()
        .map(|(name, value)| ((*name).to_owned(), (*value).to_owned()))
        .collect();
    let mut lease = f.lease()?;
    let db = lease.database();
    db.set_job_request(&request.digest()?)?;
    let mut generation = Generation::begin(&db, OutputGroup::Extract)?;
    let dir = generation.paths(&f.paths)?.extract_run_dir("RUN1");
    fs::create_dir_all(&dir)?;
    let mut records = Vec::new();
    for output in donor.db.generation_output_artifacts(&head)? {
        let path = dir.join(std::path::Path::new(&output.path).file_name().unwrap());
        fs::copy(&output.path, &path)?;
        let kind = match output.kind.as_str() {
            "FASTQ_SINGLE" => ArtifactKind::FastqSingle,
            _ => ArtifactKind::Manifest,
        };
        let file = ManifestArtifact::snapshot(&output.kind, &path)?;
        records.push(record(&db, kind, &file));
    }
    let fence = db.job_fence();
    rnaa_storage::jobs::lifecycle::Publication::new(
        &mut generation,
        &request,
        std::slice::from_ref(&f.archive),
    )
    .commit(
        &records,
        &fence,
        |_| Ok(()),
        |db, ()| db.set_run_state("RUN1", RunState::Verified, None),
    )?;
    lease.finish(JobOutcome::Succeeded, None)?;
    f.head()?.context("published extraction")
}

#[test]
fn reads_that_xsra_made_stay_valid_for_the_same_archive() -> Result<()> {
    let (donor, _) = Fixture::extracted(&single(), LibraryLayout::Single)?;
    // The versions of RNAA up to 0.9 used this one.
    for (version, valid) in [("0.2.29", true), ("0.3.0", false)] {
        let mut f = Fixture::new(&single(), LibraryLayout::Single)?;
        let engines = [("xsra", version), ("xsra_executable_sha256", "abc")];
        let old = publish_as(&f, &donor, &engines)?;
        f.publish_archive(&single(), "alias.sra")?;
        let head = f.extract()?;
        assert_eq!(head.generation_id == old.generation_id, valid, "{version}");
        assert_eq!(head.request_sha256 == old.request_sha256, valid);
        if valid {
            f.assert_current_archive_binding()?;
        }
    }
    Ok(())
}

#[test]
fn output_larger_than_its_blocks_is_complete_and_hashed_in_order() -> Result<()> {
    use sha2::{Digest, Sha256};
    use std::fmt::Write as _;
    const SPOTS: usize = 12_000;
    let (mut spots, mut expected) = (Vec::new(), [String::new(), String::new()]);
    for spot in 1..=SPOTS {
        let mut reads = Vec::new();
        for mate in 0..2 {
            let base = ["ACGT", "TTGC"][mate].repeat(40 + spot % 7);
            let quality = ["I", "J"][mate].repeat(base.len());
            write!(
                expected[mate],
                "@RUN1.{spot}/{}\n{base}\n+\n{quality}\n",
                mate + 1
            )?;
            reads.push(Read::new(&base, &quality));
        }
        spots.push(reads);
    }
    let f = Fixture::new(&fixture::archive(&spots), LibraryLayout::Paired)?;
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
