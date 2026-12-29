use super::*;
use rnaa_storage::cohorts::CohortSnapshot;
use rnaa_storage::config::MetadataMergeStrategy;
use rnaa_storage::error::condition;
use rnaa_storage::model::InputType;
mod archives;

type StudyFixture = (
    tempfile::TempDir,
    ProjectPaths,
    ProjectConfig,
    Database,
    EnaResolver,
);

fn study_fixture(config: ProjectConfig) -> Result<StudyFixture> {
    let root = tempfile::tempdir()?;
    let paths = ProjectPaths::new(root.path());
    paths.ensure_layout()?;
    config.save(&paths.config_path)?;
    let db = Database::create(root.path(), &config)?;
    db.add_input("SRP114962", InputType::Study)?;
    let resolver = EnaResolver::new(config.resolver.fields.clone())?;
    Ok((root, paths, config, db, resolver))
}

#[test]
fn metadata_conflicts_cannot_publish_new_cohort_and_explicit_resolution_preserves_edits()
-> Result<()> {
    let (_root, paths, config, db, resolver) = study_fixture(ProjectConfig::default())?;
    let fetch = |condition: &str| -> Result<Vec<RunRecord>> {
        let mut runs = EnaResolver::parse_report_rows(
            include_str!("../../../../fixtures/ena_srp114962.json"),
            db.project_id(),
        )?;
        for run in &mut runs {
            run.metadata.insert("condition".into(), condition.into());
        }
        Ok(runs)
    };
    resolver.resolve_project_owned(
        &db,
        &paths,
        &config,
        &Fence::never(),
        |_| fetch("control"),
        |_: &str| Ok(None),
    )?;
    let cohort = db.active_cohort()?.unwrap();
    let publication = db.metadata_publication()?.unwrap();
    let edited = fs::read_to_string(paths.samplesheet_path())?.replace("control", "edited");
    fs::write(paths.samplesheet_path(), &edited)?;
    let failure = resolver.resolve_project_owned(
        &db,
        &paths,
        &config,
        &Fence::never(),
        |_| fetch("source-update"),
        |_: &str| Ok(None),
    );
    assert_eq!(
        condition(&failure.unwrap_err()),
        Some(Condition::InputChanged)
    );
    assert_eq!(db.active_cohort()?.unwrap().cohort_id, cohort.cohort_id);
    assert_eq!(
        db.metadata_publication()?.unwrap().publication_id,
        publication.publication_id
    );
    assert!(
        CohortSnapshot::capture(&db)?
            .1
            .iter()
            .all(|run| run.metadata["condition"] == "control")
    );
    assert_eq!(fs::read_to_string(paths.samplesheet_path())?, edited);
    resolver
        .with_metadata_conflicts(ConflictPolicy::KeepLocal)
        .resolve_project_owned(
            &db,
            &paths,
            &config,
            &Fence::never(),
            |_| fetch("source-update"),
            |_: &str| Ok(None),
        )?;
    assert_ne!(db.active_cohort()?.unwrap().cohort_id, cohort.cohort_id);
    assert!(
        CohortSnapshot::capture(&db)?
            .1
            .iter()
            .all(|run| run.metadata["condition"] == "source-update")
    );
    assert!(fs::read_to_string(paths.samplesheet_path())?.contains("edited"));
    publication.verify()?;
    db.metadata_publication()?.unwrap().verify()?;
    Ok(())
}

#[test]
fn project_resolution_persists_narrow_and_empty_membership_without_losing_runs() -> Result<()> {
    let (_root, paths, config, db, resolver) = study_fixture(ProjectConfig::default())?;
    let fixture = include_str!("../../../../fixtures/ena_srp114962.json");
    let fetch = |_: &InputRecord| EnaResolver::parse_report_rows(fixture, db.project_id());
    let first = resolver.resolve_project_owned(
        &db,
        &paths,
        &config,
        &Fence::never(),
        fetch,
        |_: &str| Ok(None),
    )?;
    assert_eq!(first.runs.len(), 2);
    let excluded = first.runs[0].sample_accession.as_deref().unwrap();
    db.add_input(excluded, InputType::SampleExclude)?;
    assert_eq!(
        condition(&db.list_active_runs_for_progress().unwrap_err()),
        Some(Condition::InputChanged)
    );
    let second = resolver.resolve_project_owned(
        &db,
        &paths,
        &config,
        &Fence::never(),
        fetch,
        |_: &str| Ok(None),
    )?;
    assert_eq!(second.runs.len(), 1);
    assert_eq!(db.list_runs()?.len(), 2);
    assert_eq!(
        db.list_active_runs_for_progress()?[0].run_accession,
        second.runs[0].run_accession
    );
    db.add_input(
        second.runs[0].sample_accession.as_deref().unwrap(),
        InputType::SampleExclude,
    )?;
    let empty = resolver.resolve_project_owned(
        &db,
        &paths,
        &config,
        &Fence::never(),
        fetch,
        |_: &str| Ok(None),
    )?;
    assert!(empty.runs.is_empty());
    assert!(db.list_active_runs_for_progress()?.is_empty());
    assert_eq!(db.list_runs()?.len(), 2);
    let mut sheet = ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(paths.samplesheet_path())?;
    assert_eq!(sheet.records().count(), 0);
    Ok(())
}

#[test]
fn changed_selectors_during_fetch_prevent_resolution_publication() -> Result<()> {
    let (_root, paths, config, db, resolver) = study_fixture(ProjectConfig::default())?;
    let result = resolver.resolve_project_owned(
        &db,
        &paths,
        &config,
        &Fence::never(),
        |_: &InputRecord| {
            db.add_input("condition=control", InputType::FilterInclude)?;
            EnaResolver::parse_report_rows(
                include_str!("../../../../fixtures/ena_srp114962.json"),
                db.project_id(),
            )
        },
        |_: &str| Ok(None),
    );
    assert_eq!(
        condition(&result.unwrap_err()),
        Some(Condition::InputChanged)
    );
    assert!(db.active_cohort()?.is_none());
    assert!(db.list_runs()?.is_empty());
    Ok(())
}

#[test]
fn resolver_lease_excludes_live_analysis_and_records_preflight_failure() -> Result<()> {
    use rnaa_storage::jobs::{JobLease, JobOutcome};
    let temp = tempfile::tempdir()?;
    let mut config = ProjectConfig::default();
    config.resources.wait_seconds = 1;
    let db = Database::create(temp.path(), &config)?;
    let paths = ProjectPaths::new(temp.path());
    let resolver = EnaResolver::new(config.resolver.fields.clone())?;
    let mut lease =
        JobLease::try_acquire(&db, rnaa_storage::jobs::JobStage::Normalize, None, &[])?.unwrap();
    let blocked = resolver.resolve_project(&db, &paths, &config).unwrap_err();
    assert_eq!(condition(&blocked), Some(Condition::ResourceRefused));
    lease.finish(JobOutcome::Succeeded, None)?;
    drop(lease);
    let preflight = resolver.resolve_project(&db, &paths, &config).unwrap_err();
    assert_eq!(condition(&preflight), Some(Condition::InvalidInput));
    db.add_input("condition=", InputType::FilterInclude)?;
    let no_accessions = resolver.resolve_project(&db, &paths, &config).unwrap_err();
    assert_eq!(condition(&no_accessions), Some(Condition::InvalidInput));
    db.add_input("SRP114962", InputType::Study)?;
    let invalid_filter = resolver.resolve_project(&db, &paths, &config).unwrap_err();
    assert_eq!(condition(&invalid_filter), Some(Condition::InvalidInput));
    assert_eq!(
        db.list_job_attempts(10)?
            .iter()
            .filter(|attempt| attempt.stage.as_str() == "resolve" && attempt.state == "FAILED")
            .count(),
        3
    );
    assert!(db.active_cohort()?.is_none());
    Ok(())
}

#[test]
fn metadata_requests_negotiate_and_decode_gzip() -> Result<()> {
    use crate::test_http::{accept, respond, serve};
    use flate2::{Compression, write::GzEncoder};
    use std::io::Write;

    let fixture = include_str!("../../../../fixtures/ena_srp114962.json");
    let mut encoder = GzEncoder::new(Vec::new(), Compression::fast());
    encoder.write_all(fixture.as_bytes())?;
    let compressed = encoder.finish()?;
    let (url, server) = serve("/filereport", move |listener| {
        let (mut stream, request) = accept(&listener, 5);
        assert!(request.lines().any(|line| line == "accept-encoding: gzip"));
        let headers = format!(
            "Content-Encoding: gzip\r\nContent-Length: {}\r\n",
            compressed.len()
        );
        respond(&mut stream, "200 OK", &headers);
        stream.write_all(&compressed).unwrap();
    })?;
    let response = crate::metadata_http_client()?.get(url).send();
    server.join().unwrap();
    assert_eq!(response?.error_for_status()?.text()?, fixture);
    Ok(())
}

#[test]
fn parses_ena_json_fixture() {
    let fixture = include_str!("../../../../fixtures/ena_srp114962.json");
    let runs = EnaResolver::parse_report_rows(fixture, "project-1").unwrap();
    assert_eq!(runs.len(), 2);
    assert_eq!(runs[0].study_accession, "SRP114962");
    assert_eq!(
        runs[0].source_study_accession.as_deref(),
        Some("PRJNA396019")
    );
    assert!(
        runs[0]
            .remote_files
            .iter()
            .any(|file| file.kind == RemoteFileKind::FastqR1 || file.kind == RemoteFileKind::Fastq)
    );
}

#[test]
fn empty_ena_file_fields_preserve_each_reads_checksum_and_size() -> Result<()> {
    let parsed = EnaResolver::parse_report_rows(
        r#"[{
            "run_accession": "RUN1",
            "study_accession": "SRP1",
            "library_layout": "PAIRED",
            "fastq_ftp": "example.test/run_1.fastq.gz;;example.test/run_2.fastq.gz",
            "fastq_md5": ";00000000000000000000000000000000;11111111111111111111111111111111",
            "fastq_bytes": ";999;17"
        }]"#,
        "project-1",
    )?;
    let [first, second] = parsed[0].remote_files.as_slice() else {
        bail!("expected two FASTQ entries");
    };
    assert_eq!(first.kind, RemoteFileKind::FastqR1);
    assert_eq!((first.md5.as_deref(), first.bytes), (None, None));
    assert_eq!(second.kind, RemoteFileKind::FastqR2);
    assert_eq!(
        second.md5.as_deref(),
        Some("11111111111111111111111111111111")
    );
    assert_eq!(second.bytes, Some(17));
    Ok(())
}

#[test]
fn mates_are_recognised_in_accessions_that_contain_a_mate_label() {
    use RemoteFileKind::{Fastq, FastqR1, FastqR2};
    for (name, expected) in [
        ("SRR15179029_1.fastq.gz", FastqR1),
        ("SRR15179029_2.fastq.gz", FastqR2),
        ("SRR15179029.fastq.gz", Fastq),
        ("ERR2179029_1.fastq.gz", FastqR1),
        ("DRR1000001_2.fastq.gz", FastqR2),
        ("SRR15179029_R2.fastq.gz", FastqR2),
        ("sampleR1.fastq.gz", FastqR1),
        ("sample_S1_L002_R1_001.fastq.gz", FastqR1),
        ("sample_1.R2.fastq.gz", FastqR2),
    ] {
        let kind = rows::remote_file_kind(name, LibraryLayout::Paired, false);
        assert_eq!(kind, expected, "{name}");
    }
}

#[test]
fn runs_read_from_their_archive_keep_it_until_other_files_are_listed() -> Result<()> {
    let listed = |second: &str| {
        EnaResolver::parse_report_rows(
            &format!(
                r#"[{{"run_accession": "SRR15179029", "study_accession": "SRP1",
                "library_layout": "PAIRED",
                "fastq_ftp": "example.test/SRR15179029_1.fastq.gz;example.test/{second}"}}]"#
            ),
            "project-1",
        )
    };
    let current = listed("SRR15179029_2.fastq.gz")?;
    let mut stored = current[0].clone();
    stored.remote_files[1].kind = RemoteFileKind::FastqR1;
    let mut archive = stored.remote_files[0].clone();
    archive.kind = RemoteFileKind::Sra;
    archive.url = "https://example.test/SRR15179029".into();
    stored.remote_files.push(archive);

    let mut kept = current.clone();
    sra::keep_downloaded(&mut kept, |_| Ok(Some(stored.clone())))?;
    assert_eq!(kept[0].remote_files, stored.remote_files);
    let mut fresh = current.clone();
    sra::keep_downloaded(&mut fresh, |_: &str| Ok(None))?;
    assert_eq!(fresh[0].remote_files, current[0].remote_files);
    let mut changed = listed("other_2.fastq.gz")?;
    let expected = changed[0].remote_files.clone();
    sra::keep_downloaded(&mut changed, |_| Ok(Some(stored.clone())))?;
    assert_eq!(changed[0].remote_files, expected);
    Ok(())
}

#[test]
fn merges_metadata_prefer_local() {
    let mut remote = BTreeMap::from([
        ("condition".to_string(), "remote".to_string()),
        ("center".to_string(), "ebi".to_string()),
    ]);
    let incoming = BTreeMap::from([
        ("condition".to_string(), "local".to_string()),
        ("batch".to_string(), "b1".to_string()),
    ]);
    merge_metadata(&mut remote, &incoming, MetadataMergeStrategy::PreferLocal);
    assert_eq!(remote.get("condition").unwrap(), "local");
    assert_eq!(remote.get("batch").unwrap(), "b1");
}

#[test]
fn merges_metadata_union_with_prefix() {
    let mut remote = BTreeMap::from([("condition".to_string(), "remote".to_string())]);
    let incoming = BTreeMap::from([("condition".to_string(), "local".to_string())]);
    merge_metadata(
        &mut remote,
        &incoming,
        MetadataMergeStrategy::UnionWithPrefix,
    );
    assert_eq!(remote.get("remote_condition").unwrap(), "remote");
    assert_eq!(remote.get("local_condition").unwrap(), "local");
}

#[test]
fn filters_runs_by_sample_selectors() {
    let fixture = include_str!("../../../../fixtures/ena_srp114962.json");
    let runs = EnaResolver::parse_report_rows(fixture, "project-1").unwrap();
    let selected = BTreeSet::from([String::from("SAMN09909193")]);
    let empty = BTreeSet::new();
    for (include, exclude, sample) in [
        (&selected, &empty, "SAMN09909193"),
        (&empty, &selected, "SAMN09909196"),
    ] {
        let result =
            filter_runs_by_selectors(runs.clone(), include, exclude, &[], &[], &Fence::never())
                .unwrap();
        assert_eq!(result.len(), 1, "{sample}");
        assert_eq!(result[0].sample_accession.as_deref(), Some(sample));
    }
}

#[test]
fn splits_selector_inputs_from_query_inputs() {
    let inputs = [
        ("SRP1", InputType::Study),
        ("samn1", InputType::SampleInclude),
        ("samn2", InputType::SampleExclude),
        ("instrument_platform=illumina", InputType::FilterInclude),
        ("sample_accession!=SAMN0", InputType::FilterExclude),
    ]
    .map(|(id, kind)| InputRecord {
        project_id: "p".into(),
        input_id: id.into(),
        input_type: kind,
        added_at: "now".into(),
    });
    let selectors = split_inputs(&inputs);
    assert_eq!(selectors.query_inputs.len(), 1);
    assert_eq!(selectors.query_inputs[0].input_id, "SRP1");
    assert!(selectors.include_samples.contains("SAMN1"));
    assert!(selectors.exclude_samples.contains("SAMN2"));
    assert_eq!(
        selectors.include_filters_raw,
        vec!["instrument_platform=illumina"]
    );
    assert_eq!(
        selectors.exclude_filters_raw,
        vec!["sample_accession!=SAMN0"]
    );
}

#[test]
fn parses_and_applies_where_predicates() {
    let fixture = include_str!("../../../../fixtures/ena_srp114962.json");
    let runs = EnaResolver::parse_report_rows(fixture, "project-1").unwrap();
    let include_filters =
        parse_filter_predicates(&[String::from("sample_accession=SAMN09909193")]).unwrap();
    let exclude_filters = Vec::new();
    let selected = filter_runs_by_selectors(
        runs.clone(),
        &BTreeSet::new(),
        &BTreeSet::new(),
        &include_filters,
        &exclude_filters,
        &Fence::never(),
    )
    .unwrap();
    assert_eq!(selected.len(), 1);
    assert_eq!(selected[0].run_accession, "SRR7750979");

    let include_filters = Vec::new();
    let exclude_filters =
        parse_filter_predicates(&[String::from("sample_accession=SAMN09909193")]).unwrap();
    let selected = filter_runs_by_selectors(
        runs,
        &BTreeSet::new(),
        &BTreeSet::new(),
        &include_filters,
        &exclude_filters,
        &Fence::never(),
    )
    .unwrap();
    assert_eq!(selected.len(), 1);
    assert_eq!(selected[0].run_accession, "SRR7750980");
}

#[test]
fn a_metadata_table_can_correct_the_library_layout() -> Result<()> {
    let root = tempfile::tempdir()?;
    let table = root.path().join("layouts.tsv");
    fs::write(
        &table,
        "run_accession\tlibrary_layout\tcondition\nRUN1\tsingle\tA\n",
    )?;
    let record = MetadataOverrideRecord {
        id: 1,
        project_id: "project-1".into(),
        source_path: table.display().to_string(),
        stored_path: table.display().to_string(),
        merge_strategy: MetadataMergeStrategy::PreferLocal,
        added_at: "now".into(),
    };
    let overrides = load_override_tables(&[record], &Fence::never())?;
    // ENA lists one FASTQ for a run that it declares as paired.
    let mut runs = EnaResolver::parse_report_rows(
        r#"[{"run_accession":"RUN1","study_accession":"SRP1","library_layout":"PAIRED",
             "fastq_ftp":"example.test/RUN1.fastq.gz"},
            {"run_accession":"RUN2","study_accession":"SRP1","library_layout":"PAIRED",
             "fastq_ftp":"example.test/RUN2_1.fastq.gz;example.test/RUN2_2.fastq.gz"}]"#,
        "project-1",
    )?;
    use rnaa_storage::config::DownloadPreference;
    assert!(!crate::download::fastq_recovery_available(
        &runs[0],
        DownloadPreference::Fastq
    ));
    for run in &mut runs {
        apply_overrides(run, &overrides, &Fence::never())?;
    }
    assert_eq!(runs[0].library_layout, LibraryLayout::Single);
    assert!(crate::download::fastq_recovery_available(
        &runs[0],
        DownloadPreference::Fastq
    ));
    assert_eq!(runs[0].metadata.get("condition").unwrap(), "A");
    assert!(!runs[0].metadata.contains_key("library_layout"));
    assert_eq!(runs[1].library_layout, LibraryLayout::Paired);

    fs::write(&table, "run_accession\tlibrary_layout\nRUN1\tmixed\n")?;
    let record = MetadataOverrideRecord {
        id: 1,
        project_id: "project-1".into(),
        source_path: table.display().to_string(),
        stored_path: table.display().to_string(),
        merge_strategy: MetadataMergeStrategy::PreferLocal,
        added_at: "now".into(),
    };
    let invalid = load_override_tables(&[record], &Fence::never())?;
    assert!(apply_overrides(&mut runs[0], &invalid, &Fence::never()).is_err());
    Ok(())
}

fn resolved_with(
    filters: &[(&str, InputType)],
    names: &str,
) -> Result<(EnaResolver, ResolvedProject)> {
    let (_root, paths, config, db, resolver) = study_fixture(ProjectConfig::default())?;
    for (filter, kind) in filters {
        db.add_input(filter, *kind)?;
    }
    let fence = Fence::never();
    let resolver = resolver.with_filter_fields(&db, &fence, || Ok(names.into()))?;
    let mut rows: Vec<Map<String, Value>> =
        serde_json::from_str(include_str!("../../../../fixtures/ena_srp114962.json"))?;
    for row in &mut rows {
        for field in &resolver.fields {
            row.entry(field.clone()).or_insert_with(|| "RNA-Seq".into());
        }
    }
    let body = serde_json::to_string(&rows)?;
    let fetch = |_: &InputRecord| EnaResolver::parse_report_rows(&body, db.project_id());
    let project =
        resolver.resolve_project_owned(&db, &paths, &config, &fence, fetch, |_: &str| Ok(None))?;
    Ok((resolver, project))
}

#[test]
fn a_filter_gets_the_ena_field_that_it_names() -> Result<()> {
    let names = r#"[{"columnId":"library_strategy","type":"text"},{"columnId":"age"}]"#;
    let filter = [("library_strategy=rna-seq", InputType::FilterInclude)];
    let (resolver, project) = resolved_with(&filter, names)?;
    assert_eq!(project.runs.len(), 2);
    assert!(resolver.fields.contains(&"library_strategy".into()));
    assert!(!resolver.fields.contains(&"age".into()));
    // Without such a filter ENA is not asked which fields it has.
    let known = [("library_layout=PAIRED", InputType::FilterExclude)];
    let _ = resolved_with(&known, "not JSON");
    let (_, project) = resolved_with(&[("tissue=x", InputType::SampleExclude)], "not JSON")?;
    assert_eq!(project.runs.len(), 2);
    Ok(())
}

#[test]
fn a_filter_without_effect_is_not_taken_for_one_that_worked() -> Result<()> {
    let names = r#"[{"columnId":"library_strategy"}]"#;
    for kind in [InputType::FilterInclude, InputType::FilterExclude] {
        let error = resolved_with(&[("library_strateg=OTHER", kind)], names).unwrap_err();
        assert_eq!(condition(&error), Some(Condition::InvalidInput));
        assert!(error.to_string().contains("no field"), "{error}");
    }
    let wanted = [("library_strategy=OTHER", InputType::FilterInclude)];
    let error = resolved_with(&wanted, names).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InvalidInput));
    let text = error.to_string();
    assert!(
        text.contains(r#"matches none of 2 runs; they have "RNA-Seq" (2)"#),
        "{text}"
    );
    // Leaving out nothing is allowed.
    let unwanted = [("library_strategy=OTHER", InputType::FilterExclude)];
    assert_eq!(resolved_with(&unwanted, names)?.1.runs.len(), 2);
    let sample = [("SAMN1", InputType::SampleInclude)];
    assert!(resolved_with(&sample, names).is_err());
    Ok(())
}

#[test]
fn filters_find_columns_in_any_case() -> Result<()> {
    let mut runs = EnaResolver::parse_report_rows(
        include_str!("../../../../fixtures/ena_srp114962.json"),
        "project-1",
    )?;
    runs[0]
        .metadata
        .insert("Condition".into(), "Control".into());
    let filter = parse_filter_predicates(&["Condition=control".into()])?;
    let none = BTreeSet::new();
    let kept = filter_runs_by_selectors(runs, &none, &none, &filter, &[], &Fence::never())?;
    assert_eq!(kept.len(), 1);
    Ok(())
}

#[test]
fn metadata_tables_are_checked_before_a_project_takes_them() -> Result<()> {
    let root = tempfile::tempdir()?;
    let table = root.path().join("table.tsv");
    let check = |text: &str| {
        fs::write(&table, text)?;
        check_metadata_table(&table)
    };
    check("run_accession\tcondition\nRUN1\tA\n")?;
    check("sample_accession,library_layout\nSAMN1,single\n")?;
    for (text, expected) in [
        ("run\tcondition\nRUN1\tA\n", "rename it to run_accession"),
        ("name\tcondition\nRUN1\tA\n", "needs a column run_accession"),
        ("run_accession\tcondition\n", "has no rows"),
        ("run_accession\ta\ta\nRUN1\t1\t2\n", "twice"),
        (
            "run_accession\tlibrary_layout\nRUN1\tBOTH\n",
            "must be SINGLE",
        ),
        ("run_accession\tcondition\nRUN1\n", "record 1"),
    ] {
        let error = format!("{:#}", check(text).unwrap_err());
        assert!(error.contains(expected), "{error}");
    }
    Ok(())
}
