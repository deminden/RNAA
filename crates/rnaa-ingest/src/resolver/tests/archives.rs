//! Archive discovery and cohort publication fences.
use super::*;

#[test]
fn ena_archive_columns_merge_same_source_without_changing_fastq_multiplicity() -> Result<()> {
    let row = json!({"run_accession":"SRR1","study_accession":"SRP1","library_layout":"SINGLE",
        "fastq_ftp":"reads.example/a.fastq.gz;reads.example/a.fastq.gz",
        "fastq_md5":"a;a","fastq_bytes":"10;10",
        "submitted_ftp":"archive.example/a.sra",
        "sra_ftp":"archive.example/a.sra","sra_md5":"d2c228a8b87c39dbc14a4a8840a23454","sra_bytes":"123"});
    let run = parse_row_map("project", serde_json::from_value(row.clone())?)?;
    assert_eq!(
        run.remote_files.len(),
        3,
        "keep both declared FASTQ lanes and one archive"
    );
    let archive = run
        .remote_files
        .iter()
        .find(|f| f.kind == RemoteFileKind::Sra)
        .unwrap();
    assert_eq!(archive.bytes, Some(123));
    assert_eq!(
        archive.md5.as_deref(),
        Some("d2c228a8b87c39dbc14a4a8840a23454")
    );
    assert!(!run.metadata.contains_key("ena_sra_ftp"));
    let mut changed = row;
    changed["submitted_md5"] = json!("00000000000000000000000000000000");
    assert!(parse_row_map("project", serde_json::from_value(changed)?).is_err());
    Ok(())
}

#[test]
fn archive_lookup_runs_after_filtering_and_failures_preserve_the_published_cohort() -> Result<()> {
    use std::cell::Cell;
    let mut config = ProjectConfig::default();
    config.download.prefer = rnaa_storage::config::DownloadPreference::Sra;
    let (_root, paths, config, db, resolver) = study_fixture(config)?;
    let fetched = || {
        EnaResolver::parse_report_rows(
            include_str!("../../../../../fixtures/ena_srp114962.json"),
            db.project_id(),
        )
    };
    let excluded = fetched()?[0].sample_accession.clone().unwrap();
    db.add_input(&excluded, InputType::SampleExclude)?;
    let calls = Cell::new(0);
    resolver.resolve_project_owned(
        &db,
        &paths,
        &config,
        &Fence::never(),
        |_| fetched(),
        |run: &str| {
            calls.set(calls.get() + 1);
            Ok(Some(RemoteFile {
                url: format!("https://archive.example/{run}"),
                md5: Some("d2c228a8b87c39dbc14a4a8840a23454".into()),
                bytes: Some(123),
                kind: RemoteFileKind::Sra,
                basename: format!("{run}.sra"),
                layout_change: None,
            }))
        },
    )?;
    assert_eq!(
        calls.get(),
        1,
        "excluded runs must not cause archive requests"
    );
    let selected = db.list_active_runs_for_progress()?;
    assert_eq!(selected.len(), 1);
    assert!(crate::download::sra_selected(
        &selected[0],
        config.download.prefer
    ));
    for changed_selectors in [false, true] {
        let cohort = db.active_cohort()?.unwrap();
        let publication = db.metadata_publication()?.unwrap();
        let result = resolver.resolve_project_owned(
            &db,
            &paths,
            &config,
            &Fence::never(),
            |_| fetched(),
            |_: &str| {
                if changed_selectors {
                    db.add_input("condition=changed", InputType::FilterInclude)?;
                    Ok(None)
                } else {
                    Err(std::io::Error::from(std::io::ErrorKind::ConnectionRefused).into())
                }
            },
        );
        if !changed_selectors {
            // The archive that the project knows stays selected.
            let resolved = result?;
            assert!(resolved.failed_lookups.is_empty());
            assert_eq!(resolved.runs[0].remote_files, selected[0].remote_files);
            continue;
        }
        assert_eq!(
            condition(&result.unwrap_err()),
            Some(Condition::InputChanged)
        );
        assert_eq!(db.active_cohort()?.unwrap().cohort_id, cohort.cohort_id);
        assert_eq!(
            db.metadata_publication()?.unwrap().publication_id,
            publication.publication_id
        );
        publication.verify()?;
    }
    Ok(())
}

#[test]
fn one_accession_that_cannot_be_used_leaves_the_others() -> Result<()> {
    let (_root, paths, config, db, resolver) = study_fixture(ProjectConfig::default())?;
    let fetched = |input: &InputRecord| match input.input_id.as_str() {
        "SRP114962" => EnaResolver::parse_report_rows(
            include_str!("../../../../../fixtures/ena_srp114962.json"),
            db.project_id(),
        ),
        "SRR1" => Err(Condition::InvalidInput.with_message("no public run")),
        "SRR2" => Err(std::io::Error::from(std::io::ErrorKind::ConnectionRefused).into()),
        _ => Err(Condition::ResourceRefused.with_message("no memory")),
    };
    let resolve = || {
        resolver.resolve_project_owned(&db, &paths, &config, &Fence::never(), fetched, |_: &str| {
            Ok(None)
        })
    };
    db.add_input("SRR1", InputType::Run)?;
    db.add_input("SRR2", InputType::Run)?;
    let resolved = resolve()?;
    assert_eq!(resolved.runs.len(), 2);
    let classes: Vec<_> = resolved
        .unresolved
        .iter()
        .map(|input| (input.accession.as_str(), input.failure.class))
        .collect();
    let expected = [
        ("SRR1", FailureClass::PermanentData),
        ("SRR2", FailureClass::Temporary),
    ];
    assert_eq!(classes, expected);
    assert_eq!(db.unresolved_inputs()?, resolved.unresolved);

    // What stops the lookup of all runs is still an error.
    db.add_input("SRR3", InputType::Run)?;
    assert!(resolve().is_err());
    db.remove_input("SRR3", InputType::Run)?;

    // Runs of the project never leave it because a lookup failed.
    db.remove_input("SRP114962", InputType::Study)?;
    let known = resolved.runs[0].run_accession.clone();
    db.add_input(&known, InputType::Run)?;
    db.add_input("SRP114962", InputType::Study)?;
    let failing = |input: &InputRecord| match input.input_id == known {
        true => Err(Condition::InvalidInput.with_message("no public run")),
        false => fetched(input),
    };
    let fence = Fence::never();
    let error = resolver
        .resolve_project_owned(&db, &paths, &config, &fence, failing, |_: &str| Ok(None))
        .unwrap_err();
    assert!(
        format!("{error:#}").contains("nothing was changed"),
        "{error:#}"
    );
    Ok(())
}
