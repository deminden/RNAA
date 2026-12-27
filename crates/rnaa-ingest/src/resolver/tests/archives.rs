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
        |run| {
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
    let cohort = db.active_cohort()?.unwrap();
    let publication = db.metadata_publication()?.unwrap();
    let selected = db.list_active_runs_for_progress()?;
    assert_eq!(selected.len(), 1);
    assert!(crate::download::sra_selected(
        &selected[0],
        config.download.prefer
    ));
    for changed_selectors in [false, true] {
        let result = resolver.resolve_project_owned(
            &db,
            &paths,
            &config,
            &Fence::never(),
            |_| fetched(),
            |_| {
                if changed_selectors {
                    db.add_input("condition=changed", InputType::FilterInclude)?;
                    Ok(None)
                } else {
                    Err(std::io::Error::from(std::io::ErrorKind::ConnectionRefused).into())
                }
            },
        );
        let error = result.unwrap_err();
        if changed_selectors {
            assert_eq!(condition(&error), Some(Condition::InputChanged));
        } else {
            assert_eq!(
                error
                    .downcast_ref::<std::io::Error>()
                    .map(std::io::Error::kind),
                Some(std::io::ErrorKind::ConnectionRefused)
            );
        }
        assert_eq!(db.active_cohort()?.unwrap().cohort_id, cohort.cohort_id);
        assert_eq!(
            db.metadata_publication()?.unwrap().publication_id,
            publication.publication_id
        );
        publication.verify()?;
    }
    Ok(())
}
