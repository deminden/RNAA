use super::*;
use rnaa_storage::{ArtifactRecord, LibraryLayout, ManifestArtifact};

#[test]
fn a_mate_that_is_only_a_barcode_is_named() -> Result<()> {
    let report = |first: u32, second: u32, too_short: u32| -> Result<Option<String>> {
        let file = tempfile::NamedTempFile::new()?;
        let report = serde_json::json!({
            "summary": {"before_filtering": {"total_reads": 1000,
                "read1_mean_length": first, "read2_mean_length": second}},
            "filtering_result": {"too_short_reads": too_short},
        });
        std::fs::write(file.path(), report.to_string())?;
        Ok(short_mate_hint(file.path()))
    };
    let hint = report(68, 8, 976)?.context("no hint")?;
    assert!(hint.contains("mate 1 has 68") && hint.contains("mate 2 has 8"));
    assert!(hint.contains("the file of mate 1 alone"));
    assert!(report(26, 98, 900)?.is_some_and(|hint| hint.contains("mate 2 alone")));
    assert!(report(76, 76, 976)?.is_none());
    assert!(report(68, 8, 100)?.is_none());
    assert!(short_mate_hint(Path::new("/nonexistent")).is_none());
    Ok(())
}

#[test]
fn frozen_admission_detects_new_members_evidence_and_policy_changes_and_busy_runs() -> Result<()> {
    let root = tempfile::tempdir()?;
    let mut config = ProjectConfig::default();
    config.quant.preprocess = true;
    let db = Database::create(root.path(), &config)?;
    config.save(&root.path().join("rnaa.toml"))?;
    let run = RunRecord::new(
        db.project_id(),
        "synthetic",
        "RUN1",
        LibraryLayout::Single,
        RunState::QuantDone,
    );
    db.upsert_run(&run)?;
    let raw = root.path().join("raw.fastq");
    std::fs::write(&raw, "@R1\nACGT\n+\nIIII\n")?;
    let kind = ArtifactKind::FastqSingle;
    let witness = ManifestArtifact::snapshot(kind.as_str(), &raw)?;
    db.record_artifact(&ArtifactRecord::local(
        db.project_id(),
        Some("RUN1"),
        kind,
        witness,
    ))?;
    let original = r#"{"mode":"single","passed_reads":8,"failed_reads":2}"#;
    let report = crate::test_support::qc::publish_report(&db, "RUN1", &raw, original)?;
    let run = db
        .get_run_for_ingest("RUN1")?
        .context("missing fixture run")?;
    assert!(Snapshot::observe(&db, &config, &Fence::never()).is_err());
    assert!(db.eligibility("RUN1")?.is_none());
    let accept_counts = |_: &Database, _: &str, _: &Fence<'_>| Ok(true);
    let (frozen, admitted) = Snapshot::admit(&db, &config, ["RUN1"], accept_counts)?;
    assert_eq!(admitted.as_slice(), std::slice::from_ref(&run));
    assert_eq!(
        Snapshot::observe(&db, &config, &Fence::never())?.digest()?,
        frozen.digest()?
    );
    frozen.verify_current(&db, &config, &Fence::never())?;
    let counts = ProjectPaths::new(root.path()).quant_run_dir("RUN1");
    let (abundance, _) = rnaa_stages::abundance::run_paths(&counts);
    std::fs::create_dir_all(abundance.parent().unwrap())?;
    std::fs::write(&abundance, "replacement counts")?;
    let error = frozen
        .verify_current(&db, &config, &Fence::never())
        .unwrap_err();
    assert_eq!(
        rnaa_storage::error::condition(&error),
        Some(Condition::InputChanged),
        "a new count result must not publish an analysis of the previous counts"
    );
    std::fs::remove_file(abundance)?;
    db.set_project_stage_state("deseq2", rnaa_storage::ProjectStageState::Running, None)?;
    frozen.verify_current(&db, &config, &Fence::never())?;
    db.set_project_stage_state("deseq2", rnaa_storage::ProjectStageState::Done, None)?;
    std::fs::remove_file(&report)?;
    std::fs::write(&report, "corrupt")?;
    assert!(
        frozen
            .verify_current(&db, &config, &Fence::never())
            .is_err()
    );
    let prior = serde_json::to_value(db.eligibility("RUN1")?)?;
    assert!(Snapshot::observe(&db, &config, &Fence::never()).is_err());
    assert_eq!(serde_json::to_value(db.eligibility("RUN1")?)?, prior);
    std::fs::write(&report, original)?;
    frozen.verify_current(&db, &config, &Fence::never())?;
    config.quant.qc_gate.min_pass_rate = Some(0.95);
    config.save(&root.path().join("rnaa.toml"))?;
    assert!(
        frozen
            .verify_current(&db, &config, &Fence::never())
            .is_err()
    );
    config.quant.qc_gate.min_pass_rate = Some(0.6);
    config.save(&root.path().join("rnaa.toml"))?;
    frozen.verify_current(&db, &config, &Fence::never())?;
    let mut lease = rnaa_storage::jobs::JobLease::try_acquire(
        &db,
        rnaa_storage::jobs::JobStage::Retention,
        Some("RUN1"),
        &[RunState::QuantDone],
    )?
    .unwrap();
    assert!(Snapshot::admit(&db, &config, ["RUN1"], accept_counts).is_err());
    assert!(Snapshot::observe(&db, &config, &Fence::never()).is_err());
    lease.finish(rnaa_storage::jobs::JobOutcome::Succeeded, None)?;
    drop(lease);
    let mut added = run;
    added.run_accession = "RUN2".into();
    db.upsert_run(&added)?;
    assert!(
        frozen
            .verify_current(&db, &config, &Fence::never())
            .is_err()
    );
    config.quant.qc_gate.min_pass_rate = Some(0.0);
    db.set_project_config(&config)?;
    Snapshot::admit(&db, &config, ["RUN1"], accept_counts)?;
    config.quant.qc_gate.min_pass_rate = Some(-0.0);
    let error = Snapshot::observe(&db, &config, &Fence::never())
        .err()
        .context("distinct QC fingerprints must invalidate observation")?;
    assert_eq!(
        rnaa_storage::error::condition(&error),
        Some(Condition::InputChanged)
    );
    Ok(())
}
