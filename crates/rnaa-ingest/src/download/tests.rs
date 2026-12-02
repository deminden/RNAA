use super::*;

#[test]
fn receipt_reads_share_the_admitted_encoded_byte_budget() -> Result<()> {
    let root = tempfile::tempdir()?;
    let first = root.path().join("first.json");
    let second = root.path().join("second.json");
    let receipt = br#"{"http":null}"#;
    fs::write(&first, receipt)?;
    fs::write(&second, receipt)?;
    let mut remaining = receipt.len() as u64 * 2 - 1;
    let _: serde_json::Value = resources::read_json(&first, &mut remaining)?;
    let error = resources::read_json::<serde_json::Value>(&second, &mut remaining).unwrap_err();
    assert_eq!(
        rnaa_storage::error::condition(&error),
        Some(rnaa_storage::error::Condition::ResourceRefused)
    );
    Ok(())
}
use rnaa_storage::LibraryLayout;

#[test]
fn remote_selection_prefers_fastq() {
    let run = RunRecord {
        study_accession: "SRP1".into(),
        remote_files: vec![
            RemoteFile {
                url: "https://example.com/a_1.fastq.gz".to_string(),
                md5: None,
                bytes: None,
                kind: RemoteFileKind::FastqR1,
                basename: "a_1.fastq.gz".to_string(),
            },
            RemoteFile {
                url: "https://example.com/a_2.fastq.gz".to_string(),
                md5: None,
                bytes: None,
                kind: RemoteFileKind::FastqR2,
                basename: "a_2.fastq.gz".to_string(),
            },
            RemoteFile {
                url: "https://example.com/a.sra".to_string(),
                md5: None,
                bytes: None,
                kind: RemoteFileKind::Sra,
                basename: "a.sra".to_string(),
            },
        ],
        ..crate::test_support::run_record("p", "SRR1", LibraryLayout::Paired, RunState::Resolved)
    };
    let selected = select_remote_files(&run, DownloadPreference::Fastq);
    assert_eq!(selected.len(), 2);
    assert_eq!(selected[0].kind, RemoteFileKind::FastqR1);
    let expected = source_request_digest(&run, DownloadPreference::Fastq).unwrap();
    let recorded: StageRequest<serde_json::Value> = serde_json::from_value(json!({
        "schema_version": 1,
        "stage": "download",
        "algorithm_version": 2,
        "engines": {},
        "parameters": {"layout": run.library_layout, "preference": "fastq", "files": selected},
        "inputs": [],
        "dependencies": {},
    }))
    .unwrap();
    assert_eq!(recorded.digest().unwrap(), expected);
    let mut reordered = run.clone();
    reordered.remote_files.reverse();
    reordered.remote_files[0].bytes = Some(42);
    assert!(same_source_request(
        &run,
        &reordered,
        DownloadPreference::Fastq
    ));
    reordered.remote_files[1].bytes = Some(42);
    assert!(!same_source_request(
        &run,
        &reordered,
        DownloadPreference::Fastq
    ));
    for state in [
        RunState::Resolved,
        RunState::Downloading,
        RunState::Verified,
        RunState::QuantDone,
    ] {
        let mut observed = run.clone();
        observed.state = state;
        let files = select_remote_files(&observed, DownloadPreference::Fastq);
        assert_eq!(files.len(), 2);
        assert!(files.iter().all(|file| file.kind != RemoteFileKind::Sra));
        assert_eq!(
            source_request_digest(&observed, DownloadPreference::Fastq).unwrap(),
            expected
        );
        assert!(fastq_recovery_available(
            &observed,
            DownloadPreference::Fastq
        ));
        assert!(!fastq_recovery_available(
            &observed,
            DownloadPreference::Sra
        ));
    }
}
