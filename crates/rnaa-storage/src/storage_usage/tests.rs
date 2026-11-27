use super::*;
use crate::{
    generations::{Generation, OutputGroup, publish_counts_fixture},
    jobs::{JobLease, JobOutcome},
};

use crate::test_support::temp_project as setup;

#[test]
fn retired_converter_files_are_reported_as_unindexed() -> Result<()> {
    let (root, db) = setup()?;
    let namespace = root.path().join(".rnaa_codec_scratch");
    for name in ["live/unknown", "trash/unknown", "records"] {
        fs::create_dir_all(namespace.join(name))?;
    }
    let live = namespace.join("live/unknown/values.h5");
    let trash = namespace.join("trash/unknown/values.h5");
    let journal = namespace.join("records/unknown");
    fs::write(&live, b"live")?;
    fs::write(&trash, b"trash")?;
    fs::write(&journal, b"unverified journal")?;
    let report = db.storage_usage(None, true)?;
    assert!(report.complete);
    for (file, expected) in [
        (live, "live"),
        (trash, "trash"),
        (journal, "unverified journal"),
    ] {
        let entry = path(&report, &file);
        assert_eq!(entry.category, "legacy_or_unindexed");
        assert_eq!(entry.logical_bytes, expected.len() as u64);
        assert_eq!(fs::read_to_string(file)?, expected);
    }
    Ok(())
}
fn path<'a>(report: &'a StorageUsageReport, path: &Path) -> &'a PathUsage {
    let canonical = fs::canonicalize(path).unwrap();
    report
        .paths
        .as_ref()
        .unwrap()
        .iter()
        .find(|entry| entry.path == canonical)
        .unwrap()
}

#[test]
fn accounting_distinguishes_committed_unpublished_and_unindexed_payloads_without_cleanup()
-> Result<()> {
    let (root, db) = setup()?;
    let head = publish_counts_fixture(&db, "counts", &[])?;
    let file = head.payload_path.join("counts.tsv");
    let mut lease = JobLease::try_acquire(&db, crate::jobs::JobStage::Deseq2, None, &[])?.unwrap();
    let owned = lease.database();
    let generation = Generation::begin(&owned, OutputGroup::De)?;
    let unfinished = generation.head().payload_path.join("partial.tsv");
    fs::write(&unfinished, "partial")?;
    let active = db.storage_usage(None, true)?;
    assert!(active.active_attempts_observed);
    assert_eq!(
        path(&active, &unfinished).category,
        "unpublished_generation"
    );
    drop(generation);
    lease.finish(JobOutcome::Failed, None)?;
    drop(owned);
    drop(lease);
    let unknown = root.path().join(".rnaa_generations/unregistered/data");
    fs::create_dir_all(unknown.parent().unwrap())?;
    fs::write(&unknown, "unknown")?;
    let report = db.storage_usage(None, true)?;
    assert!(report.complete, "{:?}", report.errors);
    assert!(!report.active_attempts_observed);
    assert_eq!(path(&report, &file).category, "committed_generation");
    assert_eq!(path(&report, &unfinished).category, "abandoned_generation");
    assert_eq!(path(&report, &unknown).category, "unindexed_generation");
    assert_eq!(
        report.logical_bytes,
        report
            .categories
            .values()
            .map(|value| value.logical_bytes)
            .sum::<u64>()
    );
    assert_eq!(fs::read(unfinished)?, b"partial");
    assert_eq!(fs::read(unknown)?, b"unknown");
    Ok(())
}

#[test]
#[cfg(unix)]
fn hardlinks_are_counted_once_across_project_and_shared_roots_without_following_symlinks()
-> Result<()> {
    let (root, db) = setup()?;
    let shared = tempfile::tempdir()?;
    let file = root.path().join("data");
    fs::write(&file, vec![b'x'; 8192])?;
    let alias = shared.path().join("alias");
    fs::hard_link(&file, &alias)?;
    let external = tempfile::tempdir()?;
    let secret = external.path().join("outside");
    fs::write(&secret, vec![b'y'; 16384])?;
    let link = root.path().join("outside-link");
    std::os::unix::fs::symlink(external.path(), &link)?;
    let report = db.storage_usage(Some(shared.path()), true)?;
    assert!(report.complete, "{:?}", report.errors);
    assert_eq!(report.observed_hardlink_aliases, Some(1));
    assert_eq!(report.unobserved_hardlinks, Some(0));
    assert_eq!(
        path(&report, &file).allocated_bytes,
        path(&report, &alias).allocated_bytes
    );
    assert_eq!(report.symlinks, 1);
    assert!(
        !report
            .paths
            .as_ref()
            .unwrap()
            .iter()
            .any(|entry| entry.path == fs::canonicalize(&secret).unwrap())
    );
    let mut expected = BTreeMap::new();
    for entry in report.paths.as_ref().unwrap() {
        let metadata = entry.path.symlink_metadata()?;
        // The catalog's write-ahead log stays open across calls in a process and
        // can grow after the scan; use its observed size.
        let live_log = entry
            .path
            .to_str()
            .is_some_and(|path| path.ends_with("-wal") || path.ends_with("-shm"));
        expected
            .entry(file_key(&metadata, &entry.path))
            .or_insert(if live_log {
                entry.allocated_bytes.unwrap()
            } else {
                allocation(&metadata).unwrap()
            });
    }
    assert_eq!(report.inode_allocated_bytes, Some(expected.values().sum()));
    assert!(!shared.path().join("catalog.sqlite3").exists());
    Ok(())
}

#[test]
fn nested_shared_store_is_scanned_once_and_cataloged_blobs_are_classified() -> Result<()> {
    let (root, db) = setup()?;
    let shared = root.path().join("shared");
    let store = crate::shared_store::SharedStore::open(&shared)?;
    let source = root.path().join("source");
    fs::write(&source, "blob")?;
    let witness = crate::ManifestArtifact::snapshot("FIXTURE", &source)?;
    let publication = store.prepare(&db, &witness, &crate::Fence::never())?;
    let blob = PathBuf::from(&publication.record().storage_path);
    drop(publication);
    let report = db.storage_usage(Some(&shared), true)?;
    assert_eq!(report.roots, vec![fs::canonicalize(root.path())?]);
    assert_eq!(path(&report, &blob).category, "shared_blob");
    assert_eq!(
        report
            .paths
            .as_ref()
            .unwrap()
            .iter()
            .filter(|entry| entry.path == blob)
            .count(),
        1
    );
    assert!(!report.catalog_changed);
    assert_eq!(report.shared_catalog_changed, Some(false));
    use crate::error::Condition;
    let catalog = rusqlite::Connection::open(shared.join("catalog.sqlite3"))?;
    let current: i64 = catalog.pragma_query_value(None, "user_version", |row| row.get(0))?;
    for version in [current - 1, current + 1] {
        catalog.pragma_update(None, "user_version", version)?;
        let error = db
            .storage_usage(Some(&shared), true)
            .err()
            .expect("unsupported schema must be refused");
        assert_eq!(
            error.chain().find_map(Condition::from_cause),
            Some(Condition::InvalidInput),
        );
        assert_eq!(
            catalog.pragma_query_value(None, "user_version", |row| row.get::<_, i64>(0))?,
            version
        );
    }
    Ok(())
}

#[test]
fn pending_and_unindexed_shared_copy_bytes_are_counted_without_adopting_or_removing_them()
-> Result<()> {
    let (root, db) = setup()?;
    let shared = root.path().join("shared");
    let _store = crate::shared_store::SharedStore::open(&shared)?;
    let sha = "a".repeat(64);
    let catalog = rusqlite::Connection::open(shared.join("catalog.sqlite3"))?;
    catalog.execute("INSERT INTO blobs(sha256,bytes,state,legacy_hold,created_at) VALUES (?1,100,'LIVE',0,'test')",[&sha])?;
    catalog.execute(
        "INSERT INTO blob_copies(sha256,bytes,state) VALUES (?1,100,'PREPARED')",
        [&sha],
    )?;
    let prefix = shared.join(format!("blobs/sha256/aa/aa/.copy-{sha}/values.part"));
    let unknown = shared.join(".blob-staging/unindexed/values.part");
    for file in [&prefix, &unknown] {
        fs::create_dir_all(file.parent().unwrap())?;
        fs::write(file, b"incomplete bytes")?;
    }
    let report = db.storage_usage(Some(&shared), true)?;
    assert_eq!(path(&report, &prefix).category, "shared_blob_staging");
    assert_eq!(path(&report, &unknown).category, "unindexed_shared");
    assert_eq!(report.shared_catalog_changed, Some(false));
    assert_eq!(
        catalog.query_row("SELECT COUNT(*) FROM blob_copies", [], |r| r
            .get::<_, i64>(0))?,
        1
    );
    for file in [&prefix, &unknown] {
        assert_eq!(fs::read(file)?, b"incomplete bytes");
    }
    Ok(())
}
