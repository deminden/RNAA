//! Opening unsupported catalogs must not mutate their journal or user data.
use super::*;

#[test]
fn unsupported_catalogs_are_rejected_before_journal_changes() -> Result<()> {
    for mode in [
        "future",
        "foreign-application",
        "unidentified-zero",
        "unidentified-one",
    ] {
        let root = tempfile::tempdir()?;
        let path = root.path().join("catalog.sqlite3");
        if mode == "future" {
            let store = SharedStore::open(root.path())?;
            let connection = store.connection()?;
            connection.pragma_update(None, "journal_mode", "DELETE")?;
            connection.pragma_update(None, "user_version", 6)?;
        } else {
            let connection = Connection::open(&path)?;
            connection.execute_batch("CREATE TABLE private_data(value TEXT); INSERT INTO private_data VALUES ('preserve unrelated data');")?;
            if mode == "foreign-application" {
                connection.pragma_update(None, "application_id", 12345)?;
            }
            if mode == "unidentified-one" {
                connection.pragma_update(None, "user_version", 1)?;
            }
        }
        let before = fs::read(&path)?;
        assert!(SharedStore::open(root.path()).is_err(), "{mode}");
        assert_eq!(fs::read(&path)?, before, "{mode}");
        let connection =
            Connection::open_with_flags(&path, rusqlite::OpenFlags::SQLITE_OPEN_READ_ONLY)?;
        let journal: String = connection.pragma_query_value(None, "journal_mode", |r| r.get(0))?;
        assert_eq!(journal, "delete", "{mode}");
        assert!(!root.path().join("catalog.sqlite3-wal").exists(), "{mode}");
        if mode != "future" {
            assert_eq!(
                connection.query_row("SELECT value FROM private_data", [], |r| r
                    .get::<_, String>(0))?,
                "preserve unrelated data"
            );
        }
    }
    Ok(())
}

#[test]
fn old_catalog_upgrade_preserves_native_owners_and_brands_them_as_artifacts() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("catalog.sqlite3");
    {
        let connection = Connection::open(&path)?;
        connection.execute_batch(include_str!("schema.sql"))?;
        connection.execute("INSERT INTO blobs(sha256,bytes,state,legacy_hold,created_at) VALUES (?1,9,'LIVE',0,'before-upgrade')", ["a".repeat(64)])?;
        connection.execute("INSERT INTO owners(sha256,project_db,project_id,artifact_path,state,created_at,generation_id) VALUES (?1,'old-project.sqlite3','old-project','old-payload','COMMITTED','before-upgrade','old-generation')", ["a".repeat(64)])?;
    }
    let store = SharedStore::open(root.path())?;
    let connection = store.connection()?;
    let row: (String, Option<String>, String, String, String, String) = connection.query_row(
        "SELECT authority,authority_sha256,project_id,artifact_path,state,created_at FROM owners",
        [],
        |r| {
            Ok((
                r.get(0)?,
                r.get(1)?,
                r.get(2)?,
                r.get(3)?,
                r.get(4)?,
                r.get(5)?,
            ))
        },
    )?;
    assert_eq!(
        row,
        (
            "ARTIFACT".into(),
            None,
            "old-project".into(),
            "old-payload".into(),
            "COMMITTED".into(),
            "before-upgrade".into()
        )
    );
    let application: i64 = connection.pragma_query_value(None, "application_id", |r| r.get(0))?;
    assert_eq!(application, APPLICATION_ID);
    assert!(
        connection
            .execute("UPDATE owners SET authority='REPRESENTATION'", [])
            .is_err()
    );
    assert!(
        connection
            .execute("UPDATE owners SET authority_sha256=?1", ["a".repeat(64)])
            .is_err()
    );
    assert!(
        connection
            .execute(
                "UPDATE owners SET authority='REPRESENTATION',authority_sha256='short'",
                []
            )
            .is_err()
    );
    connection.execute(
        "UPDATE owners SET authority='REPRESENTATION',authority_sha256=?1",
        ["a".repeat(64)],
    )?;
    assert!(matches!(
        store.owners(&"a".repeat(64))?[0].authority,
        ownership::Authority::Representation(_)
    ));
    Ok(())
}
