//! Opening unsupported catalogs must not mutate their journal or user data.
use super::*;

#[test]
fn unsupported_catalogs_are_rejected_before_journal_changes() -> Result<()> {
    use crate::error::Condition;
    for (version, application) in [
        (0, 0),
        (0, 12345),
        (1, 0),
        (2, 0),
        (3, 0),
        (4, 0),
        (SCHEMA_VERSION - 1, APPLICATION_ID),
        (SCHEMA_VERSION, 0),
        (SCHEMA_VERSION + 1, APPLICATION_ID),
    ] {
        let root = tempfile::tempdir()?;
        let path = root.path().join("catalog.sqlite3");
        {
            let connection = Connection::open(&path)?;
            connection.execute_batch(include_str!("schema.sql"))?;
            connection.execute_batch(&format!(
                "PRAGMA user_version={version}; PRAGMA application_id={application};"
            ))?;
            connection.execute_batch(
                "CREATE TABLE private_data(value TEXT);
                 INSERT INTO private_data VALUES ('preserve unrelated data');",
            )?;
        }
        let before = fs::read(&path)?;
        let error = SharedStore::open(root.path()).unwrap_err();
        assert_eq!(
            error.chain().find_map(Condition::from_cause),
            Some(Condition::InvalidInput),
        );
        assert_eq!(fs::read(&path)?, before);
        assert!(!root.path().join("catalog.sqlite3-wal").exists());
    }
    Ok(())
}

#[test]
fn current_catalog_reopens_with_native_owners() -> Result<()> {
    let root = tempfile::tempdir()?;
    let hash = "a".repeat(64);
    {
        let connection = SharedStore::open(root.path())?.connection()?;
        connection.execute("INSERT INTO blobs(sha256,bytes,state,legacy_hold,created_at) VALUES (?1,9,'LIVE',0,'initial')", [&hash])?;
        connection.execute("INSERT INTO owners(sha256,project_db,project_id,artifact_path,state,created_at,generation_id) VALUES (?1,'project.sqlite3','project','payload','COMMITTED','initial','generation')", [&hash])?;
    }
    let store = SharedStore::open(root.path())?;
    let owners = ownership::owners(&store.connection()?, &hash)?;
    assert_eq!(owners.len(), 1);
    let owner = &owners[0];
    assert_eq!(owner.project_db, "project.sqlite3");
    assert_eq!(owner.project_id, "project");
    assert_eq!(owner.artifact_path, "payload");
    assert_eq!(owner.state, "COMMITTED");
    assert_eq!(owner.generation_id.as_deref(), Some("generation"));
    Ok(())
}
