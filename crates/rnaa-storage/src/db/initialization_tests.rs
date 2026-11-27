use super::*;
#[test]
fn failed_initialization_rolls_back_schema_and_format_markers() -> Result<()> {
    let conn = Connection::open_in_memory()?;
    conn.execute_batch("CREATE TABLE artifacts (project_id TEXT, run_accession TEXT, kind TEXT, path TEXT, blob_id TEXT)")?;
    let project = ProjectRecord {
        project_id: "project".into(),
        root_dir: ".".into(),
        created_at: now_rfc3339(),
        config_json: "{}".into(),
    };
    assert!(Database::initialize(&conn, &project).is_err());
    let count: i64 = conn.query_row(
        "SELECT count(*) FROM sqlite_schema WHERE name IN ('runs', 'projects', 'retained_inputs')",
        [],
        |row| row.get(0),
    )?;
    assert_eq!(count, 0);
    let markers: (i64, i64) = conn.query_row(
        "SELECT application_id, user_version FROM pragma_application_id(), pragma_user_version()",
        [],
        |row| Ok((row.get(0)?, row.get(1)?)),
    )?;
    assert_eq!(markers, (0, 0));
    Ok(())
}
