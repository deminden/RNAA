//! Retirement authenticates the separate namespace without changing the old seal.
use super::*;
use catalog::{Association, FileIdentity, MAX_CATALOG};
use rusqlite::Connection;
use std::collections::BTreeMap;

#[derive(Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Snapshot {
    schema_version: u32,
    local: Vec<Association>,
    shared: Vec<sharing::Association>,
}
fn decode_snapshot(snapshot: Option<&str>) -> Result<Snapshot> {
    let Some(json) = snapshot else {
        return Ok(Snapshot {
            schema_version: 2,
            local: vec![],
            shared: vec![],
        });
    };
    if json.len() > MAX_CATALOG {
        bail!("representation retirement snapshot exceeds its envelope");
    }
    // Schema24 wrote the local vector directly. Preserve those exact historical
    // receipts while new snapshots bind both independent ownership catalogs.
    if json.trim_start().starts_with('[') {
        return Ok(Snapshot {
            schema_version: 2,
            local: serde_json::from_str(json)?,
            shared: vec![],
        });
    }
    let snapshot: Snapshot = serde_json::from_str(json)?;
    if snapshot.schema_version != 2 {
        bail!("unsupported representation retirement snapshot");
    }
    Ok(snapshot)
}

fn verify_snapshot_rows(
    conn: &Connection,
    database: &Path,
    project: &str,
    generation: &str,
    snapshot: Option<&str>,
) -> Result<Vec<Association>> {
    let current = catalog::generation_rows(conn, database, project, generation, MAX_CATALOG)?;
    let shared =
        sharing::catalog::generation_rows(conn, database, project, generation, MAX_CATALOG)?;
    let expected = decode_snapshot(snapshot)?;
    if current != expected.local
        || shared != expected.shared
        || current.iter().any(|a| a.state != "COMMITTED")
        || shared.iter().any(|a| a.state != "COMMITTED")
    {
        bail!("representation retirement snapshot differs from its original publication catalog");
    }
    Ok(current)
}
fn verify_tree(container: &Path, rows: &[Association], partial: bool) -> Result<()> {
    let root = container.join("representations");
    if rows.is_empty() {
        if root.symlink_metadata().is_ok() {
            bail!("unindexed representation namespace must be preserved");
        }
        return Ok(());
    }
    match root.symlink_metadata() {
        Ok(m) if m.is_dir() && !m.file_type().is_symlink() => {}
        Err(e) if partial && e.kind() == std::io::ErrorKind::NotFound => return Ok(()),
        _ => bail!("retired representation namespace is missing or substituted"),
    }
    let expected = rows
        .iter()
        .map(|r| (r.descriptor.operation_id.as_str(), r))
        .collect::<BTreeMap<_, _>>();
    let mut seen = std::collections::BTreeSet::new();
    for entry in fs::read_dir(&root)? {
        let entry = entry?;
        let name = entry.file_name();
        let name = name
            .to_str()
            .context("invalid representation operation directory")?;
        let row = *expected
            .get(name)
            .context("representation namespace has unindexed entries; preserve it")?;
        if Some(FileIdentity::capture(&entry.path(), true)?) != row.directory {
            bail!("retired representation directory identity changed");
        }
        seen.insert(name.to_string());
        let mut has_file = false;
        for file in fs::read_dir(entry.path())? {
            let file = file?;
            if file.file_name() != "values.h5" {
                bail!("retired representation contains an unexpected file");
            }
            let path = file.path();
            if Some(FileIdentity::capture(&path, false)?) != row.file {
                bail!("retired representation file identity changed");
            }
            let metadata = path.symlink_metadata()?;
            #[cfg(unix)]
            {
                use std::os::unix::fs::MetadataExt;
                if metadata.nlink() != 1 {
                    bail!("retired representation has unknown hardlinks");
                }
            }
            if !metadata.permissions().readonly() {
                bail!("retired representation permissions changed");
            }
            let witness = ManifestArtifact {
                path: path.display().to_string(),
                ..row.descriptor.conversion.derived.clone()
            };
            if !witness.matches_file()? {
                bail!("retired representation bytes changed");
            }
            has_file = true;
        }
        if !partial && !has_file {
            bail!("retired representation file disappeared");
        }
    }
    if !partial && seen.len() != rows.len() {
        bail!("retired representation operation disappeared");
    }
    Ok(())
}
pub(crate) fn observe(db: &Database, generation: &str, container: &Path) -> Result<Option<String>> {
    let rows = db.read(|conn| {
        catalog::generation_rows(conn, db.path(), db.project_id(), generation, MAX_CATALOG)
    })?;
    let shared = db.read(|conn| {
        sharing::catalog::generation_rows(conn, db.path(), db.project_id(), generation, MAX_CATALOG)
    })?;
    if rows.iter().any(|a| a.state != "COMMITTED") || shared.iter().any(|a| a.state != "COMMITTED")
    {
        bail!("pending representation publication protects its generation");
    }
    verify_tree(container, &rows, false)?;
    if rows.is_empty() && shared.is_empty() {
        Ok(None)
    } else {
        Ok(Some(crate::util::serialize_json_checked(
            &Snapshot {
                schema_version: 2,
                local: rows,
                shared,
            },
            Some(MAX_CATALOG as u64),
            &|| db.check_job(),
        )?))
    }
}
pub(crate) fn verify_retired(
    db: &Database,
    generation: &str,
    container: &Path,
    snapshot: Option<&str>,
    partial: bool,
) -> Result<()> {
    let rows = db.read(|conn| {
        verify_snapshot_rows(conn, db.path(), db.project_id(), generation, snapshot)
    })?;
    verify_tree(container, &rows, partial)
}

pub(crate) fn verify_snapshot(
    conn: &Connection,
    database: &Path,
    project: &str,
    generation: &str,
    snapshot: Option<&str>,
) -> Result<()> {
    verify_snapshot_rows(conn, database, project, generation, snapshot).map(|_| ())
}
