//! Validate catalog identity before indexed filtering can hide a damaged row.
use super::*;

impl RepresentationReadSession {
    pub(super) fn catalog_rows(
        &self,
        generation: &str,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Vec<catalog::Association>> {
        let db = &self.db;
        let limit = usize::try_from(self.plan.metadata.limits.max_json_bytes)?;
        db.read(|conn| {
            // A read-only snapshot binds global key validation to the subsequent
            // generation lookup. No project write transaction crosses this call.
            let transaction = conn.unchecked_transaction()?;
            let present = catalog::table_exists(&transaction)?;
            let required: bool = transaction.query_row(
                "SELECT EXISTS(SELECT 1 FROM schema_migrations WHERE version='0024_representations')",
                [], |row| row.get(0),
            )?;
            if present != required {
                bail!("representation catalog and migration authority differ");
            }
            let encoded = catalog::encoded_bytes(&transaction)?
                .checked_add(sharing::catalog::encoded_bytes(&transaction)?)
                .context("reader catalog byte count overflow")?;
            if encoded > self.plan.metadata.limits.max_json_bytes {
                bail!("representation catalog grew beyond its admitted metadata envelope");
            }
            if present {
                let mut query = transaction.prepare(
                    "SELECT project_id,operation_id FROM generation_representations ORDER BY operation_id",
                )?;
                let operations = query.query_map([], |row| {
                    Ok((catalog::cell(row,0,36)?,catalog::cell(row,1,36)?))
                })?;
                // One bounded descriptor at a time. Metadata admission covers
                // the catalog; unrelated physical payloads are not read here.
                for operation in operations {
                    check()?;
                    let (project,operation)=operation?;
                    if project != db.project_id() {
                        bail!("representation catalog belongs to another project");
                    }
                    drop(catalog::load(&transaction,db.path(),&project,&operation,limit)?
                        .context("representation operation disappeared before indexed lookup")?);
                }
            }
            if sharing::catalog::table_available(&transaction)? {
                let mut query = transaction.prepare(
                    "SELECT project_id,operation_id FROM generation_shared_representations ORDER BY operation_id",
                )?;
                let operations = query.query_map([], |row| {
                    Ok((catalog::cell(row,0,36)?,catalog::cell(row,1,36)?))
                })?;
                for operation in operations {
                    check()?;
                    let (project,operation)=operation?;
                    if project != db.project_id() {
                        bail!("shared representation catalog belongs to another project");
                    }
                    drop(sharing::catalog::load_metadata(&transaction,db.path(),&project,&operation,limit)?
                        .context("shared representation disappeared before indexed lookup")?);
                }
            }
            let selected=catalog::generation_rows(&transaction,db.path(),db.project_id(),generation,limit)?;
            transaction.commit()?;
            check()?;
            Ok(selected)
        })
    }
}
