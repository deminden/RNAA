//! Catalog ownership for export directories. Filesystem reconciliation holds the
//! project analysis lease; these records alone never authorize file deletion.
use crate::{Database, db::Connection, jobs::JobStage};
use anyhow::{Context, Result, bail};
use rnaa_runtime::file_identity::InodeIdentity;
use rusqlite::{OptionalExtension, params};
use std::{ffi::OsStr, path::Path};

#[derive(Debug)]
pub struct PendingExport {
    pub attempt_id: String,
    pub stage: JobStage,
    pub staged_name: String,
    pub identity: InodeIdentity,
}

impl PendingExport {
    pub fn published_name(&self) -> &str {
        self.staged_name.trim_start_matches('.')
    }

    pub fn recovered_name(&self) -> String {
        format!(".rnaa-recovered-{}", self.published_name())
    }
}

#[derive(Clone, Copy)]
pub enum ExportRecovery {
    Recovered,
    Orphaned,
    Missing,
}

fn valid_name(stage: JobStage, attempt: &str, name: &str) -> bool {
    matches!(stage, JobStage::Export | JobStage::Survey)
        && uuid::Uuid::parse_str(attempt).is_ok()
        && name
            .strip_prefix(&format!(".rnaa-{stage}-{attempt}-"))
            .is_some_and(|suffix| !suffix.is_empty())
        && Path::new(name).file_name() == Some(OsStr::new(name))
}

impl Database {
    fn export_lease_stage(&self, conn: &Connection) -> Result<JobStage> {
        let identity = self
            .job
            .as_ref()
            .context("export recovery requires an owned job")?;
        conn.query_row(
            "SELECT stage FROM job_attempts
             WHERE attempt_id=?1 AND project_id=?2 AND resource='analysis'
               AND stage IN ('export','survey')",
            params![identity.attempt_id, self.project_id()],
            |row| row.get(0),
        )
        .optional()?
        .context("export recovery requires an export or survey analysis lease")
    }

    pub fn register_export_stage(&self, name: &str, inode_identity: InodeIdentity) -> Result<()> {
        let identity = self
            .job
            .as_ref()
            .context("export registration requires an owned job")?;
        let device = i64::try_from(inode_identity.device)
            .context("export device identity exceeds catalog range")?;
        let inode = i64::try_from(inode_identity.inode)
            .context("export inode identity exceeds catalog range")?;
        self.write(|conn| {
            let stage = self.export_lease_stage(conn)?;
            if !valid_name(stage, &identity.attempt_id, name) {
                bail!("invalid export staging name");
            }
            conn.execute(
                "INSERT INTO export_publications(
                    attempt_id, project_id, stage, staged_name, device, inode, state
                 ) VALUES (?1,?2,?3,?4,?5,?6,'STAGED')",
                params![
                    identity.attempt_id,
                    self.project_id(),
                    stage.as_str(),
                    name,
                    device,
                    inode
                ],
            )?;
            Ok(())
        })
    }

    pub fn mark_export_published(&self) -> Result<()> {
        let identity = self
            .job
            .as_ref()
            .context("export publication requires an owned job")?;
        self.write(|conn| {
            self.export_lease_stage(conn)?;
            if conn.execute("UPDATE export_publications SET state='PUBLISHED' WHERE attempt_id=?1 AND project_id=?2 AND state='STAGED'",params![identity.attempt_id,self.project_id()])? != 1 { bail!("export publication record is missing or changed"); }
            Ok(())
        })
    }

    pub fn pending_export_recovery(&self) -> Result<Vec<PendingExport>> {
        let identity = self
            .job
            .as_ref()
            .context("export recovery requires the project analysis lease")?;
        self.read(|conn| {
            identity.check(conn)?;
            self.export_lease_stage(conn)?;
            conn.query_collect(
                "SELECT p.attempt_id,p.stage,p.staged_name,p.device,p.inode
                 FROM export_publications p JOIN job_attempts a
                   ON a.attempt_id=p.attempt_id AND a.project_id=p.project_id AND a.stage=p.stage
                 WHERE p.project_id=?1 AND p.state='STAGED' AND a.state<>'RUNNING'
                 ORDER BY p.attempt_id",
                [self.project_id()],
                |row| {
                    let record = PendingExport {
                        attempt_id: row.get(0)?,
                        stage: row.get(1)?,
                        staged_name: row.get(2)?,
                        identity: InodeIdentity {
                            device: u64::try_from(row.get::<_, i64>(3)?)?,
                            inode: u64::try_from(row.get::<_, i64>(4)?)?,
                        },
                    };
                    if !valid_name(record.stage, &record.attempt_id, &record.staged_name) {
                        bail!("invalid export recovery record");
                    }
                    Ok(record)
                },
            )
        })
    }

    pub fn finish_export_recovery(
        &self,
        record: &PendingExport,
        outcome: ExportRecovery,
    ) -> Result<()> {
        let attempt = &record.attempt_id;
        if self.job.is_none() || !valid_name(record.stage, attempt, &record.staged_name) {
            bail!("invalid export recovery transition");
        }
        let (state, path) = match outcome {
            ExportRecovery::Recovered => ("RECOVERED", Some(record.recovered_name())),
            ExportRecovery::Orphaned => ("ORPHANED", Some(record.published_name().to_owned())),
            ExportRecovery::Missing => ("MISSING", None),
        };
        self.write(|conn| {
            self.export_lease_stage(conn)?;
            let stage = record.stage.as_str();
            let changed = conn.execute(
                "UPDATE export_publications SET state=?1
                 WHERE project_id=?2 AND attempt_id=?3 AND stage=?4 AND staged_name=?5
                   AND device=?6 AND inode=?7 AND state='STAGED'
                   AND EXISTS (SELECT 1 FROM job_attempts a
                       WHERE a.attempt_id=?3 AND a.project_id=?2 AND a.stage=?4 AND a.state<>'RUNNING')",
                params![state, self.project_id(), attempt, stage, record.staged_name,
                    i64::try_from(record.identity.device)?, i64::try_from(record.identity.inode)?],
            )?;
            if changed != 1 {
                bail!("export recovery record changed");
            }
            conn.execute(
                "INSERT INTO events(project_id,ts,stage,run_accession,message,context_json)
                 VALUES (?1,?2,?3,NULL,'interrupted export reconciled',?4)",
                params![self.project_id(), crate::util::now_rfc3339(), stage,
                    serde_json::json!({"attempt_id":attempt,"state":state,"exports_relative_path":path}).to_string()],
            )?;
            Ok(())
        })
    }
}
