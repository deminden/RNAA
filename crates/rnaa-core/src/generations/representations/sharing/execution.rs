//! A project sharing intent precedes every global owner or copied byte.
use super::*;
impl RepresentationSession {
    pub(super) fn share_once(
        &self,
        store: &SharedStore,
        operation: &str,
        plan: &planning::Plan,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Option<SharedRepresentation>> {
        plan.validate_work(self)?;
        let local = self.local_for_share(operation, check)?;
        let limit = usize::try_from(self.plan.metadata.limits.max_json_bytes)?;
        let existing = self.db.read(|conn| {
            catalog::load(conn, self.db.path(), self.db.project_id(), operation, limit)
        })?;
        let association = if let Some(existing) = existing {
            if existing.descriptor.shared_root != store.root() {
                bail!("representation already targets another shared store");
            }
            existing
        } else {
            let descriptor = SharedRepresentation {
                schema_version: 1,
                operation_id: operation.into(),
                generation_id: local.descriptor.source.head.generation_id.clone(),
                local_descriptor_sha256: local.digest.clone(),
                created_at: crate::util::now_rfc3339(),
                shared_root: store.root().into(),
                derived: local.descriptor.conversion.derived.clone(),
            };
            let json = crate::util::serialize_json_checked(
                &descriptor,
                Some(catalog::MAX_DESCRIPTOR as u64),
                check,
            )?;
            let digest = super::super::catalog::digest(&json);
            self.db.write(|conn| {
                conn.execute("INSERT INTO generation_shared_representations(project_id,generation_id,operation_id,descriptor_json,descriptor_sha256,state) VALUES (?1,?2,?3,?4,?5,'PREPARED')",params![self.db.project_id(),descriptor.generation_id,operation,json,digest])?;
                Ok(())
            })?;
            Association {
                descriptor,
                digest,
                state: "PREPARED".into(),
            }
        };
        check()?;
        let authority = Authority {
            guard: self.guard.clone(),
            local: local.clone(),
            shared: association.clone(),
            locations: plan.locations.clone(),
        };
        let Some(publication) = store.try_prepare_representation(&self.db, authority, check)?
        else {
            return Ok(None);
        };
        // Local publication already made an independent read-only copy. Do not
        // rewrite it, replace its inode, or relabel the original scientific TSV.
        let fresh = self.local_for_share(operation, check)?;
        if fresh != local {
            bail!("local representation changed before sharing commit");
        }
        let record = publication.record();
        if record.checksum != association.descriptor.derived.checksum
            || record.bytes != association.descriptor.derived.bytes
        {
            bail!("global copy differs from the separate derived representation witness");
        }
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            let global = fs::metadata(&record.storage_path)?;
            let local = fs::metadata(&association.descriptor.derived.path)?;
            if (global.dev(), global.ino()) == (local.dev(), local.ino()) {
                bail!("shared representation must retain an independent local inode");
            }
        }
        if association.state == "PREPARED" {
            self.db.atomic(|tx| {
                let current=tx.read(|conn|catalog::load(conn,tx.path(),tx.project_id(),operation,limit))?.context("sharing intent disappeared before commit")?;
                let current_local=tx.read(|conn|super::super::catalog::load(conn,tx.path(),tx.project_id(),operation,limit))?.context("local conversion disappeared before sharing commit")?;
                if current!=association || current_local!=local {bail!("representation metadata changed before sharing commit");}
                tx.write(|conn| {
                    if conn.execute("UPDATE generation_shared_representations SET state='COMMITTED' WHERE project_id=?1 AND operation_id=?2 AND descriptor_sha256=?3 AND state='PREPARED'",params![tx.project_id(),operation,association.digest])?!=1 {bail!("sharing commit lost its durable intent");}
                    Ok(())
                })?;
                tx.append_event("representations",None,"project representation sharing committed",serde_json::json!({"operation_id":operation,"generation_id":association.descriptor.generation_id,"derived_sha256":association.descriptor.derived.checksum,"shared_root":association.descriptor.shared_root}))
            })?;
        }
        check()?;
        publication.finish_representation()?;
        check()?;
        Ok(Some(association.descriptor))
    }
}
