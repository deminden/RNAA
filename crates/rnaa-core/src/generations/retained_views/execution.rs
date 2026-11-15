//! Durable per-file handoff preserves science through interruption at every step.
use super::*;
use crate::shared_store::BlobPublication;

pub(super) fn execute(
    db: &Database,
    root: &Path,
    plan: planning::Plan,
    apply: bool,
    guard: &Arc<super::super::pins::MaintenanceGuard>,
    check: &impl Fn() -> Result<()>,
) -> Result<RetainedViewReport> {
    let mut report = RetainedViewReport {
        schema_version: 1,
        applied: apply,
        busy: false,
        shared_root: root.into(),
        entries: Vec::new(),
        skipped_generations: plan.skipped,
        skipped_files: plan.skipped_files,
    };
    if !apply {
        for c in plan.candidates {
            report.entries.push(RetainedViewEntry {
                blob_id: format!("sha256:{}", c.file.checksum),
                shared_path: root
                    .join("blobs/sha256")
                    .join(&c.file.checksum[..2])
                    .join(&c.file.checksum[2..4])
                    .join(&c.file.checksum),
                generation_id: c.generation,
                path: c.file.path,
                role: c.role,
                sha256: c.file.checksum,
                bytes: c.file.bytes,
                action: if c
                    .association
                    .as_ref()
                    .is_some_and(|a| a.state == "COMMITTED")
                {
                    "verify_shared_view"
                } else {
                    "migrate"
                }
                .into(),
                method: c.association.and_then(|a| a.method),
            });
        }
        return Ok(report);
    }
    if plan.candidates.is_empty() {
        return Ok(report);
    }
    let store = SharedStore::open(root)?;
    if store.root() != root {
        bail!("shared root changed after retained-view admission");
    }
    let mut publications: Vec<BlobPublication> = Vec::new();
    for candidate in plan.candidates {
        check()?;
        guard.validate(db)?;
        verify_files(&candidate, check)?;
        let descriptor = if let Some(a) = &candidate.association {
            a.descriptor.clone()
        } else {
            Descriptor {
                schema_version: 1,
                operation_id: uuid::Uuid::new_v4().to_string(),
                created_at: crate::util::now_rfc3339(),
                project_id: db.project_id().into(),
                generation_id: candidate.generation.clone(),
                inventory_sha256: candidate.inventory_sha256.clone(),
                registry_sha256: candidate.registry_sha256.clone(),
                file: candidate.file.clone(),
                seal_file: candidate.seal_file.clone(),
                role: candidate.role.clone(),
                shared_root: root.into(),
            }
        };
        let json =
            crate::util::serialize_json_checked(&descriptor, Some(catalog::MAX_DESCRIPTOR), check)?;
        let hash = candidate
            .association
            .as_ref()
            .map(|a| a.digest.clone())
            .unwrap_or_else(|| digest(&json));
        // A pending intent precedes both global ownership and view replacement.
        db.write(|conn| {
            descriptor.validate(conn,db.path(),db.project_id(),metadata_limit(db)?)?;
            let current=catalog::load_bounded(conn,db.path(),db.project_id(),&descriptor.generation_id,&descriptor.file.path,metadata_limit(db)?)?;
            if current!=candidate.association { bail!("retained-view association changed before preparation"); }
            if current.is_none() {
                conn.execute("INSERT INTO generation_shared_views(project_id,generation_id,artifact_path,descriptor_json,descriptor_sha256,state) VALUES (?1,?2,?3,?4,?5,'PREPARED')",
                    params![db.project_id(),descriptor.generation_id,descriptor.file.path,json,hash])?;
            }
            Ok(())
        })?;
        let publication = if let Some(last) = publications
            .last()
            .filter(|p| p.record().checksum == descriptor.file.checksum)
        {
            last.prepare_alias_checked(Path::new(&descriptor.file.path), check)?
        } else {
            store.prepare_retained(
                db,
                guard,
                Path::new(&descriptor.file.path),
                &descriptor.file.checksum,
                descriptor.file.bytes,
                check,
            )?
        };
        let existing_identity = candidate
            .association
            .as_ref()
            .filter(|a| a.state == "COMMITTED")
            .and_then(|a| a.identity.as_ref());
        let local_identity = ViewIdentity::capture(Path::new(&descriptor.file.path)).ok();
        let blob_identity =
            ViewIdentity::capture(Path::new(&publication.record().storage_path)).ok();
        let unchanged = existing_identity.is_some()
            && local_identity.as_ref() == existing_identity
            && blob_identity.is_some()
            && local_identity != blob_identity;
        let (method, identity, action) = if unchanged {
            (
                candidate
                    .association
                    .as_ref()
                    .unwrap()
                    .method
                    .context("committed view method missing")?,
                local_identity.unwrap(),
                "already_shared",
            )
        } else {
            // A changed physical representation receives a fresh observed method;
            // the original scientific descriptor remains immutable.
            db.write(|conn| {
                let current=catalog::load_bounded(conn,db.path(),db.project_id(),&descriptor.generation_id,&descriptor.file.path,metadata_limit(db)?)?
                    .context("retained-view intent disappeared")?;
                if current.descriptor!=descriptor {bail!("retained-view intent changed before materialization");}
                conn.execute("UPDATE generation_shared_views SET state='PREPARED',method=NULL,view_identity_json=NULL WHERE project_id=?1 AND generation_id=?2 AND artifact_path=?3 AND descriptor_sha256=?4",
                    params![db.project_id(),descriptor.generation_id,descriptor.file.path,current.digest])?;
                Ok(())
            })?;
            let method = publication.materialize_retained_view(ViewPolicy::PreferClone, check)?;
            let identity = ViewIdentity::capture(Path::new(&descriptor.file.path))?;
            (method, identity, "migrated")
        };
        verify_files(&candidate, check)?;
        db.atomic(|tx| {
            descriptor.validate_readonly_db(tx)?;
            if action=="migrated" {
                tx.record_shared_blob(publication.record())?;
                tx.write(|conn| {
                    let method=match method {ViewMethod::Reflink=>"reflink",ViewMethod::Copy=>"copy"};
                    let changed=conn.execute("UPDATE generation_shared_views SET state='COMMITTED',method=?1,view_identity_json=?2 WHERE project_id=?3 AND generation_id=?4 AND artifact_path=?5 AND descriptor_sha256=?6 AND state='PREPARED'",
                        params![method,serde_json::to_string(&identity)?,db.project_id(),descriptor.generation_id,descriptor.file.path,hash])?;
                    if changed!=1 {bail!("retained-view intent changed before association commit");}
                    Ok(())
                })?;
                let message=if descriptor.role.starts_with("REFERENCE_") {"retained reference view migrated"}
                    else if descriptor.role=="SRA" || descriptor.role.starts_with("FASTQ_") {"retained input view migrated"}
                    else {"retained numerical view migrated"};
                tx.append_event("retained_views",None,message,serde_json::json!({
                    "generation_id":descriptor.generation_id,"path":descriptor.file.path,
                    "operation_id":descriptor.operation_id,"method":method,"model":"retained-views-v1",
                }))?;
            }
            Ok(())
        })?;
        check()?;
        publication.finish_retained()?;
        report.entries.push(RetainedViewEntry {
            blob_id: descriptor.blob_id(),
            shared_path: descriptor.storage_path(),
            generation_id: descriptor.generation_id,
            path: descriptor.file.path,
            role: descriptor.role,
            sha256: descriptor.file.checksum,
            bytes: descriptor.file.bytes,
            action: action.into(),
            method: Some(method),
        });
        publications.push(publication);
    }
    drop(publications);
    Ok(report)
}

fn verify_files(candidate: &Candidate, check: &impl Fn() -> Result<()>) -> Result<()> {
    if !candidate.file.matches_file_checked(check)?
        || !candidate.seal_file.matches_file_checked(check)?
    {
        bail!(
            "retained payload or original seal changed; migration never repairs scientific bytes"
        );
    }
    Ok(())
}

impl Descriptor {
    fn validate_readonly_db(&self, db: &Database) -> Result<()> {
        db.read(|conn| self.validate(conn, db.path(), db.project_id(), metadata_limit(db)?))
    }
}
