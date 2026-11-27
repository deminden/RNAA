//! Durable per-file handoff preserves science through interruption at every step.
use super::*;
use crate::shared_store::BlobPublication;

use crate::generations::pins::MaintenanceGuard;

pub(super) fn execute(
    db: &Database,
    views: planning::PlannedViews,
    report: &mut RetainedViewReport,
    guard: &Arc<MaintenanceGuard>,
    fence: &Fence<'_>,
) -> Result<()> {
    let planning::PlannedViews {
        candidates,
        skipped,
        skipped_files,
    } = views;
    report.busy = false;
    report.skipped_generations = skipped;
    report.skipped_files = skipped_files;
    let root = &report.shared_root;
    if !report.applied {
        for candidate in candidates {
            fence.check()?;
            report.entries.push(preview_entry(root, candidate));
        }
        return Ok(());
    }
    if candidates.is_empty() {
        return Ok(());
    }
    let store = SharedStore::open(root)?;
    if store.root() != root {
        bail!("shared root changed after retained-view admission");
    }
    // Keep every claim alive through the final file. Sorting by checksum
    // lets consecutive aliases use the same locked shared payload.
    let mut publications = Vec::new();
    for candidate in candidates {
        let (entry, publication) =
            migrate_view(db, &store, candidate, publications.last(), guard, fence)?;
        report.entries.push(entry);
        publications.push(publication);
    }
    Ok(())
}

fn preview_entry(root: &Path, candidate: Candidate) -> RetainedViewEntry {
    let action = if candidate
        .association
        .as_ref()
        .is_some_and(|a| a.state == "COMMITTED")
    {
        "verify_shared_view"
    } else {
        "migrate"
    };
    let method = candidate.association.as_ref().and_then(|a| a.method);
    candidate.entry(root, action, method)
}

impl Candidate {
    fn entry(self, root: &Path, action: &str, method: Option<ViewMethod>) -> RetainedViewEntry {
        RetainedViewEntry {
            blob_id: format!("sha256:{}", self.file.checksum),
            shared_path: catalog::storage_path(root, &self.file.checksum),
            generation_id: self.generation,
            path: self.file.path,
            role: self.role,
            sha256: self.file.checksum,
            bytes: self.file.bytes,
            action: action.into(),
            method,
        }
    }
}

fn migrate_view(
    db: &Database,
    store: &SharedStore,
    candidate: Candidate,
    previous: Option<&BlobPublication>,
    guard: &Arc<MaintenanceGuard>,
    fence: &Fence<'_>,
) -> Result<(RetainedViewEntry, BlobPublication)> {
    fence.poll()?;
    guard.validate(db)?;
    verify_files(&candidate, fence)?;
    let (descriptor, hash) = prepare_intent(db, store.root(), &candidate, fence)?;
    let source = Path::new(&descriptor.file.path);
    let publication = if let Some(previous) =
        previous.filter(|p| p.record().checksum == descriptor.file.checksum)
    {
        previous.prepare_alias(source, fence)?
    } else {
        store.prepare_retained(
            db,
            guard,
            source,
            &descriptor.file.checksum,
            descriptor.file.bytes,
            fence,
        )?
    };
    let view = materialize_view(
        db,
        &descriptor,
        candidate.association.as_ref(),
        &publication,
        fence,
    )?;
    verify_files(&candidate, fence)?;
    fence.check_now()?;
    commit_view(db, &descriptor, &hash, &view)?;
    fence.check_now()?;
    publication.finish_retained()?;
    let action = if view.replaced {
        "migrated"
    } else {
        "already_shared"
    };
    Ok((
        candidate.entry(store.root(), action, Some(view.method)),
        publication,
    ))
}

fn prepare_intent(
    db: &Database,
    root: &Path,
    candidate: &Candidate,
    fence: &Fence<'_>,
) -> Result<(Descriptor, String)> {
    let descriptor = if let Some(association) = &candidate.association {
        association.descriptor.clone()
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
        crate::util::serialize_json_checked(&descriptor, Some(catalog::MAX_DESCRIPTOR), fence)?;
    let hash = candidate
        .association
        .as_ref()
        .map(|a| a.digest.clone())
        .unwrap_or_else(|| digest(&json));
    // A pending intent precedes both global ownership and view replacement.
    fence.check_now()?;
    db.write(|conn| {
        let limit = metadata_limit(db)?;
        descriptor.validate(conn, db.path(), db.project_id(), limit)?;
        let current = catalog::load_matching(
            conn,
            db.project_id(),
            &descriptor.file.path,
            Some(&descriptor.generation_id),
            limit,
            |stored| {
                anyhow::ensure!(
                    *stored == descriptor,
                    "retained-view intent differs from the validated descriptor"
                );
                Ok(())
            },
        )?;
        if current != candidate.association {
            bail!("retained-view association changed before preparation");
        }
        if current.is_none() {
            conn.execute(
                "INSERT INTO generation_shared_views
                 (project_id,generation_id,artifact_path,descriptor_json,descriptor_sha256,state)
                 VALUES (?1,?2,?3,?4,?5,'PREPARED')",
                params![
                    db.project_id(),
                    descriptor.generation_id,
                    descriptor.file.path,
                    json,
                    hash
                ],
            )?;
        }
        Ok(())
    })?;
    Ok((descriptor, hash))
}

struct MaterializedView {
    method: ViewMethod,
    identity: ViewIdentity,
    replaced: bool,
}

fn materialize_view(
    db: &Database,
    descriptor: &Descriptor,
    association: Option<&Association>,
    publication: &BlobPublication,
    fence: &Fence<'_>,
) -> Result<MaterializedView> {
    let source = Path::new(&descriptor.file.path);
    if let Some(association) = association.filter(|a| a.state == "COMMITTED")
        && let Ok(local) = catalog::view_identity(source)
        && association.identity.as_ref() == Some(&local)
        && let Ok(blob) = catalog::view_identity(Path::new(&publication.record().storage_path))
        && local != blob
    {
        return Ok(MaterializedView {
            method: association
                .method
                .context("committed view method missing")?,
            identity: local,
            replaced: false,
        });
    }
    // A changed physical representation receives a fresh observed method.
    fence.check_now()?;
    db.write(|conn| {
        let current = catalog::load_bounded(
            conn,
            db.path(),
            db.project_id(),
            Some(&descriptor.generation_id),
            &descriptor.file.path,
            metadata_limit(db)?,
        )?
        .context("retained-view intent disappeared")?;
        if current.descriptor != *descriptor {
            bail!("retained-view intent changed before materialization");
        }
        conn.execute(
            "UPDATE generation_shared_views SET state='PREPARED',method=NULL,view_identity_json=NULL
             WHERE project_id=?1 AND generation_id=?2 AND artifact_path=?3 AND descriptor_sha256=?4",
            params![db.project_id(),descriptor.generation_id,descriptor.file.path,current.digest],
        )?;
        Ok(())
    })?;
    let method = publication.materialize_retained_view(ViewPolicy::PreferClone, fence)?;
    Ok(MaterializedView {
        method,
        identity: catalog::view_identity(source)?,
        replaced: true,
    })
}

fn commit_view(
    db: &Database,
    descriptor: &Descriptor,
    hash: &str,
    view: &MaterializedView,
) -> Result<()> {
    db.atomic(|tx| {
        descriptor.validate_readonly_db(tx)?;
        if view.replaced {
            tx.write(|conn| {
                let method = match view.method {
                    ViewMethod::Reflink => "reflink",
                    ViewMethod::Copy => "copy",
                };
                let changed = conn.execute(
                    "UPDATE generation_shared_views SET state='COMMITTED',method=?1,view_identity_json=?2
                     WHERE project_id=?3 AND generation_id=?4 AND artifact_path=?5
                     AND descriptor_sha256=?6 AND state='PREPARED'",
                    params![
                        method,
                        serde_json::to_string(&view.identity)?,
                        db.project_id(),
                        descriptor.generation_id,
                        descriptor.file.path,
                        hash,
                    ],
                )?;
                if changed != 1 {
                    bail!("retained-view intent changed before association commit");
                }
                Ok(())
            })?;
            let message = if descriptor.role.starts_with("REFERENCE_") {
                "retained reference view migrated"
            } else if descriptor.role == "SRA" || descriptor.role.starts_with("FASTQ_") {
                "retained input view migrated"
            } else {
                "retained numerical view migrated"
            };
            tx.append_event("retained_views", None, message, serde_json::json!({
                "generation_id":descriptor.generation_id,"path":descriptor.file.path,
                "operation_id":descriptor.operation_id,"method":view.method,"model":"retained-views-v1",
            }))?;
        }
        Ok(())
    })
}

fn verify_files(candidate: &Candidate, fence: &Fence<'_>) -> Result<()> {
    if !candidate.file.matches_file_checked(fence)?
        || !candidate.seal_file.matches_file_checked(fence)?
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
