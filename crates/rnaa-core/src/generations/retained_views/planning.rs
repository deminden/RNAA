//! Scalar inspection precedes decoding; only a compact summary survives waits.
use super::*;
use crate::resources::{
    DiskRequest, ExecutionResources, ReservationOwner, ResourceConfig, ResourceRequest,
};
use crate::shared_store::{VIEW_MEMORY_BYTES, VIEW_STAGING_BYTES};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct CatalogPlan {
    metadata: GenerationMetadataPlan,
    encoded: u64,
    generations: u64,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct PlanSummary {
    pub metadata: GenerationMetadataPlan,
    pub fingerprint: String,
    pub local_bytes: u64,
    pub shared_bytes: u64,
}
#[derive(Debug, Serialize)]
pub(super) struct Candidate {
    pub generation: String,
    pub inventory_sha256: String,
    pub registry_sha256: String,
    pub file: ManifestArtifact,
    pub seal_file: ManifestArtifact,
    pub role: String,
    pub association: Option<Association>,
}
pub(super) struct Plan {
    pub summary: PlanSummary,
    pub candidates: Vec<Candidate>,
    pub skipped: BTreeMap<String, String>,
    pub skipped_files: BTreeMap<String, String>,
}

impl Database {
    fn retained_catalog_plan(&self, root: &Path) -> Result<CatalogPlan> {
        let encoded: u64 = self.read(|conn| {
            let mut total = 0u64;
            for (table, columns) in [
                ("artifact_generations", "inventory_json,artifacts_json"),
                (
                    "generation_shared_views",
                    "descriptor_json,view_identity_json,descriptor_sha256,state,method",
                ),
                ("scientific_requests", "request_json"),
                ("generation_input_bindings", "binding_json"),
                ("generation_binding_pruning", "artifact_json"),
                ("generation_lineage_imports", "descriptor_json"),
                ("generation_dependencies", "artifact_json"),
                ("generation_import_dependencies", "artifact_json"),
                ("file_trash", "descriptor_json,descriptor_sha256,state"),
                ("projects", "config_json"),
            ] {
                let terms = columns
                    .split(',')
                    .map(|c| format!("COALESCE(octet_length({c}),0)"))
                    .collect::<Vec<_>>()
                    .join("+");
                let bytes: i64 = conn.query_row(
                    &format!("SELECT COALESCE(SUM(256+{terms}),0) FROM {table}"),
                    [],
                    |r| r.get(0),
                )?;
                total = total
                    .checked_add(bytes.try_into()?)
                    .context("retained catalog size overflow")?;
            }
            // Before decoding the inventory, allow for every possible future
            // descriptor, including repeated source/store paths and UUIDs.
            let future: i64 = conn.query_row(
                "SELECT COALESCE(SUM(2048+3*octet_length(path)+?1),0) FROM generation_files",
                [i64::try_from(root.as_os_str().len())?],
                |r| r.get(0),
            )?;
            total
                .checked_add(future.try_into()?)
                .context("retained descriptor size overflow")
        })?;
        let config = self.path().parent().unwrap().join("rnaa.toml");
        let mut metadata = GenerationMetadataPlan::from_encoded(encoded)?;
        if config.try_exists()? {
            metadata = metadata.with_config_file(&config)?;
        }
        let generations: i64 = self.read(|conn| {
            Ok(conn.query_row(
            "SELECT COUNT(*) FROM artifact_generations WHERE project_id=?1 AND state='COMMITTED'",
            [self.project_id()], |row|row.get(0))?)
        })?;
        Ok(CatalogPlan {
            metadata,
            encoded,
            generations: generations.try_into()?,
        })
    }

    /// Preview by default; apply only original sealed bytes under exclusive
    /// project maintenance. The returned report keeps its memory allowance alive.
    pub fn migrate_retained_views(
        &self,
        shared_root: &Path,
        generations: &[String],
        apply: bool,
        config: &ResourceConfig,
        check: &impl Fn() -> Result<()>,
    ) -> Result<AdmittedViewMigration> {
        let root = super::super::canonical_missing_path(shared_root)?;
        let busy = || AdmittedViewMigration {
            report: RetainedViewReport {
                schema_version: 1,
                applied: apply,
                busy: true,
                shared_root: root.clone(),
                entries: vec![],
                skipped_generations: BTreeMap::new(),
                skipped_files: BTreeMap::new(),
            },
            _work: None,
        };
        for id in generations {
            uuid::Uuid::parse_str(id)?;
        }
        check()?;
        let Some(lock) = super::super::pins::maintenance_lock(self)? else {
            return Ok(busy());
        };
        let catalog = self.retained_catalog_plan(&root)?;
        drop(lock);
        let resources = ExecutionResources::open(
            config,
            ReservationOwner {
                project_root: fs::canonicalize(
                    self.path()
                        .parent()
                        .context("migration project root missing")?,
                )?,
                attempt_id: uuid::Uuid::new_v4().to_string(),
                stage: "retained_views".into(),
                run_accession: None,
            },
        )?;
        let inspected = resources.reserve(
            "inspect",
            ResourceRequest {
                cpu_threads: 1,
                memory_bytes: catalog.metadata.memory_bytes,
                disks: vec![],
            },
            check,
        )?;
        let Some(lock) = super::super::pins::maintenance_lock(self)? else {
            return Ok(busy());
        };
        if self.retained_catalog_plan(&root)? != catalog {
            bail!("retained catalog changed during inspection admission; retry");
        }
        if generations.len() as u64 > catalog.generations {
            bail!("view migration selected more generation identities than the catalog contains");
        }
        let selected = selected_ids(generations)?;
        let mut db = self.with_inspection_limits(catalog.metadata.limits)?;
        db.generation_maintenance = true;
        let summary = db
            .retained_plan(&root, &selected, catalog.metadata, check)?
            .summary;
        drop(db);
        drop(lock);
        drop(inspected);
        drop(selected);
        let work = Arc::new(resources.reserve(
            "execute",
            ResourceRequest {
                cpu_threads: 1,
                memory_bytes: summary.metadata.memory_bytes,
                disks: if apply {
                    vec![
                        DiskRequest {
                            path: self.path().parent().unwrap().into(),
                            bytes: summary.local_bytes,
                        },
                        DiskRequest {
                            path: root.clone(),
                            bytes: summary.shared_bytes,
                        },
                    ]
                } else {
                    vec![]
                },
            },
            check,
        )?);
        let Some(guard) = super::super::pins::MaintenanceGuard::acquire(self, work.clone())? else {
            return Ok(busy());
        };
        if self.retained_catalog_plan(&root)? != catalog {
            bail!("retained catalog changed during migration admission; retry");
        }
        let mut db = self.with_inspection_limits(summary.metadata.limits)?;
        db.generation_maintenance = true;
        let selected = selected_ids(generations)?;
        let plan = db.retained_plan(&root, &selected, catalog.metadata, check)?;
        if plan.summary != summary {
            bail!("retained payloads or migration plan changed after admission");
        }
        let report = execution::execute(&db, &root, plan, apply, &guard, check)?;
        drop(guard);
        drop(db);
        let mut work = Arc::try_unwrap(work).map_err(|_| {
            anyhow::anyhow!("migration retained a publication claim after completion")
        })?;
        let encoded = crate::util::serialize_json_checked(
            &report,
            Some(summary.metadata.limits.max_json_bytes),
            check,
        )?;
        let report_memory = (encoded.len() as u64)
            .checked_mul(32)
            .context("migration report estimate overflow")?;
        if let Err(error) = work.try_resize(ResourceRequest {
            cpu_threads: 0,
            memory_bytes: report_memory.max(4096),
            disks: vec![],
        }) {
            tracing::warn!(%error,"migration report retains its work allowance after resize failure");
        }
        Ok(AdmittedViewMigration {
            report,
            _work: Some(work),
        })
    }

    fn retained_plan(
        &self,
        root: &Path,
        selected: &BTreeSet<String>,
        metadata: GenerationMetadataPlan,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Plan> {
        let ids=self.read(|conn| {
            let mut budget=self.inspection_budget();
            let mut query=conn.prepare("SELECT generation_id FROM artifact_generations WHERE project_id=?1 AND state='COMMITTED' ORDER BY generation_id")?;
            Ok(query.query_map([self.project_id()],|row| {budget.charge(row)?;row.get::<_,String>(0)})?
                .collect::<std::result::Result<Vec<_>,_>>()?)
        })?;
        if !selected.iter().all(|id| ids.contains(id)) {
            bail!("view migration requires existing committed generation identities");
        }
        let mut candidates = Vec::new();
        let mut skipped = BTreeMap::new();
        let mut skipped_files = BTreeMap::new();
        for id in ids
            .into_iter()
            .filter(|id| selected.is_empty() || selected.contains(id))
        {
            check()?;
            let seal = self
                .committed_seal(&id)?
                .context("retained generation disappeared")?;
            if let Some(reason) = retirement_reason(self, &id)? {
                skipped.insert(id, reason.into());
                continue;
            }
            if !self.verify_seal(&seal)? {
                bail!("retained generation fails its original seal/lineage verification: {id}");
            }
            let seal_path = seal.head.payload_path.parent().unwrap().join("seal.json");
            let seal_bytes =
                self.read_inspection_document(&seal_path, "retained generation seal")?;
            if serde_json::from_slice::<Seal>(&seal_bytes)? != seal {
                bail!("retained seal changed during inspection");
            }
            let seal_file = ManifestArtifact {
                kind: "RETAINED_SEAL".into(),
                path: seal_path.display().to_string(),
                checksum_type: "sha256".into(),
                checksum: digest(&seal_bytes),
                bytes: seal_bytes.len() as u64,
            };
            if !seal_file.matches_file_checked(check)? {
                bail!("retained seal bytes changed during inspection");
            }
            let (inventory, registry) = self.read(|conn| {
                catalog::documents(
                    conn,
                    self.project_id(),
                    &id,
                    usize::try_from(metadata.limits.max_json_bytes)?,
                )
            })?;
            let records: Vec<ArtifactRecord> = serde_json::from_str(&registry)?;
            let mut registered = BTreeSet::new();
            for record in &records {
                if record.project_id != self.project_id()
                    || !registered.insert(&record.path)
                    || !seal.files.iter().any(|f| {
                        f.path == record.path
                            && f.checksum_type == record.checksum_type
                            && f.checksum == record.checksum
                            && f.bytes == record.bytes
                    })
                {
                    bail!("retained generation registry differs from its original seal: {id}");
                }
            }
            let before = candidates.len();
            for file in &seal.files {
                check()?;
                let Some(role) = catalog::eligible(&seal, &records, file)? else {
                    continue;
                };
                if let Some(reason) = self.file_trash_view_absence(&seal, file)? {
                    skipped_files.insert(file.path.clone(), reason.into());
                    continue;
                }
                let association = self.read(|conn| {
                    catalog::load_bounded(
                        conn,
                        self.path(),
                        self.project_id(),
                        &id,
                        &file.path,
                        metadata_limit(self)?,
                    )
                })?;
                if association
                    .as_ref()
                    .is_some_and(|a| a.descriptor.shared_root != root)
                {
                    bail!("retained-view association belongs to a different shared root");
                }
                if association
                    .as_ref()
                    .is_some_and(|a| a.descriptor.seal_file != seal_file)
                {
                    bail!("retained seal differs from its original migration receipt");
                }
                if records
                    .iter()
                    .find(|r| r.path == file.path)
                    .and_then(|r| r.shared_path.as_deref())
                    .is_some_and(|p| {
                        Path::new(p)
                            != root.join(format!(
                                "blobs/sha256/{}/{}/{}",
                                &file.checksum[..2],
                                &file.checksum[2..4],
                                file.checksum
                            ))
                    })
                {
                    bail!(
                        "original generation references another shared store; relocate it separately"
                    );
                }
                candidates.push(Candidate {
                    generation: id.clone(),
                    inventory_sha256: digest(&inventory),
                    registry_sha256: digest(&registry),
                    file: file.clone(),
                    seal_file: seal_file.clone(),
                    role,
                    association,
                });
            }
            if candidates.len() == before {
                skipped.insert(
                    id,
                    "no eligible present input/reference/numerical files".into(),
                );
            }
        }
        candidates.sort_by(|a, b| {
            (&a.file.checksum, &a.file.path).cmp(&(&b.file.checksum, &b.file.path))
        });
        let mut unique = BTreeMap::new();
        let mut local_bytes = 16u64 * 1024 * 1024;
        for candidate in &candidates {
            let json = crate::util::serialize_json_checked(
                candidate,
                Some(catalog::MAX_DESCRIPTOR),
                check,
            )?;
            let metadata_bytes = (json.len() as u64)
                .checked_mul(6)
                .and_then(|n| n.checked_add(8192))
                .context("migration future metadata overflow")?;
            local_bytes = local_bytes
                .checked_add(candidate.file.bytes)
                .and_then(|n| n.checked_add(VIEW_STAGING_BYTES))
                .and_then(|n| n.checked_add(metadata_bytes))
                .context("migration local fallback overflow")?;
            if unique
                .insert(&candidate.file.checksum, candidate.file.bytes)
                .is_some_and(|n| n != candidate.file.bytes)
            {
                bail!("retained content identity has inconsistent lengths");
            }
        }
        let shared_metadata = (candidates.len() as u64)
            .checked_mul(64 * 1024)
            .and_then(|n| n.checked_add(16 * 1024 * 1024))
            .context("migration shared owner estimate overflow")?;
        let shared_bytes = unique.values().try_fold(shared_metadata, |n, bytes| {
            n.checked_add(*bytes)
                .context("migration shared payload overflow")
        })?;
        let config = self.path().parent().unwrap().join("rnaa.toml");
        let config = if config.try_exists()? {
            Some(ManifestArtifact::snapshot_checked(
                "MIGRATION_CONFIG",
                &config,
                check,
            )?)
        } else {
            None
        };
        let json = crate::util::serialize_json_checked(
            &(&candidates, &skipped, &skipped_files, &config),
            Some(metadata.limits.max_json_bytes),
            check,
        )?;
        let mut metadata = metadata;
        metadata.memory_bytes = metadata
            .memory_bytes
            .checked_add(VIEW_MEMORY_BYTES)
            .context("migration working memory overflow")?;
        Ok(Plan {
            summary: PlanSummary {
                metadata,
                fingerprint: digest(json),
                local_bytes,
                shared_bytes,
            },
            candidates,
            skipped,
            skipped_files,
        })
    }
}

fn selected_ids(ids: &[String]) -> Result<BTreeSet<String>> {
    let mut selected = BTreeSet::new();
    for id in ids {
        if !selected.insert(id.clone()) {
            bail!("duplicate generation in view migration");
        }
    }
    Ok(selected)
}
