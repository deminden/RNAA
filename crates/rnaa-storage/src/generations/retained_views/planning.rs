//! Scalar inspection precedes decoding; only a compact summary survives waits.
use super::*;
use crate::error::Condition;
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
    pub views: PlannedViews,
}
#[derive(Default)]
pub(super) struct PlannedViews {
    pub candidates: Vec<Candidate>,
    pub skipped: BTreeMap<String, String>,
    pub skipped_files: BTreeMap<String, String>,
}

impl Database {
    fn retained_catalog_plan(&self, root: &Path) -> Result<CatalogPlan> {
        let (encoded, generations) = self.read(|conn| {
            let total = conn.catalog_rows_bytes(&[
                ("artifact_generations", "inventory_json,artifacts_json", 256, ""),
                (
                    "generation_shared_views",
                    "descriptor_json,view_identity_json,descriptor_sha256,state,method",
                    256,
                    "",
                ),
                ("scientific_requests", "request_json", 256, ""),
                ("generation_input_bindings", "binding_json", 256, ""),
                ("generation_binding_pruning", "artifact_json", 256, ""),
                ("generation_pruned_files", "artifact_json", 256, ""),
                ("generation_dependencies", "artifact_json", 256, ""),
                ("file_trash", "descriptor_json,descriptor_sha256,state", 256, ""),
                ("projects", "config_json", 256, ""),
            ], [])?;
            // Before decoding the inventory, allow for every possible future
            // descriptor, including repeated source/store paths and UUIDs.
            let future: i64 = conn.query_row(
                "SELECT COALESCE(SUM(2048+3*octet_length(path)+?1),0) FROM generation_files",
                [i64::try_from(root.as_os_str().len())?],
                |r| r.get(0),
            )?;
            let encoded = total
                .checked_add(future.try_into()?)
                .context("retained descriptor size overflow")?;
            let generations: i64 = conn.query_row(
                "SELECT COUNT(*) FROM artifact_generations WHERE project_id=?1 AND state='COMMITTED'",
                [self.project_id()], |row| row.get(0),
            )?;
            Ok((encoded, generations))
        })?;
        let config = self.path().parent().unwrap().join("rnaa.toml");
        let mut metadata = GenerationMetadataPlan::from_encoded_with_memory_factor(
            encoded,
            METADATA_MEMORY_FACTOR,
        )?;
        if config.try_exists()? {
            metadata = metadata.with_config_file(&config)?;
        }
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
        fence: &Fence<'_>,
    ) -> Result<AdmittedViewMigration> {
        let root = super::super::canonical_missing_path(shared_root)?;
        let mut migration = AdmittedViewMigration {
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
        let selected = selected_ids(generations)?;
        fence.poll()?;
        let Some(lock) = super::super::pins::maintenance_lock(self)? else {
            return Ok(migration);
        };
        let catalog = self.retained_catalog_plan(&root)?;
        drop(lock);
        let resources = ExecutionResources::open(
            config,
            ReservationOwner::new(
                fs::canonicalize(
                    self.path()
                        .parent()
                        .context("migration project root missing")?,
                )?,
                "retained_views",
                uuid::Uuid::new_v4().to_string(),
                None,
            ),
        )?;
        let Some(summary) =
            self.inspect_retained_migration(&resources, &root, catalog, &selected, fence)?
        else {
            return Ok(migration);
        };
        let work = Arc::new(resources.reserve(
            "execute",
            ResourceRequest::new(
                1,
                summary.metadata.memory_bytes,
                if apply {
                    vec![
                        DiskRequest::new(self.path().parent().unwrap(), summary.local_bytes),
                        DiskRequest::new(root.clone(), summary.shared_bytes),
                    ]
                } else {
                    vec![]
                },
            ),
            fence,
        )?);
        let Some(guard) = super::super::pins::MaintenanceGuard::acquire(self, work.clone())? else {
            return Ok(migration);
        };
        if self.retained_catalog_plan(&root)? != catalog {
            return Err(Condition::InputChanged
                .with_message("retained catalog changed during migration admission; retry"));
        }
        let mut db = self.with_inspection_limits(summary.metadata.limits)?;
        db.generation_maintenance = true;
        let plan = db.retained_plan(&root, &selected, catalog.metadata, fence)?;
        if plan.summary != summary {
            return Err(Condition::InputChanged
                .with_message("retained payloads or migration plan changed after admission"));
        }
        execution::execute(&db, plan.views, &mut migration.report, &guard, fence)?;
        drop(guard);
        drop(db);
        let mut work = Arc::try_unwrap(work).map_err(|_| {
            anyhow::anyhow!("migration retained a publication claim after completion")
        })?;
        let report_bytes = crate::util::json_size_checked(&migration.report, fence)?;
        if report_bytes > summary.metadata.limits.max_json_bytes {
            bail!("migration report exceeds its admitted encoded-byte limit");
        }
        let report_memory = GenerationMetadataPlan::memory_for_json(report_bytes, 32)?;
        if let Err(error) = work.try_resize(ResourceRequest::compute(0, report_memory)) {
            tracing::warn!(%error,"migration report retains its work allowance after resize failure");
        }
        migration._work = Some(work);
        Ok(migration)
    }

    fn inspect_retained_migration(
        &self,
        resources: &ExecutionResources,
        root: &Path,
        catalog: CatalogPlan,
        selected: &BTreeSet<&str>,
        fence: &Fence<'_>,
    ) -> Result<Option<PlanSummary>> {
        let _inspected = resources.reserve(
            "inspect",
            ResourceRequest::compute(1, catalog.metadata.memory_bytes),
            fence,
        )?;
        let Some(_lock) = super::super::pins::maintenance_lock(self)? else {
            return Ok(None);
        };
        if self.retained_catalog_plan(root)? != catalog {
            bail!("retained catalog changed during inspection admission; retry");
        }
        if selected.len() as u64 > catalog.generations {
            bail!("view migration selected more generation identities than the catalog contains");
        }
        let mut db = self.with_inspection_limits(catalog.metadata.limits)?;
        db.generation_maintenance = true;
        Ok(Some(
            db.retained_plan(root, selected, catalog.metadata, fence)?
                .summary,
        ))
    }

    fn retained_plan(
        &self,
        root: &Path,
        selected: &BTreeSet<&str>,
        metadata: GenerationMetadataPlan,
        fence: &Fence<'_>,
    ) -> Result<Plan> {
        let mut views = PlannedViews::default();
        if selected.is_empty() {
            for id in self.retained_generation_ids()? {
                self.plan_retained_generation(root, &id, &mut views, fence)?;
            }
        } else {
            for id in selected {
                self.plan_retained_generation(root, id, &mut views, fence)?;
            }
        }
        views.candidates.sort_by(|a, b| {
            (&a.file.checksum, &a.file.path).cmp(&(&b.file.checksum, &b.file.path))
        });
        let (local_bytes, shared_bytes) = estimate_view_migration(&views.candidates, fence)?;
        let config = self.path().parent().unwrap().join("rnaa.toml");
        let config = if config.try_exists()? {
            Some(ManifestArtifact::snapshot_checked(
                "MIGRATION_CONFIG",
                &config,
                fence,
            )?)
        } else {
            None
        };
        let fingerprint = crate::util::json_compact_encoding_checked(
            &(
                &views.candidates,
                &views.skipped,
                &views.skipped_files,
                &config,
            ),
            Some(metadata.limits.max_json_bytes),
            fence,
        )?
        .sha256;
        let mut metadata = metadata;
        metadata.memory_bytes = metadata
            .memory_bytes
            .checked_add(VIEW_MEMORY_BYTES)
            .context("migration working memory overflow")?;
        Ok(Plan {
            summary: PlanSummary {
                metadata,
                fingerprint,
                local_bytes,
                shared_bytes,
            },
            views,
        })
    }

    fn retained_generation_ids(&self) -> Result<Vec<String>> {
        self.read_cached_rows(
            "SELECT generation_id FROM artifact_generations
             WHERE project_id=?1 AND state='COMMITTED' ORDER BY generation_id",
            [self.project_id()],
            |row| Ok(row.get(0)?),
        )
    }

    fn plan_retained_generation(
        &self,
        root: &Path,
        id: &str,
        views: &mut PlannedViews,
        fence: &Fence<'_>,
    ) -> Result<()> {
        fence.poll()?;
        if let Some(reason) = retirement_reason(self, id)? {
            self.committed_seal(id)?
                .context("retained generation disappeared")?;
            views.skipped.insert(id.to_owned(), reason.into());
            return Ok(());
        }
        let (seal, mut records, [inventory_sha256, registry_sha256]) = self.read(|conn| {
            catalog::documents(
                conn,
                self.project_id(),
                id,
                metadata_limit(self)?,
                |row, inventory, registry| {
                    let seal = self.decode_seal_row(row)?;
                    let records = self.decode_registered_outputs(&seal, registry, fence)?;
                    Ok((seal, records, [digest(inventory), digest(registry)]))
                },
            )
        })?;
        records.sort_unstable_by(|a, b| a.path.cmp(&b.path));
        let seal_file = self.retained_seal_file(&seal, fence)?;
        let before = views.candidates.len();
        for file in &seal.files {
            fence.poll()?;
            let record = records
                .binary_search_by(|r| r.path.cmp(&file.path))
                .ok()
                .map(|index| &records[index]);
            let Some(role) = catalog::eligible(&seal, record, file)? else {
                continue;
            };
            if let Some(reason) = self.file_trash_view_absence(&seal, file)? {
                views.skipped_files.insert(file.path.clone(), reason.into());
                continue;
            }
            let association = self.read(|conn| {
                catalog::load_matching(
                    conn,
                    self.project_id(),
                    &file.path,
                    Some(id),
                    metadata_limit(self)?,
                    |descriptor| {
                        descriptor.validate_identity(self.project_id())?;
                        if descriptor.inventory_sha256 != inventory_sha256
                            || descriptor.registry_sha256 != registry_sha256
                            || descriptor.file != *file
                            || descriptor.seal_file != seal_file
                            || descriptor.role != role
                            || descriptor.shared_root != root
                        {
                            bail!(
                                "retained-view receipt differs from the current migration candidate"
                            );
                        }
                        Ok(())
                    },
                )
            })?;
            if record
                .and_then(|r| r.shared_path.as_deref())
                .is_some_and(|p| Path::new(p) != catalog::storage_path(root, &file.checksum))
            {
                bail!(
                    "original generation references another shared store; relocate it separately"
                );
            }
            views.candidates.push(Candidate {
                generation: id.to_owned(),
                inventory_sha256: inventory_sha256.clone(),
                registry_sha256: registry_sha256.clone(),
                file: file.clone(),
                seal_file: seal_file.clone(),
                role: role.into(),
                association,
            });
        }
        if views.candidates.len() == before {
            views.skipped.insert(
                id.to_owned(),
                "no eligible present input/reference/numerical files".into(),
            );
        }
        Ok(())
    }

    fn retained_seal_file(&self, seal: &Seal, fence: &Fence<'_>) -> Result<ManifestArtifact> {
        let id = &seal.head.generation_id;
        let checks = &self.ownership_fence(Some(fence));
        let seal_path = seal.head.payload_path.parent().unwrap().join("seal.json");
        let (seal_file, _) = self
            .with_verified_seal(seal, checks, |bytes| {
                let length = bytes.len() as u64;
                ManifestArtifact::from_sha256("RETAINED_SEAL", &seal_path, digest(bytes), length)
            })?
            .ok_or_else(|| {
                Condition::InputChanged.with_message(format_args!(
                    "retained generation fails its original seal/lineage verification: {id}"
                ))
            })?;
        if !seal_file.matches_file_checked(checks)? {
            bail!("retained seal bytes changed during inspection");
        }
        Ok(seal_file)
    }
}

fn estimate_view_migration(candidates: &[Candidate], fence: &Fence<'_>) -> Result<(u64, u64)> {
    let mut unique = BTreeMap::new();
    let mut local_bytes = 16u64 * 1024 * 1024;
    for candidate in candidates {
        let json =
            crate::util::serialize_json_checked(candidate, Some(catalog::MAX_DESCRIPTOR), fence)?;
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
    Ok((local_bytes, shared_bytes))
}

fn selected_ids(ids: &[String]) -> Result<BTreeSet<&str>> {
    let mut selected = BTreeSet::new();
    for id in ids {
        uuid::Uuid::parse_str(id)?;
        if !selected.insert(id.as_str()) {
            bail!("duplicate generation in view migration");
        }
    }
    Ok(selected)
}
