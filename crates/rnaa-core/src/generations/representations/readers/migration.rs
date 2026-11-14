//! Thin migration discovery under real read exclusion and a complete allowance.
//! Entries describe originals; publication still needs a maintenance source.
use super::*;
use std::collections::{BTreeMap, BTreeSet};

struct FrameBudget(u64);
impl FrameBudget {
    fn charge(&mut self, bytes: u64) -> rusqlite::Result<()> {
        self.0 = self.0.checked_sub(bytes).ok_or_else(|| {
            rusqlite::Error::ToSqlConversionFailure(Box::new(std::io::Error::other(
                "migration discovery frames exceed the admitted catalog bound; retry",
            )))
        })?;
        Ok(())
    }
    fn entry(&mut self, generation: &str, file: &ManifestArtifact) -> Result<()> {
        let strings = [
            generation,
            &file.kind,
            &file.path,
            &file.checksum_type,
            &file.checksum,
        ];
        let bytes = strings.iter().try_fold(4096_u64, |total, text| {
            (text.len() as u64)
                .checked_mul(4)
                .and_then(|n| total.checked_add(n))
                .context("migration frame size overflow")
        })?;
        self.charge(bytes)?;
        Ok(())
    }
}

#[derive(Debug, Clone, Serialize)]
pub struct RepresentationMigrationCandidate {
    pub generation_id: String,
    pub original: ManifestArtifact,
    /// Unsupported originals remain visible without acquiring a scientific role.
    pub skip_reason: Option<String>,
}

#[derive(Debug, Serialize)]
pub struct RepresentationMigrationCatalog {
    pub entries: Vec<RepresentationMigrationCandidate>,
    pub skipped_generations: BTreeMap<String, String>,
}

/// A non-authorizing point-in-time fence. Fresh exclusive maintenance must
/// validate it before adding an operation after the read/admission gap.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct RepresentationMigrationState {
    pub catalog_sha256: String,
    pub pending_operations: usize,
}

fn local_rows(
    db: &Database,
    proof: &RepresentationSourceProof,
) -> Result<Vec<catalog::Association>> {
    db.read(|conn| {
        if !catalog::table_exists(conn)? {
            return Ok(Vec::new());
        }
        Ok(catalog::generation_rows(
            conn,
            db.path(),
            db.project_id(),
            &proof.head.generation_id,
            db.inspection_limits
                .context("migration metadata allowance missing")?
                .max_json_bytes
                .try_into()?,
        )?
        .into_iter()
        .filter(|row| row.descriptor.source.source.path == proof.source.path)
        .collect())
    })
}
fn local_state(
    db: &Database,
    proof: &RepresentationSourceProof,
    check: &impl Fn() -> Result<()>,
) -> Result<RepresentationMigrationState> {
    let rows = local_rows(db, proof)?;
    for row in &rows {
        check()?;
        if row.descriptor.source != *proof {
            bail!("migration operation source authority changed");
        }
    }
    Ok(RepresentationMigrationState {
        catalog_sha256: catalog::digest(crate::util::serialize_json_checked(
            &rows,
            Some(catalog::MAX_CATALOG as u64),
            check,
        )?),
        pending_operations: rows.iter().filter(|row| row.state != "COMMITTED").count(),
    })
}

impl RepresentationSource<'_> {
    /// Fence competing publications and refuse to abandon another encoder's
    /// unfinished intent. A matching live codec may resume its original prefix.
    pub fn validate_migration_publication(
        &self,
        expected: &RepresentationMigrationState,
        codec: &impl VerifiedRepresentation,
        check: &impl Fn() -> Result<()>,
    ) -> Result<()> {
        self.verify(check)?;
        if local_state(&self.session.db, &self.proof, check)? != *expected {
            bail!("migration operations changed during admission; retry before publishing");
        }
        let executable = ManifestArtifact::snapshot_checked(
            "REPRESENTATION_CONVERTER_EXECUTABLE",
            &std::env::current_exe()?,
            check,
        )?;
        let key = catalog::encoder_key(codec.receipt(), &executable)?;
        if local_rows(&self.session.db, &self.proof)?
            .iter()
            .any(|row| row.state != "COMMITTED" && row.descriptor.encoder_key != key)
        {
            bail!(
                "unfinished conversion belongs to another encoder; preserve it and recover explicitly"
            );
        }
        check()
    }
}

impl Database {
    /// Scalar bounds for all discovery/report frames precede JSON decoding.
    /// Callers combine this with representation_metadata_plan().with_work().
    pub fn representation_migration_work(&self) -> Result<ResourceRequest> {
        let encoded: i64 = self.read(|conn| {
            conn.query_row(
                "SELECT COALESCE(SUM(1024+octet_length(generation_id)+COALESCE(octet_length(inventory_json),0)+COALESCE(octet_length(artifacts_json),0)),0) FROM artifact_generations WHERE project_id=?1 AND state='COMMITTED'",
                [self.project_id()],
                |row| row.get(0),
            ).map_err(Into::into)
        })?;
        Ok(ResourceRequest {
            cpu_threads: 1,
            memory_bytes: u64::try_from(encoded)?
                .checked_mul(128)
                .and_then(|bytes| bytes.checked_add(64 * 1024))
                .context("representation migration discovery memory overflow")?,
            disks: vec![crate::resources::DiskRequest {
                path: self
                    .path()
                    .parent()
                    .context("migration catalog root missing")?
                    .into(),
                bytes: 64 * 1024,
            }],
        })
    }
}

impl RepresentationReadSession {
    /// Diagnose compatibility under the existing metadata allowance. Only a
    /// boolean escapes; no descriptor collection is retained across admission.
    pub fn pending_migration_matches(
        &self,
        generation: &str,
        original: &ManifestArtifact,
        encoding: &RepresentationEncoding<'_>,
        check: &impl Fn() -> Result<()>,
    ) -> Result<bool> {
        let proof = self.source_proof(generation, Path::new(&original.path), check)?;
        if proof.input() != original || encoding.source != original {
            bail!("pending migration original differs from planned source");
        }
        let rows = local_rows(&self.db, &proof)?;
        if !rows.iter().any(|row| row.state != "COMMITTED") {
            return Ok(true);
        }
        let executable = ManifestArtifact::snapshot_checked(
            "REPRESENTATION_CONVERTER_EXECUTABLE",
            &std::env::current_exe()?,
            check,
        )?;
        let key = encoding.key(&executable)?;
        for row in rows {
            check()?;
            if row.descriptor.source != proof {
                bail!("pending migration source authority changed");
            }
            if row.state != "COMMITTED" && row.descriptor.encoder_key != key {
                return Ok(false);
            }
        }
        Ok(true)
    }
    pub fn migration_state(
        &self,
        generation: &str,
        original: &ManifestArtifact,
        check: &impl Fn() -> Result<()>,
    ) -> Result<RepresentationMigrationState> {
        let proof = self.source_proof(generation, Path::new(&original.path), check)?;
        if proof.input() != original {
            bail!("migration original differs from its source proof");
        }
        local_state(&self.db, &proof, check)
    }
    /// Discover the selected sealed history without publishing, repairing or
    /// opening a shared store. Unsupported/unregistered files stay explicit.
    pub fn migration_catalog(
        &self,
        generations: &[String],
        check: &impl Fn() -> Result<()>,
    ) -> Result<RepresentationMigrationCatalog> {
        check()?;
        let request = self.db.representation_migration_work()?;
        self.work_for(request.clone())?;
        let mut frames = FrameBudget(request.memory_bytes);
        let ids = self.db.read(|conn| {
            let mut budget = self.db.inspection_budget();
            let mut query = conn.prepare("SELECT generation_id FROM artifact_generations WHERE project_id=?1 AND state='COMMITTED' ORDER BY generation_id")?;
            Ok(query.query_map([self.db.project_id()], |row| {
                budget.charge(row)?;
                let text = row.get_ref(0)?.as_str().map_err(|_| rusqlite::Error::InvalidQuery)?;
                let amount = (text.len() as u64).checked_mul(4).and_then(|n| n.checked_add(1024)).ok_or(rusqlite::Error::InvalidQuery)?;
                frames.charge(amount)?;
                self.db.inspection_text(row, 0)
            })?.collect::<std::result::Result<Vec<_>, _>>()?)
        })?;
        if generations.len() > ids.len() {
            bail!("format migration selected more generations than the committed catalog contains");
        }
        // Per-ID charging above includes the borrowed membership index.
        let known: BTreeSet<_> = ids.iter().map(String::as_str).collect();
        let mut selected = BTreeSet::new();
        for id in generations {
            uuid::Uuid::parse_str(id)?;
            if !selected.insert(id.as_str()) {
                bail!("duplicate format migration generation selection");
            }
            if !known.contains(id.as_str()) {
                bail!("format migration selection is not a committed generation: {id}");
            }
        }
        drop(known);
        let mut report = RepresentationMigrationCatalog {
            entries: Vec::new(),
            skipped_generations: BTreeMap::new(),
        };
        for id in ids {
            check()?;
            uuid::Uuid::parse_str(&id)?;
            if !selected.is_empty() && !selected.contains(id.as_str()) {
                continue;
            }
            if self.db.generation_retired(&id)? {
                frames.charge(4096)?;
                report
                    .skipped_generations
                    .insert(id, "retired_or_purged_generation".into());
                continue;
            }
            let Some(seal) = self.db.committed_seal(&id)? else {
                frames.charge(4096)?;
                report
                    .skipped_generations
                    .insert(id, "unsealed_generation_requires_separate_adoption".into());
                continue;
            };
            if !matches!(
                seal.head.output_group,
                OutputGroup::Quant | OutputGroup::De | OutputGroup::Corr
            ) {
                frames.charge(4096)?;
                report
                    .skipped_generations
                    .insert(id, "not_a_numerical_generation".into());
                continue;
            }
            if !self.db.verify_seal_checked(&seal, check)? {
                bail!("format migration generation failed original scientific verification: {id}");
            }
            let registered = self.db.generation_output_artifacts(&seal.head)?;
            frames.charge(
                (registered.len() as u64)
                    .checked_mul(128)
                    .context("migration path index overflow")?,
            )?;
            let registered_paths: BTreeSet<_> =
                registered.iter().map(|file| file.path.as_str()).collect();
            for original in &registered {
                check()?;
                frames.entry(&id, original)?;
                report.entries.push(RepresentationMigrationCandidate {
                    generation_id: id.clone(),
                    original: original.clone(),
                    skip_reason: skip_reason(original).map(str::to_owned),
                });
            }
            for original in seal.files {
                if !registered_paths.contains(original.path.as_str()) {
                    check()?;
                    frames.entry(&id, &original)?;
                    report.entries.push(RepresentationMigrationCandidate {
                        generation_id: id.clone(),
                        original,
                        skip_reason: Some(
                            "sealed_unregistered_file_requires_separate_authority".into(),
                        ),
                    });
                }
            }
        }
        // Each frame was charged before allocation; growth still asks the caller
        // to replan rather than presenting an incomplete point-in-time preview.
        if self.db.representation_migration_work()? != request {
            bail!("representation migration catalog changed during discovery; retry");
        }
        check()?;
        Ok(report)
    }
}

fn skip_reason(file: &ManifestArtifact) -> Option<&'static str> {
    if ConversionKind::for_input(file).is_ok() {
        return None;
    }
    let extension = Path::new(&file.path).extension().and_then(|s| s.to_str());
    match extension {
        Some("rds" | "Rds" | "RDS") => Some("legacy_rds_decoder_not_available"),
        Some("h5" | "hdf5") => Some("existing_hdf5_original_not_a_text_conversion"),
        _ => Some("original_role_or_exchange_format_not_supported"),
    }
}
