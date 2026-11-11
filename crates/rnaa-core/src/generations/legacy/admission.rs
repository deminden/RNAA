//! Two-phase maintenance admission without holding exclusion while waiting.
use super::*;
use crate::{
    generations::GenerationMetadataPlan,
    resources::{
        DiskRequest, ExecutionResources, ReservationOwner, ResourceConfig, ResourceRequest,
        ResourceReservation,
    },
};
use std::io::{BufWriter, Write};

pub struct AdmittedLineageImport {
    report: LineageImportReport,
    _reservation: Option<ResourceReservation>,
}
impl AdmittedLineageImport {
    pub fn report(&self) -> &LineageImportReport {
        &self.report
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct CatalogPlan {
    encoded: u64,
    generations: u64,
    metadata: GenerationMetadataPlan,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Workload {
    metadata: GenerationMetadataPlan,
    output_bytes: u64,
}

impl Database {
    fn lineage_catalog_plan(&self) -> Result<CatalogPlan> {
        let (count, bytes): (i64, i64) = self.read(|connection| {
            Ok(connection.query_row(
                "SELECT COUNT(*), COALESCE(SUM(128 +
                length(CAST(COALESCE(g.inventory_json,'') AS BLOB)) +
                length(CAST(COALESCE(g.artifacts_json,'') AS BLOB)) +
                length(CAST(COALESCE(i.descriptor_json,'') AS BLOB))),0)
                FROM artifact_generations g LEFT JOIN generation_lineage_imports i
                ON i.project_id=g.project_id AND i.generation_id=g.generation_id
                WHERE g.project_id=?1 AND g.state='COMMITTED'",
                [self.project_id()],
                |row| Ok((row.get(0)?, row.get(1)?)),
            )?)
        })?;
        let encoded = bytes.try_into().context("invalid lineage catalog size")?;
        Ok(CatalogPlan {
            encoded,
            generations: count.try_into().context("invalid generation count")?,
            metadata: GenerationMetadataPlan::from_encoded(encoded)?,
        })
    }

    pub(super) fn lineage_import_ids(&self) -> Result<Vec<String>> {
        self.read(|connection| {
            let mut query = connection.prepare("SELECT generation_id FROM artifact_generations WHERE project_id=?1 AND state='COMMITTED' ORDER BY generation_id")?;
            let mut budget = self.inspection_budget();
            Ok(query.query_map([self.project_id()], |row| { budget.charge(row)?; row.get(0) })?
                .collect::<std::result::Result<Vec<_>,_>>()?)
        })
    }

    fn lineage_workload(
        &self,
        catalog: CatalogPlan,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Workload> {
        let mut manifests = 0_u64;
        for id in self.lineage_import_ids()? {
            check()?;
            let seal = self
                .committed_seal(&id)?
                .context("generation disappeared during lineage planning")?;
            let imported: bool = self.read(|connection| Ok(connection.query_row(
                "SELECT EXISTS(SELECT 1 FROM generation_lineage_imports WHERE generation_id=?1 AND project_id=?2)",
                params![id,self.project_id()], |row| row.get(0))?))?;
            if seal.lineage_version != 0 || imported || self.generation_retired(&id)? {
                continue;
            }
            let (_, registry) = self.legacy_catalog_documents(&id)?;
            let Ok(records) = serde_json::from_str::<Vec<ArtifactRecord>>(&registry) else {
                // Execution will report this generation held before evidence IO.
                continue;
            };
            for record in records
                .iter()
                .filter(|record| record.kind == ArtifactKind::Manifest)
            {
                let Some(file) = seal.files.iter().find(|file| {
                    file.path == record.path
                        && file.checksum == record.checksum
                        && file.bytes == record.bytes
                }) else {
                    // Preserve partial-import diagnostics: stop at the same
                    // unregistered manifest execution will refuse to consume.
                    break;
                };
                manifests = manifests
                    .checked_add(file.bytes)
                    .context("legacy manifest total overflow")?;
            }
        }
        let encoded = manifests
            .checked_mul(2)
            .and_then(|n| catalog.encoded.checked_add(n))
            .context("lineage evidence estimate overflow")?;
        let output_bytes = encoded
            .checked_mul(16)
            .and_then(|n| {
                catalog
                    .generations
                    .checked_mul(64 * 1024)
                    .and_then(|entries| n.checked_add(entries))
            })
            .and_then(|n| n.checked_add(4 * 1024 * 1024))
            .context("lineage receipt estimate overflow")?;
        Ok(Workload {
            metadata: GenerationMetadataPlan::from_encoded(encoded)?,
            output_bytes,
        })
    }

    /// The returned wrapper keeps report memory admitted until the caller drops it.
    pub fn import_generation_lineage_with_resources(
        &self,
        apply: bool,
        config: &ResourceConfig,
        check: &impl Fn() -> Result<()>,
    ) -> Result<AdmittedLineageImport> {
        let busy = || AdmittedLineageImport {
            report: LineageImportReport::empty(apply, true),
            _reservation: None,
        };
        check()?;
        let Some(lock) = super::super::pins::maintenance_lock(self)? else {
            return Ok(busy());
        };
        let catalog = self.lineage_catalog_plan()?;
        drop(lock);
        let resources = ExecutionResources::open(
            config,
            ReservationOwner {
                project_root: fs::canonicalize(
                    self.path().parent().context("project root missing")?,
                )?,
                attempt_id: uuid::Uuid::new_v4().to_string(),
                stage: "lineage_import".into(),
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
        if self.lineage_catalog_plan()? != catalog {
            bail!("lineage catalog changed during admission; retry");
        }
        let mut bounded = self.with_inspection_limits(catalog.metadata.limits)?;
        bounded.generation_maintenance = true;
        let workload = bounded.lineage_workload(catalog, check)?;
        drop(bounded);
        drop(lock);
        drop(inspected);
        let mut reservation = resources.reserve(
            "compute",
            ResourceRequest {
                cpu_threads: 1,
                memory_bytes: workload.metadata.memory_bytes,
                disks: if apply {
                    vec![DiskRequest {
                        path: self.path().parent().unwrap().join(".rnaa_support"),
                        bytes: workload.output_bytes,
                    }]
                } else {
                    vec![]
                },
            },
            check,
        )?;
        let Some(_lock) = super::super::pins::maintenance_lock(self)? else {
            return Ok(busy());
        };
        if self.lineage_catalog_plan()? != catalog {
            bail!("lineage catalog changed during admission; retry");
        }
        let mut bounded = self.with_inspection_limits(workload.metadata.limits)?;
        bounded.generation_maintenance = true;
        if bounded.lineage_workload(catalog, check)? != workload {
            bail!("lineage evidence plan changed during admission; retry");
        }
        let report = bounded.execute_lineage_import(
            apply,
            check,
            Some(workload.output_bytes),
            Some(workload.metadata.memory_bytes),
        )?;
        let report_bytes = report_memory(&report)?;
        // A reduction never waits while holding the maintenance lock. If another
        // owner's stricter policy refuses it, the existing larger claim is kept.
        if let Err(error) = reservation.try_resize(ResourceRequest {
            cpu_threads: 0,
            memory_bytes: report_bytes,
            disks: vec![],
        }) {
            tracing::warn!(%error,"lineage report retains its original resource claim after resize failure");
        }
        Ok(AdmittedLineageImport {
            report,
            _reservation: Some(reservation),
        })
    }
}

pub(super) fn report_memory(report: &LineageImportReport) -> Result<u64> {
    struct Counter(u64);
    impl Write for Counter {
        fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
            self.0 = self
                .0
                .checked_add(bytes.len() as u64)
                .ok_or_else(|| std::io::Error::other("report size overflow"))?;
            Ok(bytes.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    let mut count = Counter(0);
    serde_json::to_writer(&mut count, report)?;
    // Applying changes "import" to "imported". Budget this before committing.
    let pending = report
        .entries
        .iter()
        .filter(|entry| entry.action == "import")
        .count() as u64;
    count
        .0
        .checked_add(pending.checked_mul(2).context("report size overflow")?)
        .and_then(|n| n.checked_mul(32))
        .and_then(|n| n.checked_add(1024 * 1024))
        .context("lineage report memory estimate overflow")
}

pub(super) fn write_receipt(
    path: &Path,
    plan: &ImportedLineage,
    remaining: &mut u64,
    check: &impl Fn() -> Result<()>,
) -> Result<()> {
    struct Budget<'a, W, F> {
        inner: W,
        remaining: &'a mut u64,
        check: &'a F,
        unchecked: usize,
    }
    impl<W: Write, F: Fn() -> Result<()>> Write for Budget<'_, W, F> {
        fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
            if self.unchecked >= 1024 * 1024 {
                (self.check)().map_err(|error| std::io::Error::other(format!("{error:#}")))?;
                self.unchecked = 0;
            }
            if bytes.is_empty() {
                return Ok(0);
            }
            let limit = bytes
                .len()
                .min(64 * 1024)
                .min((*self.remaining).min(usize::MAX as u64) as usize);
            if limit == 0 {
                return Err(std::io::Error::other(
                    "lineage receipts exceeded admitted output bytes",
                ));
            }
            let count = self.inner.write(&bytes[..limit])?;
            *self.remaining -= count as u64;
            self.unchecked += count;
            Ok(count)
        }
        fn flush(&mut self) -> std::io::Result<()> {
            self.inner.flush()
        }
    }
    crate::util::publish_file(path, |staged| {
        let mut output = Budget {
            inner: BufWriter::new(fs::File::create(staged)?),
            remaining,
            check,
            unchecked: 1024 * 1024,
        };
        serde_json::to_writer_pretty(&mut output, plan)?;
        output.flush()?;
        check()
    })
}
