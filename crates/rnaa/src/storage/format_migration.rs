//! Explicit retained-format maintenance. Preview authenticates originals and
//! existing authority; apply adds conversions without changing scientific fits.
mod admission;
mod conversion;
use super::maintenance_signals as signals;
use admission::Phases;
use anyhow::{Context, Result, bail};
use rnaa_core::{
    Database,
    generations::representations::{ConversionKind, RepresentationMigrationCandidate},
    resources::{ExecutionResources, ReservationOwner},
};
use serde::Serialize;
use std::{
    collections::BTreeMap,
    path::{Path, PathBuf},
};

#[derive(Serialize)]
struct Entry {
    #[serde(flatten)]
    candidate: RepresentationMigrationCandidate,
    status: &'static str,
    conversion: Option<Summary>,
    operation_id: Option<String>,
    shared: bool,
    pending_operations: usize,
    failed: bool,
    hold_reason: Option<&'static str>,
}
#[derive(Serialize)]
struct Summary {
    kind: ConversionKind,
    rows: u64,
    columns: u64,
    annotated: bool,
    semantic_sha256: String,
    source_proof_sha256: String,
    maximum_output_bytes: u64,
}
#[derive(Serialize)]
struct Report {
    schema_version: u32,
    applied: bool,
    complete: bool,
    originals_preserved: bool,
    entries: Vec<Entry>,
    skipped_generations: BTreeMap<String, String>,
    error: Option<String>,
}

pub(super) fn run(
    project: &Path,
    shared: Option<PathBuf>,
    apply: bool,
    generations: &[String],
) -> Result<()> {
    let signals = signals::Signals::install()?;
    let check = || signals.check();
    let mut report = Report {
        schema_version: 1,
        applied: apply,
        complete: false,
        originals_preserved: true,
        entries: vec![],
        skipped_generations: BTreeMap::new(),
        error: None,
    };
    // The owner stays alive while JSON is rendered, including on partial failure.
    let mut owner = None;
    let result = (|| {
        check()?;
        let db = Database::open_representation_inspection(project)?;
        let root = db
            .path()
            .parent()
            .context("format migration root missing")?
            .to_path_buf();
        let config = db.maintenance_config(&check)?;
        let shared = shared
            .or_else(|| super::resolve_shared_root_value(&config.shared_root, &root))
            .map(|p| if p.is_absolute() { p } else { root.join(p) });
        if shared
            .as_ref()
            .is_some_and(|p| p.as_os_str().len() > 16 * 1024)
        {
            bail!("format migration shared root exceeds its path envelope");
        }
        let policy = config.resources;
        drop(config.shared_root);
        let path_bytes = root.as_os_str().len() as u64
            + shared.as_ref().map_or(0, |p| p.as_os_str().len() as u64)
            + policy.pool_root.len() as u64;
        let selected_bytes = generations.iter().try_fold(0_u64, |sum, id| {
            uuid::Uuid::parse_str(id)?;
            sum.checked_add(id.len() as u64)
                .context("generation selection size overflow")
        })?;
        let common_frames = path_bytes
            .checked_add(selected_bytes)
            .and_then(|n| n.checked_mul(128))
            .and_then(|n| n.checked_add(64 * 1024))
            .context("format migration frame memory overflow")?;
        let resources = ExecutionResources::open(
            &policy,
            ReservationOwner {
                project_root: root.clone(),
                attempt_id: uuid::Uuid::new_v4().to_string(),
                stage: "format_migration".into(),
                run_accession: None,
            },
        )?;
        owner = Some(Phases::new(db, resources, common_frames, &check)?);
        let phases = owner.as_mut().unwrap();
        let discovery = phases.db.representation_migration_work()?;
        let catalog = phases.read(discovery.clone(), |reader, _| {
            reader.migration_catalog(generations, &check)
        })?;
        let encoded = rnaa_core::util::serialize_json_checked(
            &catalog,
            Some(discovery.memory_bytes / 16),
            &check,
        )?;
        let frames = (encoded.len() as u64)
            .checked_mul(32)
            .and_then(|n| n.checked_add((catalog.entries.len() as u64).checked_mul(2048)?))
            .and_then(|n| n.checked_add(common_frames))
            .context("format migration report memory overflow")?;
        drop(encoded);
        report.skipped_generations = catalog.skipped_generations;
        report.entries = catalog
            .entries
            .into_iter()
            .map(|candidate| Entry {
                status: if candidate.skip_reason.is_some() {
                    "skipped"
                } else {
                    "pending"
                },
                candidate,
                conversion: None,
                operation_id: None,
                shared: false,
                pending_operations: 0,
                failed: false,
                hold_reason: None,
            })
            .collect();
        phases.retain(frames)?;
        for entry in &mut report.entries {
            check()?;
            if entry.candidate.skip_reason.is_none()
                && let Err(error) =
                    conversion::process(phases, entry, shared.as_deref(), apply, &policy)
            {
                entry.failed = true;
                return Err(error);
            }
        }
        phases.idle()?;
        report.complete = true;
        Ok(())
    })();
    if let Err(error) = &result {
        report.error = Some(format!("{error:#}"));
    }
    println!("{}", serde_json::to_string_pretty(&report)?);
    drop(owner);
    result
}

fn proof_digest(
    proof: &rnaa_core::generations::representations::RepresentationSourceProof,
    check: &impl Fn() -> Result<()>,
) -> Result<String> {
    use sha2::{Digest, Sha256};
    Ok(hex::encode(Sha256::digest(
        rnaa_core::util::serialize_json_checked(proof, Some(4 * 1024 * 1024), check)?,
    )))
}

fn layout(
    layout: rnaa_core::generations::representations::RepresentationTextLayout,
) -> rnaa_stages::format_conversion::TextLayout {
    use rnaa_core::generations::representations::RepresentationTextLayout;
    match layout {
        RepresentationTextLayout::Plain => rnaa_stages::format_conversion::TextLayout::Plain,
        RepresentationTextLayout::GeneAnnotations => {
            rnaa_stages::format_conversion::TextLayout::GeneAnnotations
        }
    }
}
