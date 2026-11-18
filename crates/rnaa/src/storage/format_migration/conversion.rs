//! Authenticate, plan and either reuse or publish one original. Only thin
//! fingerprints and plans cross admission boundaries; no scientific rows do.
use super::*;
use rnaa_core::{
    generations::representations::{
        RepresentationMigrationState, RepresentationReadOutcome, RepresentationReadPlan,
        RepresentationReadWait,
    },
    resources::{ResourceConfig, ResourceRequest},
};
use rnaa_stages::format_conversion::{ConversionPlan, TextInspection, projection};

pub(super) fn process<F: Fn() -> Result<()>>(
    phases: &mut Phases<'_, F>,
    entry: &mut Entry,
    shared: Option<&Path>,
    apply: bool,
    policy: &ResourceConfig,
) -> Result<()> {
    let cancel = phases.check;
    let io = phases.io.clone();
    let check = &|| {
        cancel()?;
        io.check_io()
    };
    let candidate = &entry.candidate;
    let root = phases.root.clone();
    let (inspection, digest, generation_directory) = inspect(phases, candidate, &io, check)?;
    let io = io.with_generation(&generation_directory)?;
    let check = &|| {
        cancel()?;
        io.check_io()
    };
    let plan = phases.read(inspection.planning_request()?, |reader, work| {
        let proof = reader.source_proof(
            &candidate.generation_id,
            Path::new(&candidate.original.path),
            check,
        )?;
        if proof_digest(&proof, check)? != digest {
            bail!("migration source authority changed during planning admission");
        }
        inspection.plan(work, &root, check)
    })?;
    entry.conversion = Some(summary(&plan, &digest)?);
    let (existing, state, pending_matches) = existing(phases, candidate, &plan, &digest, check)?;
    entry.pending_operations = state.pending_operations;
    if existing.is_none() && !pending_matches {
        entry.status = "held";
        entry.hold_reason = Some("unfinished_conversion_requires_original_encoder");
        phases.idle()?;
        if apply {
            bail!(
                "unfinished conversion belongs to another encoder; preserve it and recover explicitly"
            );
        }
        return Ok(());
    }
    if let Some(existing) = &existing {
        if let (Some(wanted), Some(actual)) = (shared, existing.shared_root())
            && std::fs::canonicalize(wanted)
                .context("requested store differs from the existing committed store")?
                != actual
        {
            bail!(
                "committed representation belongs to another shared store; relocate it explicitly"
            );
        }
        entry.operation_id = Some(existing.operation_id().into());
        entry.shared = existing.shared_state() == Some("COMMITTED");
        entry.status = "reused";
    } else if apply {
        let operation = phases.write(
            |metadata| {
                metadata.with_publication_work(
                    plan.request_with_io(&io)?,
                    &root,
                    &generation_directory,
                    plan.output_bytes()?,
                )
            },
            |session, work| {
                let source = session.source(
                    &candidate.generation_id,
                    Path::new(&candidate.original.path),
                    check,
                )?;
                if proof_digest(source.proof(), check)? != digest {
                    bail!("migration source authority changed before conversion");
                }
                let conversion = plan.convert_with_io(work, &io, check)?;
                source.validate_migration_publication(&state, &conversion, check)?;
                let published = conversion.publish(&source, check)?;
                Ok(published.operation_id().to_owned())
            },
        )?;
        entry.operation_id = Some(operation);
        entry.status = "converted";
    } else {
        entry.status = "would_convert";
    }
    // Staging, decoded proof, read/maintenance exclusion and full CPU capacity
    // must all be gone before global sharing can wait on its own blob lock.
    drop(existing);
    drop(plan);
    drop(inspection);
    phases.idle()?;
    if apply && let Some(root) = shared {
        share(phases, entry, root, policy, check)?;
    }
    Ok(())
}

enum Verified {
    Ready,
    Busy(RepresentationReadWait),
}
fn existing<F: Fn() -> Result<()>>(
    phases: &mut Phases<'_, F>,
    candidate: &RepresentationMigrationCandidate,
    conversion: &ConversionPlan,
    digest: &str,
    check: &impl Fn() -> Result<()>,
) -> Result<(
    Option<RepresentationReadPlan>,
    RepresentationMigrationState,
    bool,
)> {
    loop {
        let (selection, state, pending_matches) =
            phases.read(ResourceRequest::default(), |reader, _| {
                let proof = reader.source_proof(
                    &candidate.generation_id,
                    Path::new(&candidate.original.path),
                    check,
                )?;
                if proof_digest(&proof, check)? != digest {
                    bail!("migration source changed while selecting a conversion");
                }
                Ok((
                    reader.plan_selection(&candidate.generation_id, &candidate.original, check)?,
                    reader.migration_state(&candidate.generation_id, &candidate.original, check)?,
                    reader.pending_migration_matches(
                        &candidate.generation_id,
                        &candidate.original,
                        &conversion.encoding(),
                        check,
                    )?,
                ))
            })?;
        let Some(selection) = selection else {
            return Ok((None, state, pending_matches));
        };
        if selection.kind() != conversion.kind()
            || selection.rows() != conversion.rows()
            || selection.columns() != conversion.columns()
            || selection.annotated() != conversion.annotated()
            || selection.semantic_sha256() != conversion.semantic_sha256()
        {
            bail!("retained representation differs from freshly verified original values");
        }
        let outcome = phases.read(projection::request(&selection)?, |reader, _| {
            let proof = reader.source_proof(
                &candidate.generation_id,
                Path::new(&candidate.original.path),
                check,
            )?;
            if proof_digest(&proof, check)? != digest {
                bail!("migration source changed during retained verification");
            }
            match reader.select_plan(&selection, check)? {
                RepresentationReadOutcome::Ready(view) => {
                    projection::verify(&view, check)?;
                    Ok(Verified::Ready)
                }
                RepresentationReadOutcome::Busy(key) => Ok(Verified::Busy(key)),
                RepresentationReadOutcome::Unavailable => {
                    bail!("planned representation disappeared")
                }
            }
        })?;
        match outcome {
            Verified::Ready => return Ok((Some(selection), state, pending_matches)),
            Verified::Busy(key) => {
                drop(selection);
                phases.wait_blob(key)?;
            }
        }
    }
}

fn summary(plan: &ConversionPlan, digest: &str) -> Result<Summary> {
    Ok(Summary {
        kind: plan.kind(),
        rows: plan.rows(),
        columns: plan.columns(),
        annotated: plan.annotated(),
        semantic_sha256: plan.semantic_sha256().into(),
        source_proof_sha256: digest.into(),
        maximum_output_bytes: plan.output_bytes()?,
    })
}

/// Share the applied local conversion into the global store.
fn share<F: Fn() -> Result<()>>(
    phases: &mut Phases<'_, F>,
    entry: &mut Entry,
    root: &Path,
    policy: &ResourceConfig,
    check: &impl Fn() -> Result<()>,
) -> Result<()> {
    let operation = entry
        .operation_id
        .as_deref()
        .context("applied conversion has no operation identity")?;
    let shared =
        phases
            .db
            .share_inspected_representation(operation, root, policy, phases.frames, check)?;
    if shared.report().busy {
        bail!("format migration sharing is busy; local conversion retained, retry");
    }
    if shared.report().representation.is_none() {
        bail!("sharing completed without a representation witness");
    }
    entry.shared = true;
    entry.status = "shared";
    Ok(())
}

/// Authenticate the original and inspect its text, returning the inspection,
/// the source-proof digest and the generation's container directory.
fn inspect<F: Fn() -> Result<()>>(
    phases: &mut Phases<'_, F>,
    candidate: &RepresentationMigrationCandidate,
    io: &rnaa_stages::format_conversion::ConversionIo,
    check: &impl Fn() -> Result<()>,
) -> Result<(TextInspection, String, PathBuf)> {
    phases.read(
        TextInspection::request_with_io(&candidate.original, io)?,
        |reader, work| {
            let proof = reader.source_proof(
                &candidate.generation_id,
                Path::new(&candidate.original.path),
                check,
            )?;
            if proof.input() != &candidate.original {
                bail!("migration original changed after discovery");
            }
            let inspection = TextInspection::capture_with_io(
                proof.input(),
                layout(proof.layout()),
                work,
                io,
                check,
            )?;
            let directory = proof
                .generation()
                .payload_path
                .parent()
                .context("generation container missing")?
                .to_path_buf();
            Ok((inspection, proof_digest(&proof, check)?, directory))
        },
    )
}
