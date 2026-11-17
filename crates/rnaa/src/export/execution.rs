//! Write a fully admitted frozen export. All shared pins are acquired without
//! blocking before any export directory is created.
use super::*;
use rnaa_core::generations::representations::{
    RepresentationReadOutcome, RepresentationReadSession, RepresentationReadWait,
};
use std::collections::BTreeMap;
pub(super) enum Outcome {
    Published(PathBuf),
    Busy(RepresentationReadWait),
}
pub(super) fn write_plan(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    request: &Request<'_>,
    attempt: &str,
    plan: inspection::Plan,
    reader: Option<&RepresentationReadSession>,
) -> Result<Outcome> {
    // Every callback still queries current ownership/cancellation/expiry. Reuse
    // the admitted connection rather than reopening the whole catalog per cell.
    // This scope ends on Busy too, before the caller releases work and waits.
    let scoped = db.with_job_check_session()?;
    let db = &scoped;
    let check = || db.check_job();
    let mut views = BTreeMap::new();
    if let Some(reader) = reader {
        let mut choices = plan.representations.values().collect::<Vec<_>>();
        choices.sort_by(|a, b| {
            (&a.physical().checksum, &a.original().path)
                .cmp(&(&b.physical().checksum, &b.original().path))
        });
        for choice in choices {
            match reader.select_plan(choice, &check)? {
                RepresentationReadOutcome::Ready(view) => {
                    views.insert(choice.original().path.clone(), view);
                }
                RepresentationReadOutcome::Busy(wait) => return Ok(Outcome::Busy(wait)),
                RepresentationReadOutcome::Unavailable => {
                    bail!("planned representation disappeared before export")
                }
            }
        }
    } else if !plan.representations.is_empty() {
        bail!("planned converted export lost its reader allowance");
    }
    let inspection::Plan {
        heads,
        validation_heads,
        files,
        representations,
        cohort_guard,
        admission_guard,
        survey_proof,
        manifest_limit,
        summary_limit,
        external_matrix_bytes,
        samplesheet_bytes,
        ..
    } = plan;
    let design_guard = if request.require_current_design {
        Some(design::Guard::capture(
            crate::context::StageCtx::new(paths, db, config),
            &validation_heads,
            &files,
            admission_guard
                .as_ref()
                .context("design guard requires current admission")?
                .eligible(),
            external_matrix_bytes,
            samplesheet_bytes.context("design validation requires an admitted samplesheet")?,
        )?)
    } else {
        None
    };
    let request_guard = if request.require_current {
        Some(request_guard::Guard::capture(
            paths,
            db,
            config,
            &validation_heads,
            admission_guard
                .as_ref()
                .context("request guard requires admission")?,
            design_guard
                .as_ref()
                .context("request guard requires design validation")?,
        )?)
    } else {
        None
    };
    if paths
        .exports_dir
        .symlink_metadata()
        .is_ok_and(|m| !m.is_dir() || m.file_type().is_symlink())
    {
        bail!("export directory must be a real directory");
    }
    fs::create_dir_all(&paths.exports_dir)?;
    let staged = tempfile::Builder::new()
        .prefix(&format!(".rnaa-{}-{attempt}-", request.stage))
        .tempdir_in(&paths.exports_dir)?;
    recovery::register(db, request.stage, staged.path())?;
    let mut entries = Vec::new();
    for (head, source, provenance) in files {
        check()?;
        let name = Path::new(&source.path)
            .file_name()
            .context("export source has no filename")?
            .to_str()
            .context("export filename is not UTF-8")?;
        let folder = if head.output_group == OutputGroup::Quant {
            // A generation ID is a validated UUID, unlike arbitrary run labels.
            if provenance {
                format!("provenance/quant/{}", head.generation_id)
            } else {
                format!("quant/{}", head.generation_id)
            }
        } else if provenance {
            format!("provenance/{}", head.output_group.as_str())
        } else {
            head.output_group.as_str().into()
        };
        let projections: &[publication::Projection] = if provenance {
            &[publication::Projection::Provenance]
        } else if rnaa_stages::analysis_tables::annotated_projection(&source) {
            &[
                publication::Projection::Plain,
                publication::Projection::Annotated,
            ]
        } else {
            &[publication::Projection::Plain]
        };
        for &projection in projections {
            check()?;
            let name = if provenance {
                name.to_string()
            } else {
                let stem = name
                    .strip_suffix(".tsv")
                    .or_else(|| name.strip_suffix(".h5"))
                    .context("expected table output")?;
                let annotation = if matches!(projection, publication::Projection::Annotated) {
                    "_annotated"
                } else {
                    ""
                };
                format!("{stem}{annotation}.{}", request.format)
            };
            let relative = Path::new(&folder).join(name);
            let target = staged.path().join(&relative);
            fs::create_dir_all(target.parent().context("export path has no parent")?)?;
            let limit =
                publication::planned_output_limit(&source, representations.get(&source.path))?;
            let (rows, columns) = if let Some(view) = views.get(&source.path) {
                publication::write_converted(view, &target, request.delimiter, limit, &check)?
            } else {
                publication::write(
                    &source,
                    &target,
                    request.delimiter,
                    projection,
                    limit,
                    &check,
                )?
            };
            let output = ManifestArtifact::snapshot("EXPORT", &target)?;
            entries.push(Entry {
                generation_id: head.generation_id.clone(),
                source: source.clone(),
                representation: representations.get(&source.path).map(|p| p.provenance()),
                output: relative.to_string_lossy().into_owned(),
                output_sha256: output.checksum,
                output_bytes: output.bytes,
                rows,
                columns,
            });
        }
    }

    if let Mode::Survey { stratify } = request.mode {
        let metadata_source = entries
            .iter()
            .find(|entry| {
                entry.source.kind == "SAMPLESHEET" && entry.output == "de/sample_metadata.tsv"
            })
            .context("survey metadata output missing")?
            .source
            .clone();
        let proof = survey_proof
            .as_ref()
            .context("missing survey compatibility proof")?;
        let summary = survey::summarize(
            staged.path(),
            &entries,
            stratify,
            &proof.design_contract,
            &check,
        )?;
        let output_path = staged.path().join("metadata_summary.json");
        publication::write_json(
            &output_path,
            &summary,
            summary_limit.context("missing survey output limit")?,
            &check,
        )?;
        let output = ManifestArtifact::snapshot("SURVEY_SUMMARY", &output_path)?;
        entries.push(Entry {
            generation_id: heads
                .iter()
                .find(|head| head.output_group == OutputGroup::De)
                .context("missing analysis head")?
                .generation_id
                .clone(),
            source: metadata_source,
            representation: None,
            output: "metadata_summary.json".into(),
            output_sha256: output.checksum,
            output_bytes: output.bytes,
            rows: None,
            columns: None,
        });
    }
    for view in views.values() {
        view.verify(&check)?;
    }
    for head in &validation_heads {
        check()?;
        if db
            .generation_head(head.output_group, &head.subject)?
            .as_ref()
            != Some(head)
            || !db.verify_generation_head(head)?
        {
            bail!("source generation changed during export; retry");
        }
    }
    if let Some(guard) = &cohort_guard {
        guard.verify(paths, db, config)?;
    }
    if let Some(guard) = &admission_guard {
        guard.verify_current(db, config)?;
    }
    if let Some(guard) = &design_guard {
        guard.verify_current(paths, db, config)?;
    }
    if let Some(guard) = &request_guard {
        guard.verify_current(
            paths,
            db,
            config,
            admission_guard
                .as_ref()
                .context("missing admission guard")?,
            design_guard.as_ref().context("missing design guard")?,
        )?;
    }
    let selection_scope = if request.require_current {
        "selected and required DE scientific requests reconstructed against current supported inputs; external files are not locked"
    } else {
        "sealed selected generations; current scientific settings are not revalidated"
    };
    let manifest = serde_json::json!({"schema_version":1,"project_id":db.project_id(),"attempt_id":attempt,"format":request.format,"kind":request.stage,
        "selection":selection_scope, "survey_compatibility":survey_proof,
        "current_cohort_validation":cohort_guard.as_ref().map(|guard| serde_json::json!({"membership_sha256":guard.digest(),"algorithm":"active_cohort_v2","full_freshness":false})),
        "current_admission_validation":admission_guard.as_ref().map(|guard| guard.proof()),
        "current_design_validation":design_guard.as_ref().map(|guard| guard.proof()),
        "current_request_validation":request_guard.as_ref().map(|guard| guard.proof()),
        "generations":heads,"files":entries});
    publication::write_json(
        &staged.path().join(if request.stage == "survey" {
            "survey-manifest.json"
        } else {
            "export-manifest.json"
        }),
        &manifest,
        manifest_limit,
        &check,
    )?;
    check()?;
    let id = staged
        .path()
        .file_name()
        .context("temporary export has no name")?
        .to_string_lossy()
        .trim_start_matches('.')
        .to_string();
    let destination = paths.exports_dir.join(id);
    publication::publish(db, staged.path(), &destination, |transaction| {
        if let Some(guard) = &cohort_guard {
            guard.verify(paths, transaction, config)?;
        }
        if let Some(guard) = &admission_guard {
            guard.verify_catalog(transaction, config)?;
        }
        if let Some(guard) = &design_guard {
            guard.verify_catalog(transaction, config)?;
        }
        if let Some(guard) = &request_guard {
            guard.verify_catalog(transaction, config)?;
        }
        transaction.mark_export_published()?;
        transaction.complete_owned_job(JobOutcome::Succeeded, None)
    })?;
    drop(staged);
    Ok(Outcome::Published(destination))
}
