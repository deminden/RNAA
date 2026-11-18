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
    let views = match pin_views(&plan, reader, &check)? {
        Ok(views) => views,
        Err(wait) => return Ok(Outcome::Busy(wait)),
    };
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
    let ctx = crate::context::StageCtx::new(paths, db, config);
    let mut guards = Guards {
        cohort: cohort_guard,
        admission: admission_guard,
        design: None,
        request: None,
    };
    guards.capture_current(
        ctx,
        request,
        &validation_heads,
        &files,
        external_matrix_bytes,
        samplesheet_bytes,
    )?;
    let staged = stage(paths, db, request, attempt)?;
    let mut entries = write_tables(
        staged.path(),
        request,
        files,
        &representations,
        &views,
        &check,
    )?;

    if let Mode::Survey { stratify } = request.mode {
        let proof = survey_proof
            .as_ref()
            .context("missing survey compatibility proof")?;
        let summary = write_survey_summary(
            staged.path(),
            &entries,
            stratify,
            proof,
            summary_limit.context("missing survey output limit")?,
            &heads,
            &check,
        )?;
        entries.push(summary);
    }
    for view in views.values() {
        view.verify(&check)?;
    }
    verify_heads(db, &validation_heads)?;
    guards.verify_current(ctx)?;
    let selection_scope = if request.require_current {
        "selected and required DE scientific requests reconstructed against current supported inputs; external files are not locked"
    } else {
        "sealed selected generations; current scientific settings are not revalidated"
    };
    let manifest = serde_json::json!({"schema_version":1,"project_id":db.project_id(),"attempt_id":attempt,"format":request.format,"kind":request.stage,
        "selection":selection_scope, "survey_compatibility":survey_proof,
        "current_cohort_validation":guards.cohort.as_ref().map(|guard| serde_json::json!({"membership_sha256":guard.digest(),"algorithm":"active_cohort_v2","full_freshness":false})),
        "current_admission_validation":guards.admission.as_ref().map(|guard| guard.proof()),
        "current_design_validation":guards.design.as_ref().map(|guard| guard.proof()),
        "current_request_validation":guards.request.as_ref().map(|guard| guard.proof()),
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
        .into_owned();
    let destination = paths.exports_dir.join(id.trim_start_matches('.'));
    publication::publish(db, staged.path(), &destination, |transaction| {
        guards.verify_catalog(paths, transaction, config)?;
        transaction.mark_export_published()?;
        transaction.complete_owned_job(JobOutcome::Succeeded, None)
    })?;
    drop(staged);
    Ok(Outcome::Published(destination))
}

type Views<'a> =
    BTreeMap<String, Box<rnaa_core::generations::representations::RepresentationReadView<'a>>>;

/// Pin every planned converted representation without blocking, in a fixed
/// order; `Err(wait)` when one is busy.
fn pin_views<'a>(
    plan: &inspection::Plan,
    reader: Option<&'a RepresentationReadSession>,
    check: &impl Fn() -> Result<()>,
) -> Result<std::result::Result<Views<'a>, RepresentationReadWait>> {
    let mut views = BTreeMap::new();
    if let Some(reader) = reader {
        let mut choices = plan.representations.values().collect::<Vec<_>>();
        choices.sort_by(|a, b| {
            (&a.physical().checksum, &a.original().path)
                .cmp(&(&b.physical().checksum, &b.original().path))
        });
        for choice in choices {
            match reader.select_plan(choice, check)? {
                RepresentationReadOutcome::Ready(view) => {
                    views.insert(choice.original().path.clone(), view);
                }
                RepresentationReadOutcome::Busy(wait) => return Ok(Err(wait)),
                RepresentationReadOutcome::Unavailable => {
                    bail!("planned representation disappeared before export")
                }
            }
        }
    } else if !plan.representations.is_empty() {
        bail!("planned converted export lost its reader allowance");
    }
    Ok(Ok(views))
}

/// Write every selected table (and its annotated projection) into `staged`.
fn write_tables(
    staged: &Path,
    request: &Request<'_>,
    files: Vec<inspection::Selected>,
    representations: &BTreeMap<
        String,
        rnaa_core::generations::representations::RepresentationReadPlan,
    >,
    views: &Views<'_>,
    check: &impl Fn() -> Result<()>,
) -> Result<Vec<Entry>> {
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
        let h5ad = request.format == "h5ad" && !provenance;
        if h5ad && !rnaa_stages::analysis_tables::h5ad_projection(&source) {
            bail!(
                "{} has no AnnData projection; export it with --format tsv or csv",
                source.path
            );
        }
        if h5ad && views.get(&source.path).is_some() {
            bail!(
                "{} is a legacy text table; AnnData export needs a native HDF5 matrix",
                source.path
            );
        }
        let projections: &[publication::Projection] = if provenance {
            &[publication::Projection::Provenance]
        } else if h5ad {
            &[publication::Projection::H5ad]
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
            let target = staged.join(&relative);
            fs::create_dir_all(target.parent().context("export path has no parent")?)?;
            let limit =
                publication::planned_output_limit(&source, representations.get(&source.path))?;
            let (rows, columns) = if let Some(view) = views.get(&source.path) {
                publication::write_converted(view, &target, request.delimiter, limit, check)?
            } else {
                publication::write(
                    &source,
                    &target,
                    request.delimiter,
                    projection,
                    limit,
                    check,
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

    Ok(entries)
}

/// Write the survey summary and return its manifest entry.
fn write_survey_summary(
    staged: &Path,
    entries: &[Entry],
    stratify: Option<&str>,
    proof: &survey::SurveyProof,
    limit: u64,
    heads: &[rnaa_core::generations::GenerationHead],
    check: &impl Fn() -> Result<()>,
) -> Result<Entry> {
    let metadata_source = entries
        .iter()
        .find(|entry| {
            entry.source.kind == "SAMPLESHEET" && entry.output == "de/sample_metadata.tsv"
        })
        .context("survey metadata output missing")?
        .source
        .clone();
    let summary = survey::summarize(staged, entries, stratify, &proof.design_contract, check)?;
    let output_path = staged.join("metadata_summary.json");
    publication::write_json(&output_path, &summary, limit, check)?;
    let output = ManifestArtifact::snapshot("SURVEY_SUMMARY", &output_path)?;
    Ok(Entry {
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
    })
}

/// Every selected generation is still the current head and verifies.
fn verify_heads(db: &Database, heads: &[rnaa_core::generations::GenerationHead]) -> Result<()> {
    for head in heads {
        db.check_job()?;
        if db
            .generation_head(head.output_group, &head.subject)?
            .as_ref()
            != Some(head)
            || !db.verify_generation_head(head)?
        {
            bail!("source generation changed during export; retry");
        }
    }
    Ok(())
}

/// The optional current-state checks an export was asked to make.
struct Guards {
    cohort: Option<cohort::Guard>,
    admission: Option<admission::Guard>,
    design: Option<design::Guard>,
    request: Option<request_guard::Guard>,
}

impl Guards {
    /// Capture the design and request guards, which build on admission.
    fn capture_current(
        &mut self,
        ctx: crate::context::StageCtx<'_>,
        request: &Request<'_>,
        validation_heads: &[rnaa_core::generations::GenerationHead],
        files: &[inspection::Selected],
        external_matrix_bytes: Option<u64>,
        samplesheet_bytes: Option<u64>,
    ) -> Result<()> {
        if request.require_current_design {
            self.design = Some(design::Guard::capture(
                ctx,
                validation_heads,
                files,
                self.admission
                    .as_ref()
                    .context("design guard requires current admission")?
                    .eligible(),
                external_matrix_bytes,
                samplesheet_bytes.context("design validation requires an admitted samplesheet")?,
            )?);
        }
        if request.require_current {
            self.request = Some(request_guard::Guard::capture(
                ctx.paths,
                ctx.db,
                ctx.config,
                validation_heads,
                self.admission
                    .as_ref()
                    .context("request guard requires admission")?,
                self.design
                    .as_ref()
                    .context("request guard requires design validation")?,
            )?);
        }
        Ok(())
    }

    fn verify_current(&self, ctx: crate::context::StageCtx<'_>) -> Result<()> {
        let crate::context::StageCtx { paths, db, config } = ctx;
        if let Some(guard) = &self.cohort {
            guard.verify(paths, db, config)?;
        }
        if let Some(guard) = &self.admission {
            guard.verify_current(db, config)?;
        }
        if let Some(guard) = &self.design {
            guard.verify_current(paths, db, config)?;
        }
        if let Some(guard) = &self.request {
            guard.verify_current(
                paths,
                db,
                config,
                self.admission.as_ref().context("missing admission guard")?,
                self.design.as_ref().context("missing design guard")?,
            )?;
        }
        Ok(())
    }

    /// The same checks inside the publication transaction.
    fn verify_catalog(
        &self,
        paths: &ProjectPaths,
        transaction: &Database,
        config: &ProjectConfig,
    ) -> Result<()> {
        if let Some(guard) = &self.cohort {
            guard.verify(paths, transaction, config)?;
        }
        if let Some(guard) = &self.admission {
            guard.verify_catalog(transaction, config)?;
        }
        if let Some(guard) = &self.design {
            guard.verify_catalog(transaction, config)?;
        }
        if let Some(guard) = &self.request {
            guard.verify_catalog(transaction, config)?;
        }
        Ok(())
    }
}

/// A registered private staging directory inside the real export directory.
fn stage(
    paths: &ProjectPaths,
    db: &Database,
    request: &Request<'_>,
    attempt: &str,
) -> Result<tempfile::TempDir> {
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
    Ok(staged)
}
