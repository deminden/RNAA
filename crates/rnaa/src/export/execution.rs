//! Write a fully admitted frozen export. All shared pins are acquired without
//! blocking before any export directory is created.
use super::*;
use publication::Projection;
use rnaa_runtime::metrics;
use rnaa_storage::generations::GenerationHead;
use std::fs;

#[derive(Serialize)]
struct ExportManifest<'a> {
    schema_version: u32,
    project_id: &'a str,
    attempt_id: &'a str,
    format: &'static str,
    kind: &'static str,
    selection: &'static str,
    survey_compatibility: Option<&'a survey::SurveyProof>,
    current_cohort_validation: Option<cohort::Proof<'a>>,
    current_admission_validation: Option<cohort::AdmissionProof<'a>>,
    current_design_validation: Option<design::Proof<'a>>,
    current_request_validation: Option<request_guard::Proof<'a>>,
    execution_metrics: metrics::Execution,
    generations: Vec<GenerationHead>,
    files: Vec<Entry>,
}

pub(super) fn write_plan(
    ctx: StageCtx<'_>,
    request: &Request<'_>,
    attempt: &str,
    plan: inspection::Plan,
    measurement: &Measurement,
) -> Result<PathBuf> {
    // Reuse the admitted connection for ownership probes.
    let scoped = ctx.project.db.with_job_check_session()?;
    let db = &scoped;
    let fence = &db.job_fence();
    let project = ProjectCtx { db, ..ctx.project };
    let ctx = project.with_execution(ctx.resources, fence);
    let ProjectCtx { paths, config, .. } = project;
    let inspection::Plan {
        selected,
        validation_heads,
        cohort_guard,
        survey_proof,
        manifest_limit,
        summary_limit,
        external,
        samplesheet_bytes,
        ..
    } = plan;
    let mut guards = Guards {
        cohort: cohort_guard,
        design: None,
        request: None,
    };
    guards.capture_current(
        ctx,
        request,
        &validation_heads,
        &selected,
        (external, samplesheet_bytes),
    )?;
    let staged = stage(paths, db, request, attempt)?;
    let inspection::SelectedArtifacts { heads, files } = selected;
    let mut entries = {
        let _phase = metrics::phase("export.tables");
        write_tables(staged.path(), request.format, &heads, files, fence)?
    };

    if let Mode::Survey { stratify } = request.mode {
        let _phase = metrics::phase("survey.summary");
        let proof = survey_proof
            .as_ref()
            .context("missing survey compatibility proof")?;
        let summary = write_survey_summary(
            staged.path(),
            &entries,
            stratify,
            proof,
            summary_limit.context("missing survey output limit")?,
            fence,
        )?;
        entries.push(summary);
    }
    verify_heads(db, &validation_heads, fence)?;
    guards.verify_current(ctx, true)?;
    let selection_scope = if request.validation == Validation::Current {
        "selected and required DE scientific requests reconstructed against current supported inputs; external files are not locked"
    } else {
        "sealed selected generations; current scientific settings are not revalidated"
    };
    let manifest = ExportManifest {
        schema_version: 1,
        project_id: db.project_id(),
        attempt_id: attempt,
        format: request.format.encoding().0,
        kind: request.mode.stage().as_str(),
        selection: selection_scope,
        survey_compatibility: survey_proof.as_ref(),
        current_cohort_validation: guards.cohort.as_ref().map(cohort::Guard::proof),
        current_admission_validation: guards.admission().map(cohort::Admission::proof),
        current_design_validation: guards.design.as_ref().map(design::Guard::proof),
        current_request_validation: guards.request.as_ref().map(request_guard::Guard::proof),
        execution_metrics: measurement.execution(),
        generations: heads,
        files: entries,
    };
    publication::write_json(
        &staged
            .path()
            .join(format!("{}-manifest.json", request.mode.stage())),
        &manifest,
        manifest_limit,
        fence,
    )?;
    let id = staged
        .path()
        .file_name()
        .context("temporary export has no name")?
        .to_string_lossy()
        .into_owned();
    let destination = paths.exports_dir.join(id.trim_start_matches('.'));
    publication::publish(db, staged.path(), &destination, fence, |transaction| {
        guards.verify_catalog(paths, transaction, config, fence)?;
        transaction.mark_export_published()?;
        transaction.complete_owned_job(JobOutcome::Succeeded, None)
    })?;
    drop(staged);
    Ok(destination)
}

/// Write every selected table (and its annotated projection) into `staged`.
fn write_tables(
    staged: &Path,
    requested: ExportFormat,
    heads: &[GenerationHead],
    files: Vec<inspection::Selected>,
    fence: &rnaa_storage::Fence<'_>,
) -> Result<Vec<Entry>> {
    let mut entries = Vec::new();
    let (extension, delimiter) = requested.encoding();
    for file in files {
        fence.poll()?;
        let head = &heads[file.owner];
        let source = &file.source;
        let provenance = file.is_provenance();
        let name = Path::new(&source.path)
            .file_name()
            .context("export source has no filename")?
            .to_str()
            .context("export filename is not UTF-8")?;
        let mut folder = PathBuf::new();
        if provenance {
            folder.push("provenance");
        }
        folder.push(head.output_group.as_str());
        if head.output_group == OutputGroup::Quant {
            // A generation ID is a validated UUID, unlike arbitrary run labels.
            folder.push(&head.generation_id);
        }
        if matches!(file.projection, Projection::H5ad) && !file.format.has_anndata_projection() {
            bail!(
                "{} has no AnnData projection; export it with --format tsv or csv",
                source.path
            );
        }
        let (plain, annotated) = if provenance {
            (folder.join(name), None)
        } else {
            let stem = name
                .strip_suffix(".tsv")
                .or_else(|| name.strip_suffix(".h5"))
                .context("expected table output")?;
            let annotated = matches!(file.projection, Projection::Table { annotated: true })
                .then(|| folder.join(format!("{stem}_annotated.{extension}")));
            (folder.join(format!("{stem}.{extension}")), annotated)
        };
        fs::create_dir_all(staged.join(&folder))?;
        let written = publication::write(
            &file,
            (
                &staged.join(&plain),
                annotated.as_ref().map(|file| staged.join(file)).as_deref(),
            ),
            delimiter,
            fence,
        )?;
        let primary = (plain, written.primary, 0);
        let annotation = annotated
            .zip(written.annotated)
            .map(|(file, digest)| (file, digest, 2));
        for (relative, output, extra) in std::iter::once(primary).chain(annotation) {
            entries.push(Entry {
                generation_id: head.generation_id.clone(),
                source: source.clone(),
                output: relative.to_string_lossy().into_owned(),
                output_sha256: output.sha256,
                output_bytes: output.bytes,
                rows: written.rows,
                columns: written.columns.map(|n| n + extra),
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
    fence: &rnaa_storage::Fence<'_>,
) -> Result<Entry> {
    let (summary, metadata) = survey::summarize(
        staged,
        entries,
        stratify,
        proof.design_contract.as_ref(),
        fence,
    )?;
    let output_path = staged.join("metadata_summary.json");
    let output = publication::write_json(&output_path, &summary, limit, fence)?;
    Ok(Entry {
        generation_id: metadata.generation_id.clone(),
        source: metadata.source.clone(),
        output: "metadata_summary.json".into(),
        output_sha256: output.sha256,
        output_bytes: output.bytes,
        rows: None,
        columns: None,
    })
}

/// Every selected generation is still the current head and verifies.
fn verify_heads(
    db: &Database,
    heads: &[GenerationHead],
    fence: &rnaa_storage::Fence<'_>,
) -> Result<()> {
    for head in heads {
        if !db.verify_selected_generation_head(head, fence)? {
            return Err(Condition::InputChanged
                .with_message("source generation changed during export; retry"));
        }
    }
    Ok(())
}

/// The optional current-state checks an export was asked to make.
struct Guards {
    cohort: Option<cohort::Guard>,
    design: Option<design::Guard>,
    request: Option<request_guard::Guard>,
}

impl Guards {
    fn admission(&self) -> Option<&cohort::Admission> {
        self.cohort.as_ref().and_then(cohort::Guard::admission)
    }

    /// Capture the design and request guards, which build on admission.
    fn capture_current(
        &mut self,
        ctx: StageCtx<'_>,
        request: &Request<'_>,
        validation_heads: &[rnaa_storage::generations::GenerationHead],
        selected: &inspection::SelectedArtifacts,
        (external, samplesheet_bytes): (Option<design::ExternalInputs>, Option<u64>),
    ) -> Result<()> {
        let StageCtx { project, fence, .. } = ctx;
        if request.validation < Validation::Design {
            return Ok(());
        }
        let admission = self
            .admission()
            .context("design guard requires current admission")?;
        let design = design::Guard::capture(
            project,
            validation_heads,
            selected,
            admission.eligible(),
            (
                external,
                samplesheet_bytes.context("design validation requires an admitted samplesheet")?,
            ),
            request.validation,
            fence,
        )?;
        if request.validation == Validation::Current {
            self.request = Some(request_guard::Guard::capture(
                project,
                validation_heads,
                admission,
                fence,
            )?);
        }
        self.design = Some(design);
        self.verify_current(ctx, false)
    }

    fn verify_current(&self, ctx: StageCtx<'_>, recheck_cohort: bool) -> Result<()> {
        let StageCtx { project, fence, .. } = ctx;
        let Some(cohort) = &self.cohort else {
            return Ok(());
        };
        let observed = ObservedConfig::read(project, fence)?;
        if recheck_cohort {
            cohort.verify(project.db, &observed, Some(fence))?;
        }
        if let Some(design) = &self.design {
            design.verify_current(project, &observed, fence)?;
            if let Some(request) = &self.request {
                request.verify_current(
                    project,
                    &observed,
                    self.admission().context("missing admission guard")?,
                    design,
                    fence,
                )?;
            }
            design.verify_sources(fence)?;
        }
        Ok(())
    }

    /// The same checks inside the publication transaction.
    fn verify_catalog(
        &self,
        paths: &ProjectPaths,
        transaction: &Database,
        config: &ProjectConfig,
        fence: &rnaa_storage::Fence<'_>,
    ) -> Result<()> {
        let Some(cohort) = &self.cohort else {
            return Ok(());
        };
        let observed = ObservedConfig::read(ProjectCtx::new(paths, transaction, config), fence)?;
        cohort.verify(transaction, &observed, None)?;
        if let Some(guard) = &self.design {
            guard.verify_config(&observed)?;
        }
        if let Some(guard) = &self.request {
            let design = self.design.as_ref().context("missing design guard")?;
            guard.verify_catalog(transaction, &observed, Some(design.runs()))?;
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
    let stage = request.mode.stage();
    let staged = tempfile::Builder::new()
        .prefix(&format!(".rnaa-{stage}-{attempt}-"))
        .tempdir_in(&paths.exports_dir)?;
    recovery::register(db, staged.path())?;
    Ok(staged)
}
