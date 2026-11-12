//! Export sealed analysis generations as independent, provenance-bound tables.
mod admission;
mod cohort;
mod design;
mod inspection;
mod publication;
mod recovery;
mod request_guard;
mod survey;
use crate::cli::{ExportArgs, SurveyArgs};
use anyhow::{Context, Result, bail};
use rnaa_core::{
    Database, ManifestArtifact, ProjectConfig, ProjectPaths,
    generations::OutputGroup,
    jobs::{JobLease, JobOutcome},
    resources::{DiskRequest, ExecutionResources, ReservationOwner, ResourceRequest},
};
use serde::Serialize;
use std::{
    fs,
    path::{Path, PathBuf},
};

const MIB: u64 = 1024 * 1024;

#[derive(Clone, Copy)]
enum Selection {
    All,
    Transcripts,
    Counts,
    Normalized,
    Vst,
    De,
    Correlation,
}
impl Selection {
    fn parse(value: Option<&str>) -> Result<Self> {
        Ok(match value.unwrap_or("all") {
            "all" => Self::All,
            "transcripts" => Self::Transcripts,
            "counts" => Self::Counts,
            "normalized" => Self::Normalized,
            "vst" => Self::Vst,
            "de" => Self::De,
            "correlation" => Self::Correlation,
            other => bail!(
                "unsupported export selection {other}; choose all, transcripts, counts, normalized, vst, de or correlation"
            ),
        })
    }
    fn includes(self, kind: &str) -> bool {
        match self {
            Self::Transcripts => matches!(kind, "ABUNDANCE_H5" | "ABUNDANCE_TSV"),
            Self::All => matches!(
                kind,
                "COUNTS"
                    | "NORM_COUNTS"
                    | "VST"
                    | "DE_TABLE"
                    | "SIZE_FACTORS"
                    | "SAMPLESHEET"
                    | "CORR_EDGES"
                    | "CORR_DENSE"
                    | "CORR_MODULES"
                    | "ENRICHMENT_TABLE"
                    | "ADJUSTED_MATRIX"
            ),
            Self::Counts => kind == "COUNTS",
            Self::Normalized => kind == "NORM_COUNTS",
            Self::Vst => kind == "VST",
            Self::De => kind == "DE_TABLE",
            Self::Correlation => matches!(
                kind,
                "CORR_EDGES"
                    | "CORR_DENSE"
                    | "CORR_MODULES"
                    | "ENRICHMENT_TABLE"
                    | "ADJUSTED_MATRIX"
            ),
        }
    }
    fn groups(self) -> &'static [OutputGroup] {
        match self {
            Self::Transcripts => &[OutputGroup::Quant],
            Self::Correlation => &[OutputGroup::Corr],
            Self::All => &[OutputGroup::De, OutputGroup::Corr],
            _ => &[OutputGroup::De],
        }
    }
}

#[derive(Serialize)]
struct Entry {
    generation_id: String,
    source: ManifestArtifact,
    output: String,
    output_sha256: String,
    output_bytes: u64,
    rows: Option<u64>,
    columns: Option<u64>,
}

#[derive(Clone, Copy)]
enum Mode<'a> {
    Export,
    Survey { stratify: Option<&'a str> },
}

struct Request<'a> {
    stage: &'static str,
    selection: Selection,
    format: &'static str,
    delimiter: u8,
    mode: Mode<'a>,
    require_current_cohort: bool,
    require_current_admission: bool,
    require_current_design: bool,
    require_current: bool,
}

pub(crate) fn run(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    args: ExportArgs,
) -> Result<()> {
    let selection = Selection::parse(args.what.as_deref())?;
    if matches!(selection, Selection::Transcripts)
        && (args.require_current
            || args.require_current_design
            || args.require_current_admission
            || args.require_current_cohort)
    {
        bail!(
            "transcript export projects sealed quantification generations; current cohort/model validation flags apply to analysis exports"
        );
    }
    let (format, delimiter) = match args.format.as_deref().unwrap_or("tsv") {
        "tsv" => ("tsv", b'\t'),
        "csv" => ("csv", b','),
        other => bail!("unsupported export format {other}; choose tsv or csv"),
    };
    run_request(
        paths,
        db,
        config,
        Request {
            stage: "export",
            selection,
            format,
            delimiter,
            mode: Mode::Export,
            require_current_cohort: args.require_current_cohort
                || args.require_current_admission
                || args.require_current_design
                || args.require_current,
            require_current_admission: args.require_current_admission
                || args.require_current_design
                || args.require_current,
            require_current_design: args.require_current_design || args.require_current,
            require_current: args.require_current,
        },
    )
}

pub(crate) fn survey(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    args: SurveyArgs,
) -> Result<()> {
    run_request(
        paths,
        db,
        config,
        Request {
            stage: "survey",
            selection: Selection::All,
            format: "tsv",
            delimiter: b'\t',
            mode: Mode::Survey {
                stratify: args.stratify.as_deref(),
            },
            require_current_cohort: args.require_current_cohort
                || args.require_current_admission
                || args.require_current_design
                || args.require_current,
            require_current_admission: args.require_current_admission
                || args.require_current_design
                || args.require_current,
            require_current_design: args.require_current_design || args.require_current,
            require_current: args.require_current,
        },
    )
}

fn run_request(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    request: Request<'_>,
) -> Result<()> {
    let mut lease = JobLease::try_acquire(db, request.stage, None, &[])?
        .context("another project analysis or export is active")?;
    let owned = lease.database();
    let result = recovery::reconcile(paths, &owned)
        .and_then(|()| execute(paths, &owned, config, &request, lease.attempt_id()));
    match result {
        Ok(path) => {
            lease.finish(JobOutcome::Succeeded, None)?;
            println!("{}\t{}", request.stage, path.display());
            println!(
                "{}_scope\t{}",
                request.stage,
                if request.require_current {
                    "current_scientific_requests_reconstructed_supported_inputs_only"
                } else if request.require_current_design {
                    "sealed_generations_current_design_checked_other_settings_not_revalidated"
                } else if request.require_current_admission {
                    "sealed_generations_current_admission_checked_other_settings_not_revalidated"
                } else if request.require_current_cohort {
                    "sealed_generations_current_cohort_checked_other_settings_not_revalidated"
                } else {
                    "sealed_generations_not_revalidated_against_current_settings"
                }
            );
            Ok(())
        }
        Err(error) => {
            lease.finish(JobOutcome::Failed, Some(&format!("{error:#}")))?;
            Err(error)
        }
    }
}

fn execute(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    request: &Request<'_>,
    attempt: &str,
) -> Result<PathBuf> {
    let check = || db.check_job();
    let resources = ExecutionResources::open(
        &config.resources,
        ReservationOwner {
            project_root: fs::canonicalize(&paths.root)?,
            attempt_id: attempt.into(),
            stage: request.stage.into(),
            run_accession: None,
        },
    )?;
    let mut metadata = if matches!(request.selection, Selection::Transcripts) {
        db.quant_metadata_plan()?
    } else {
        db.analysis_metadata_plan_with_cohort(request.require_current_cohort)?
    };
    if request.require_current_cohort {
        metadata = metadata.with_config_file(&paths.config_path)?;
    }
    let bounded = db.with_inspection_limits(metadata.limits)?;
    let db = &bounded;
    let inspect = resources.reserve(
        "inspect",
        ResourceRequest {
            cpu_threads: 1,
            memory_bytes: metadata.memory_bytes,
            disks: vec![DiskRequest {
                path: paths.root.clone(),
                bytes: 4 * MIB,
            }],
        },
        &check,
    )?;
    let plan = inspection::capture(paths, db, config, request, metadata.memory_bytes)?;
    let fingerprint = plan.fingerprint()?;
    let write_request = plan.resources.clone();
    // Drop inventories and guards while they are still covered by inspect.
    // Waiting for a larger claim must not retain unreserved metadata or CPU.
    drop(plan);
    drop(inspect);
    let _reservation = resources.reserve("write", write_request.clone(), &check)?;
    let plan = inspection::capture(paths, db, config, request, metadata.memory_bytes)?;
    if plan.resources != write_request || plan.fingerprint()? != fingerprint {
        bail!("export inspection changed during resource admission; retry");
    }
    let inspection::Plan {
        heads,
        validation_heads,
        files,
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
            paths,
            db,
            config,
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
        } else if source.kind == "DE_TABLE" && rnaa_stages::analysis_tables::is_hdf5(&source) {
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
            let limit = publication::output_limit(&source)?;
            let (rows, columns) = publication::write(
                &source,
                &target,
                request.delimiter,
                projection,
                limit,
                &check,
            )?;
            let output = ManifestArtifact::snapshot("EXPORT", &target)?;
            entries.push(Entry {
                generation_id: head.generation_id.clone(),
                source: source.clone(),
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
            output: "metadata_summary.json".into(),
            output_sha256: output.checksum,
            output_bytes: output.bytes,
            rows: None,
            columns: None,
        });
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
    Ok(destination)
}
