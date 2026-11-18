//! Export sealed analysis generations as independent, provenance-bound tables.
mod admission;
mod cohort;
mod design;
mod execution;
mod inspection;
mod publication;
mod reader_inputs;
mod recovery;
mod request_guard;
mod survey;
use crate::cli::{ExportArgs, SurveyArgs};
use anyhow::{Context, Result, bail};
use rnaa_core::{
    Database, ManifestArtifact, ProjectConfig, ProjectPaths,
    generations::OutputGroup,
    jobs::{JobLease, JobOutcome},
    resources::{ExecutionResources, ReservationOwner},
};
use serde::Serialize;
use std::{
    fs,
    path::{Path, PathBuf},
};

const MIB: u64 = 1024 * 1024;
// A live query-only job connection has a 256 KiB page cache plus connection,
// statement and identity-check overhead. It exists only during admitted writing.
const JOB_QUERY_MEMORY: u64 = MIB;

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
        "h5ad" => ("h5ad", b'\t'),
        other => bail!("unsupported export format {other}; choose tsv, csv or h5ad"),
    };
    if format == "h5ad"
        && !matches!(
            selection,
            Selection::Counts | Selection::Normalized | Selection::Vst
        )
    {
        bail!(
            "--format h5ad exports one sample matrix: use it with --what counts, normalized or vst"
        );
    }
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
    let mut lease = JobLease::try_acquire(
        db,
        rnaa_core::jobs::JobStage::parse(request.stage)?,
        None,
        &[],
    )?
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
    let resources = ExecutionResources::open(
        &config.resources,
        ReservationOwner {
            project_root: fs::canonicalize(&paths.root)?,
            attempt_id: attempt.into(),
            stage: request.stage.into(),
            run_accession: None,
        },
    )?;
    let reader_inputs::Admitted {
        db: bounded,
        work,
        plan,
    } = reader_inputs::admit(paths, db, config, request, &resources)?;
    let output = execution::write_plan(paths, &bounded, config, request, attempt, plan)?;
    drop(work);
    Ok(output)
}
