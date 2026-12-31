//! Export sealed analysis generations as independent, provenance-bound tables.
mod classes;
mod cohort;
mod design;
mod drawn;
mod draws;
mod execution;
mod inspection;
mod kallisto;
mod per_run;
pub(crate) use per_run::publish_run;
mod publication;
mod reader_inputs;
mod recovery;
mod request_guard;
mod survey;
use crate::cli::{ExportArgs, ExportFormat, ExportValidationArgs, SurveyArgs};
use crate::context::{ProjectCtx, StageCtx};
use anyhow::{Context, Result, bail};
use rnaa_runtime::metrics::Measurement;
use rnaa_stages::analysis_tables::TableFormat;
use rnaa_storage::{
    ArtifactKind, Database, ManifestArtifact, ProjectConfig, ProjectPaths,
    error::Condition,
    generations::OutputGroup,
    jobs::{JobOutcome, JobStage, lifecycle},
};
use serde::Serialize;
use std::path::{Path, PathBuf};

const MIB: u64 = 1024 * 1024;
// A live query-only job connection has a 256 KiB page cache plus connection,
// statement and identity-check overhead. It exists only during admitted writing.
const JOB_QUERY_MEMORY: u64 = MIB;

struct ObservedConfig<'a> {
    effective: &'a ProjectConfig,
    catalog: ProjectConfig,
    disk: ProjectConfig,
}

impl<'a> ObservedConfig<'a> {
    fn read(ctx: ProjectCtx<'a>, fence: &rnaa_storage::Fence<'_>) -> Result<Self> {
        let ProjectCtx { paths, db, config } = ctx;
        Ok(Self {
            effective: config,
            catalog: db.catalog_config()?,
            disk: db.load_inspection_config(&paths.config_path, fence)?,
        })
    }

    fn verify_settings(
        &self,
        matches: impl Fn(&ProjectConfig, &ProjectConfig) -> bool,
        messages: [&str; 2],
    ) -> Result<()> {
        if !matches(self.effective, &self.catalog) {
            return Err(Condition::InputChanged.with_message(messages[0]));
        }
        if !matches(self.effective, &self.disk) {
            return Err(Condition::InputChanged.with_message(messages[1]));
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Copy, clap::ValueEnum)]
pub(crate) enum Selection {
    /// Gene counts and all tables of the analyses, without the abundances of transcripts.
    All,
    /// Transcript abundances of each run.
    Transcripts,
    /// Gene counts of all samples.
    Counts,
    /// Fragments of one gene only, a matrix for each library orientation.
    Unique,
    /// Gene counts divided by the size factors.
    Normalized,
    /// Gene counts after the variance-stabilizing transformation.
    Vst,
    /// Differential expression of genes.
    De,
    /// Isoform-level tests and counts.
    Isoforms,
    /// Correlation, modules and enrichment.
    Correlation,
}
impl Selection {
    fn includes(self, kind: ArtifactKind) -> bool {
        use ArtifactKind::*;
        match self {
            Self::Transcripts => kind == QuantAbundanceH5,
            Self::All => matches!(
                kind,
                Counts
                    | UniqueForward
                    | UniqueReverse
                    | NormalizedCounts
                    | Vst
                    | DeTable
                    | TranscriptDeTable
                    | TranscriptCounts
                    | SizeFactors
                    | Samplesheet
                    | CorrEdges
                    | CorrDense
                    | CorrModules
                    | EnrichmentTable
                    | AdjustedMatrix
            ),
            Self::Counts => kind == Counts,
            Self::Unique => matches!(kind, UniqueForward | UniqueReverse),
            Self::Normalized => kind == NormalizedCounts,
            Self::Vst => kind == Vst,
            Self::De => kind == DeTable,
            Self::Isoforms => matches!(kind, TranscriptDeTable | TranscriptCounts),
            Self::Correlation => matches!(
                kind,
                CorrEdges | CorrDense | CorrModules | EnrichmentTable | AdjustedMatrix
            ),
        }
    }

    fn selects_file(self, input: &ManifestArtifact, format: TableFormat) -> Result<bool> {
        use ArtifactKind::*;
        let kind = input.kind.parse()?;
        if !self.includes(kind) {
            return Ok(false);
        }
        let exportable = match kind {
            Samplesheet | CorrModules | EnrichmentTable => Path::new(&input.path)
                .extension()
                .is_some_and(|ext| ext == "tsv"),
            _ => !matches!(format, TableFormat::Text),
        };
        if !exportable {
            return Err(Condition::InvalidInput.with_message(format_args!(
                "unsupported export payload {}. Re-run its producing stage with the current format",
                input.path
            )));
        }
        Ok(true)
    }
    fn groups(self) -> &'static [OutputGroup] {
        match self {
            Self::Transcripts => &[OutputGroup::Quant],
            Self::Correlation => &[OutputGroup::Corr],
            Self::All => &[OutputGroup::De, OutputGroup::Corr],
            _ => &[OutputGroup::De],
        }
    }

    fn format_inspection_memory(self) -> u64 {
        match self {
            Self::Transcripts => 0,
            _ => inspection::FORMAT_INSPECTION_MEMORY,
        }
    }
}

fn is_native_vst(file: &ManifestArtifact) -> bool {
    file.kind == ArtifactKind::Vst.as_str()
        && Path::new(&file.path)
            .file_name()
            .is_some_and(|name| name == "vst.h5")
}

fn recorded_matrix<'a>(
    inputs: &'a [rnaa_storage::fingerprint::InputIdentity],
    matrix: &ManifestArtifact,
) -> Option<&'a rnaa_storage::fingerprint::InputIdentity> {
    rnaa_runtime::exactly_one(inputs.iter().filter(|input| input.role == "MATRIX"))
        .filter(|input| input.sha256 == matrix.checksum && input.bytes == matrix.bytes)
}

#[derive(Debug, Serialize)]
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

impl Mode<'_> {
    fn stage(self) -> JobStage {
        match self {
            Self::Export => JobStage::Export,
            Self::Survey { .. } => JobStage::Survey,
        }
    }
}

/// Each level includes the checks from the preceding levels.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Validation {
    Sealed,
    Cohort,
    Admission,
    Design,
    Current,
}

impl From<ExportValidationArgs> for Validation {
    fn from(args: ExportValidationArgs) -> Self {
        if args.require_current {
            Self::Current
        } else if args.require_current_design {
            Self::Design
        } else if args.require_current_admission {
            Self::Admission
        } else if args.require_current_cohort {
            Self::Cohort
        } else {
            Self::Sealed
        }
    }
}

struct Request<'a> {
    selection: Selection,
    format: ExportFormat,
    mode: Mode<'a>,
    validation: Validation,
}

impl ExportFormat {
    fn encoding(self) -> (&'static str, u8) {
        match self {
            Self::Tsv => ("tsv", b'\t'),
            Self::Csv => ("csv", b','),
            Self::H5ad => ("h5ad", b'\t'),
        }
    }
}

pub(crate) fn run(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    args: ExportArgs,
) -> Result<()> {
    let wanted = draws::Wanted::of(&args)?;
    let draws: &DirectoryExport<'_> = &|project, resources, directory, fence| {
        draws::of_project(project, resources, directory, &wanted, fence)
    };
    let exports: [(_, &DirectoryExport<'_>); 3] = [
        (&args.per_run, &per_run::run),
        (&args.classes, &classes::run),
        (&args.draws, draws),
    ];
    for (directory, write) in exports {
        if let Some(directory) = directory {
            return export_directory(paths, db, config, (directory, write));
        }
    }
    let selection = args.what;
    let validation = Validation::from(args.validation);
    if matches!(selection, Selection::Transcripts) && validation != Validation::Sealed {
        return Err(Condition::InvalidConfiguration.with_message("transcript export projects sealed quantification generations; current cohort/model validation flags apply to analysis exports"));
    }
    if matches!(args.format, ExportFormat::H5ad)
        && !matches!(
            selection,
            Selection::Counts | Selection::Normalized | Selection::Vst
        )
    {
        return Err(Condition::InvalidConfiguration.with_message(
            "--format h5ad exports one sample matrix: use it with --what counts, normalized or vst",
        ));
    }
    run_request(
        paths,
        db,
        config,
        Request {
            selection,
            format: args.format,
            mode: Mode::Export,
            validation,
        },
    )
}

pub(crate) use drawn::staged_prefix;
pub(crate) use draws::{bytes_of_run, draw_run, parse_shard};
pub(crate) use kallisto::check_number;

type DirectoryExport<'a> = dyn Fn(
        ProjectCtx<'_>,
        &rnaa_storage::resources::ExecutionResources,
        &Path,
        &rnaa_storage::Fence<'_>,
    ) -> Result<()>
    + 'a;

fn export_directory(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    (directory, write): (&Path, &DirectoryExport<'_>),
) -> Result<()> {
    let mut lease = lifecycle::wait_for_project(db, JobStage::Export)?;
    let owned = lease.database();
    let result = (|| {
        let project = ProjectCtx::new(paths, &owned, config);
        let resources = project.open_resources("export", lease.attempt_id(), None)?;
        write(project, &resources, directory, &owned.job_fence())
    })();
    lease.finish_result(result, |_| JobOutcome::Succeeded)?;
    println!("export\t{}", directory.display());
    Ok(())
}

/// Exports that need no project.
pub(crate) fn of_directories(args: &ExportArgs) -> Result<()> {
    match &args.draws {
        Some(directory) => draws::of_directories(
            &args.runs,
            args.samples.as_deref(),
            directory,
            &draws::Wanted::of(args)?,
        ),
        None => kallisto::run(&args.kallisto, args.bootstraps),
    }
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
            selection: Selection::All,
            format: ExportFormat::Tsv,
            mode: Mode::Survey {
                stratify: args.stratify.as_deref(),
            },
            validation: args.validation.into(),
        },
    )
}

fn run_request(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    request: Request<'_>,
) -> Result<()> {
    let stage = request.mode.stage();
    let mut lease = lifecycle::wait_for_project(db, stage)?;
    let owned = lease.database();
    let result = recovery::reconcile(paths, &owned)
        .and_then(|()| execute(paths, &owned, config, &request, lease.attempt_id()));
    let path = lease.finish_result(result, |_| JobOutcome::Succeeded)?;
    println!("{stage}\t{}", path.display());
    println!(
        "{stage}_scope\t{}",
        match request.validation {
            Validation::Current =>
                "current_scientific_requests_reconstructed_supported_inputs_only",
            Validation::Design =>
                "sealed_generations_current_design_checked_other_settings_not_revalidated",
            Validation::Admission =>
                "sealed_generations_current_admission_checked_other_settings_not_revalidated",
            Validation::Cohort =>
                "sealed_generations_current_cohort_checked_other_settings_not_revalidated",
            Validation::Sealed => "sealed_generations_not_revalidated_against_current_settings",
        }
    );
    Ok(())
}

fn execute(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    request: &Request<'_>,
    attempt: &str,
) -> Result<PathBuf> {
    let measurement = Measurement::start();
    let project = ProjectCtx::new(paths, db, config);
    let resources = project.open_resources(request.mode.stage().as_str(), attempt, None)?;
    let fence = db.job_fence();
    let ctx = project.with_execution(&resources, &fence);
    let reader_inputs::Admitted {
        db: bounded,
        work,
        plan,
    } = reader_inputs::admit(ctx, request)?;
    let output = execution::write_plan(
        StageCtx {
            project: ProjectCtx {
                db: &bounded,
                ..project
            },
            ..ctx
        },
        request,
        attempt,
        plan,
        &measurement,
    )?;
    drop(work);
    Ok(output)
}
