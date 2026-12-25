//! Isolated process-level probes for correlation and its component stages.
use anyhow::{Context, Result, bail, ensure};
use clap::{Args, Subcommand};
use rnaa_stages::{
    corr::{
        CorrelationLimits, CorrelationPlan, CorrelationSpec, adjust_matrix,
        annotate_correlation_with_plan, correlation_annotation_output, preflight_adjustment,
        preflight_correlation_annotations, preflight_gene_selection, preflight_model_inputs,
        preflight_module_gsea, prepare_residualization, run_module_gsea, select_genes,
    },
    matrix_io::MatrixReadAdmission,
};
use rnaa_storage::{
    ArtifactKind, Fence, ManifestArtifact, ProjectPaths, StageManifest,
    config::CorrModuleConfig,
    metadata::MetadataConfig,
    model::{CorrelationMethod, OutputMode},
    util::write_json_pretty_fenced,
};
use serde_json::{Value, json};
use std::{
    collections::BTreeMap,
    fs::{self, File},
    io::{BufReader, BufWriter, Write},
    path::{Path, PathBuf},
    time::Instant,
};

#[derive(Subcommand)]
pub(super) enum Probe {
    /// Measure a synthetic sparse correlation network.
    Correlation {
        #[command(flatten)]
        scale: Scale,
        #[arg(long, default_value_t = 10)]
        k: usize,
        #[arg(long, default_value_t = CorrelationMethod::Pearson)]
        method: CorrelationMethod,
    },
    /// Measure synthetic Spearman modules and pathway enrichment.
    Modules {
        #[command(flatten)]
        scale: Scale,
        #[arg(long, default_value_t = 10)]
        top: usize,
        #[arg(long, default_value_t = 1)]
        pathways: usize,
        #[arg(long)]
        members: Option<usize>,
        #[arg(long, default_value_t = 100)]
        permutations: usize,
    },
    /// Write planned annotation sidecars for prepared correlation tables.
    Annotate {
        annotation: PathBuf,
        #[arg(required = true)]
        tables: Vec<PathBuf>,
    },
    /// Measure gene-selection planning or write a subset matrix.
    Select {
        matrix: PathBuf,
        selector: String,
        output: Option<PathBuf>,
    },
    /// Measure adjustment against a prepared design.
    Adjust {
        matrix: PathBuf,
        sheet: PathBuf,
        design: PathBuf,
        project: Option<PathBuf>,
    },
    /// Prepare the batch residualization design for adjustment measurements.
    PrepareAdjustment {
        matrix: PathBuf,
        sheet: PathBuf,
        design: PathBuf,
    },
}

#[derive(Args)]
pub(super) struct Scale {
    #[arg(long)]
    genes: Option<usize>,
    #[arg(long, default_value_t = 16)]
    samples: usize,
    #[arg(long, default_value_t = 64)]
    block_rows: usize,
    #[arg(long, default_value_t = 2)]
    threads: usize,
}

impl Probe {
    pub(super) fn run(self) -> Result<()> {
        let fence = &Fence::never();
        let report = match self {
            Self::Correlation { scale, k, method } => scale.correlate(k, method, fence)?,
            Self::Modules {
                scale,
                top,
                pathways,
                members,
                permutations,
            } => scale.modules(top, pathways, members, permutations, fence)?,
            Self::Annotate { annotation, tables } => annotate(&annotation, tables, fence)?,
            Self::Select {
                matrix,
                selector,
                output,
            } => select(&matrix, &selector, output.as_deref(), fence)?,
            Self::Adjust {
                matrix,
                sheet,
                design,
                project,
            } => adjust(&matrix, &sheet, &design, project.as_deref(), fence)?,
            Self::PrepareAdjustment {
                matrix,
                sheet,
                design,
            } => {
                let plan = preflight_model_inputs(&matrix, &sheet, fence)?;
                let model = prepare_residualization(
                    &plan,
                    "~ batch",
                    &MetadataConfig::default(),
                    Default::default(),
                    fence,
                )?;
                return write_json_pretty_fenced(&design, &model.contract, None, fence);
            }
        };
        println!("{}", serde_json::to_string_pretty(&report)?);
        Ok(())
    }
}

impl Scale {
    fn limits(&self) -> CorrelationLimits {
        CorrelationLimits {
            block_rows: self.block_rows,
            ..Default::default()
        }
    }

    fn correlate(&self, k: usize, method: CorrelationMethod, fence: &Fence<'_>) -> Result<Value> {
        let genes = self.genes.unwrap_or(4000);
        let (_root, paths, matrix) = synthetic_matrix(genes, self.samples)?;
        let before = rnaa_runtime::metrics::Snapshot::now();
        let start = Instant::now();
        let (tables, manifest) = CorrelationPlan::capture(
            &matrix,
            self.limits(),
            CorrelationSpec {
                method,
                output: &OutputMode::TopK { k },
                threads: self.threads,
            },
            fence,
        )?
        .correlate(&paths, "scale", None, None, fence)?;
        let elapsed = start.elapsed();
        eprintln!(
            "{}",
            rnaa_runtime::metrics::Snapshot::now()
                .since(&before)
                .summary_line()
        );
        let output = &tables.outputs[0].1;
        Ok(json!({
            "genes": genes, "samples": self.samples, "k": k, "block_rows": self.block_rows,
            "threads": self.threads, "method": method.to_string(),
            "correlation_wall_seconds": elapsed.as_secs_f64(), "input_bytes": fs::metadata(matrix)?.len(),
            "output_bytes": output.metadata()?.len(),
            "output_sha256": rnaa_storage::util::file_checksum::<rnaa_storage::util::Sha256>(output)?,
            "statistics": manifest.parameters["statistics"],
            "resource_estimate": manifest.parameters["resource_estimate"], "profile": profile(),
        }))
    }

    fn modules(
        &self,
        top: usize,
        pathway_count: usize,
        members: Option<usize>,
        permutations: usize,
        fence: &Fence<'_>,
    ) -> Result<Value> {
        let genes = self.genes.unwrap_or(2000);
        let members = members.unwrap_or(100.min(genes / 2));
        ensure!(
            pathway_count > 0 && (10..genes).contains(&members),
            "module scale needs a positive pathway count and 10 to genes-1 members"
        );
        let (root, paths, matrix) = synthetic_matrix(genes, self.samples)?;
        let gmt_path = root.path().join("pathways.gmt");
        write_pathways(&gmt_path, genes, pathway_count, members)?;
        let params = CorrModuleConfig {
            gmt_path,
            top_genes: top,
            min_module_size: 2,
            neighbors: 20,
            permutations,
            seed: 42,
            pathway_min_size: 10,
            pathway_max_size: None,
            community_resolution: None,
            simple_permutations: false,
        };
        let start = Instant::now();
        let input = ManifestArtifact::snapshot_checked("ADJUSTED_MATRIX", &matrix, fence)?;
        let pathways = ManifestArtifact::snapshot_checked("PATHWAYS", &params.gmt_path, fence)?;
        let plan = preflight_module_gsea(
            &input,
            &pathways,
            &params,
            self.limits(),
            self.threads,
            None,
            fence,
        )?;
        let outputs = run_module_gsea(&paths, "scale", &plan, None, fence)?.outputs;
        let elapsed = start.elapsed();
        let manifest = read_manifest(&outputs)?;
        let digests = manifest
            .output_artifacts
            .into_iter()
            .map(|table| {
                let name = Path::new(&table.path)
                    .file_name()
                    .context("module output has no filename")?;
                Ok((name.to_string_lossy().into_owned(), table.checksum))
            })
            .collect::<Result<BTreeMap<_, _>>>()?;
        Ok(json!({
            "workflow": "module_enrichment", "genes": genes, "samples": self.samples,
            "top_reported": top, "block_rows": self.block_rows, "threads": self.threads,
            "method":"spearman", "permutations":permutations, "seed":42,
            "module_wall_seconds": elapsed.as_secs_f64(), "input_bytes": matrix.metadata()?.len(),
            "output_bytes": output_bytes(outputs.iter().map(|(_, path)| path))?,
            "statistics": manifest.parameters["graph_statistics"], "modules": manifest.parameters["modules"],
            "resource_estimate": manifest.parameters["admission"], "output_sha256": digests,
            "profile": profile(),
        }))
    }
}

fn profile() -> &'static str {
    if cfg!(debug_assertions) {
        "debug"
    } else {
        "release"
    }
}

fn read_manifest(outputs: &[rnaa_storage::model::StageOutput]) -> Result<StageManifest> {
    let path = &outputs.last().context("missing manifest")?.1;
    Ok(serde_json::from_slice(&fs::read(path)?)?)
}

fn output_bytes<'a>(paths: impl IntoIterator<Item = &'a PathBuf>) -> Result<u64> {
    paths.into_iter().try_fold(0_u64, |total, path| {
        let bytes = path.metadata()?.len();
        ensure!(bytes > 0, "empty probe output {}", path.display());
        total
            .checked_add(bytes)
            .context("probe output size overflow")
    })
}

fn annotate(annotation: &Path, tables: Vec<PathBuf>, fence: &Fence<'_>) -> Result<Value> {
    let tables = tables
        .into_iter()
        .filter_map(|path| {
            let name = path.file_name()?.to_str()?;
            let kind = [
                ArtifactKind::CorrEdges,
                ArtifactKind::CorrModules,
                ArtifactKind::EnrichmentTable,
            ]
            .into_iter()
            .find(|kind| correlation_annotation_output((*kind, name)).is_some())?;
            Some((kind, path))
        })
        .collect::<Vec<_>>();
    let plan = preflight_correlation_annotations(&tables, annotation, fence)?
        .context("no correlation tables to annotate")?;
    let paths: Vec<_> = annotate_correlation_with_plan(&plan, fence)?
        .into_iter()
        .map(|(_, path)| path)
        .collect();
    ensure!(
        output_bytes(&paths)? <= plan.output_bytes(),
        "annotation exceeded its disk estimate"
    );
    Ok(
        json!({"execution_bytes": plan.memory_bytes(), "output_limit_bytes": plan.output_bytes(), "outputs": paths}),
    )
}

fn matrix_input(path: &Path, fence: &Fence<'_>) -> Result<(ManifestArtifact, u64)> {
    let admission = MatrixReadAdmission::capture(path)?;
    Ok((
        admission.snapshot_checked("MATRIX", fence)?,
        admission.request().memory_bytes,
    ))
}

fn select(
    matrix: &Path,
    selector: &str,
    output: Option<&Path>,
    fence: &Fence<'_>,
) -> Result<Value> {
    let spec = selector.parse()?;
    let (matrix, inspection_bytes) = matrix_input(matrix, fence)?;
    let plan = preflight_gene_selection(&matrix, None, &spec, fence)?
        .context("benchmark requires a filtered selection")?;
    if let Some(output) = output
        && select_genes(&plan, output, fence)? != output
    {
        bail!("benchmark selector must write a subset of the input");
    }
    Ok(
        json!({"inspection_bytes":inspection_bytes, "execution_bytes":plan.memory_bytes(),
        "output_limit_bytes":plan.output_bytes()}),
    )
}

fn adjust(
    matrix: &Path,
    sheet: &Path,
    design: &Path,
    project: Option<&Path>,
    fence: &Fence<'_>,
) -> Result<Value> {
    let schema = MetadataConfig::default();
    let model = serde_json::from_reader(BufReader::new(File::open(design)?))?;
    let (matrix, inspection_bytes) = matrix_input(matrix, fence)?;
    let plan = preflight_adjustment(&matrix, sheet, Some(&model), &schema, fence)?;
    if let Some(project) = project {
        let paths = ProjectPaths::new(project);
        fs::create_dir_all(&paths.corr_dir)?;
        adjust_matrix(&plan, Some(&model), &schema, &paths, fence)?;
    }
    Ok(
        json!({"inspection_bytes":inspection_bytes, "execution_bytes":plan.memory_bytes(),
        "matrix_limit_bytes":plan.matrix_output_bytes(), "model_limit_bytes":plan.model_output_bytes(),
        "coefficients":model.coefficient_names.len()}),
    )
}

fn synthetic_matrix(
    genes: usize,
    samples: usize,
) -> Result<(tempfile::TempDir, ProjectPaths, PathBuf)> {
    let root = tempfile::tempdir()?;
    let paths = ProjectPaths::new(root.path());
    paths.ensure_layout()?;
    let matrix = root.path().join("input.tsv");
    let mut writer = BufWriter::new(File::create(&matrix)?);
    write!(writer, "gene_id")?;
    for sample in 0..samples {
        write!(writer, "\tsample{sample}")?;
    }
    writeln!(writer)?;
    for gene in 0..genes {
        write!(writer, "gene{gene:07}")?;
        for sample in 0..samples {
            let value = ((gene as u64 + 1)
                .wrapping_mul(6364136223846793005)
                .wrapping_add((sample as u64).wrapping_mul(1442695040888963407)))
            .rotate_left((sample % 63) as u32)
                % 100000;
            write!(writer, "\t{value}")?;
        }
        writeln!(writer)?;
    }
    writer.flush()?;
    Ok((root, paths, matrix))
}

fn write_pathways(path: &Path, genes: usize, pathways: usize, members: usize) -> Result<()> {
    let mut output = BufWriter::new(File::create(path)?);
    for index in 0..pathways {
        if index == 0 {
            write!(output, "PROBE\tsynthetic")?;
        } else {
            write!(output, "PROBE{index:07}\tsynthetic")?;
        }
        let first = index % genes;
        for offset in 0..members {
            let gene = (first + offset) % genes;
            write!(output, "\tgene{gene:07}")?;
        }
        writeln!(output)?;
    }
    output.flush()?;
    Ok(())
}
