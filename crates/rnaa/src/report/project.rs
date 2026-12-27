//! A project report reads sealed results and reports current run diagnostics.
use super::{
    modules, qc,
    tables::{Tables, cell},
    write_de,
};
use crate::cli::ReportArgs;
use anyhow::{Context, Result, bail};
use rnaa_storage::{
    Database, Fence, ManifestArtifact, ProjectConfig,
    error::Condition,
    generations::{GenerationHead, GenerationMetadataPlan, GenerationStorePin, OutputGroup},
    resources::{ExecutionResources, ReservationOwner, ResourceRequest},
    util::publish_file,
};
use serde::Deserialize;
use std::{collections::BTreeMap, fmt::Write as _, fs, io::Write as _, path::Path};

pub(super) fn run(root: &Path, args: ReportArgs) -> Result<()> {
    let root = fs::canonicalize(root)?;
    let db = Database::open_read_only_inspection(&root)?;
    let config = ProjectConfig::load(&root.join("rnaa.toml"))?;
    let out = args.out.unwrap_or_else(|| root.join("reports/project.md"));
    let parent = out
        .parent()
        .filter(|parent| !parent.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    let fence = &Fence::never();
    let resources = ExecutionResources::open(
        &config.resources,
        ReservationOwner::new(root, "report", uuid::Uuid::new_v4().to_string(), None),
    )?;

    let plan = db.report_metadata_plan()?;
    let db = db.with_inspection_limits(plan.limits)?;
    let inspect = resources.reserve(
        "inspect",
        ResourceRequest::compute(1, plan.memory_bytes),
        fence,
    )?;
    let scan = ProjectResults::load(&db)?;
    let top = args.top.max(1);
    let work = scan.render_request(&plan, parent, top)?;
    let output_limit = work.disk_bytes()?;
    let heads: Vec<_> = scan
        .0
        .into_iter()
        .map(|generation| generation.head)
        .collect();
    drop(inspect);

    let _work = resources.reserve("render", work.clone(), fence)?;
    let _pin = GenerationStorePin::acquire(db.path(), fence)?;
    let sources = ProjectResults::load(&db)?;
    if !sources
        .0
        .iter()
        .map(|generation| &generation.head)
        .eq(&heads)
        || sources.render_request(&plan, parent, top)? != work
    {
        return Err(Condition::InputChanged
            .with_message("project analysis changed during report admission; retry"));
    }
    let text = sources.render(&db, args.alpha, top, fence)?;
    if text.len() as u64 > output_limit {
        return Err(Condition::ResourceRefused
            .with_message("project report exceeds its admitted output size"));
    }
    fs::create_dir_all(parent)?;
    publish_file(&out, |staged| Ok(staged.write_all(text.as_bytes())?), fence)?;
    println!("{}", out.display());
    Ok(())
}

struct ReportGeneration {
    head: GenerationHead,
    files: Vec<ManifestArtifact>,
}

struct ProjectResults(Vec<ReportGeneration>);

impl ProjectResults {
    fn load(db: &Database) -> Result<Self> {
        let mut generations = Vec::new();
        for group in [OutputGroup::De, OutputGroup::Corr] {
            if let Some((head, files)) = db.selected_generation_outputs(group, db.project_id())? {
                generations.push(ReportGeneration { head, files });
            }
        }
        Ok(Self(generations))
    }

    fn render_request(
        &self,
        metadata: &GenerationMetadataPlan,
        parent: &Path,
        top: usize,
    ) -> Result<ResourceRequest> {
        // The metadata plan already accounts for the running process.
        // Price decoded tables, reader buffers and generated text below.
        let mut memory = u128::from(metadata.memory_bytes);
        // The Markdown cap allows for long identifiers and all requested top rows.
        let mut disk = u128::from(metadata.limits.max_json_bytes) + 64 * 1024;
        for file in self
            .0
            .iter()
            .flat_map(|generation| &generation.files)
            .filter(|file| {
                matches!(file.kind.as_str(), "SIZE_FACTORS" | "DE_TABLE" | "MANIFEST")
                    || Path::new(&file.path)
                        .file_stem()
                        .and_then(|stem| stem.to_str())
                        .is_some_and(|name| {
                            matches!(name, "sample_metadata" | "module_membership" | "module_ora")
                        })
            })
        {
            let bytes = file.bytes as u128;
            // DE streams one numeric window and retains at most twice `top`
            // entries. A physical f64 column bounds the number of rows. Price
            // labels and Markdown separately from tuples, spare capacity and
            // sorting scratch. For text tables the complete size also bounds
            // the parser's largest possible record and retained metadata.
            let working = if file.kind == "DE_TABLE" {
                let rows = (bytes / 8).min(2 * top as u128);
                12 * bytes + 128 * rows
            } else {
                40 * bytes
            };
            memory += working;
            disk += 4 * bytes;
        }
        Ok(ResourceRequest::on_disk(
            1,
            memory
                .try_into()
                .context("report memory allowance overflow")?,
            parent.to_owned(),
            disk.try_into().context("report disk allowance overflow")?,
        ))
    }

    fn render(&self, db: &Database, alpha: f64, top: usize, fence: &Fence<'_>) -> Result<String> {
        let mut out = String::new();
        writeln!(
            out,
            "# RNAA project report\n\nProject `{}`, reported by RNAA {}.",
            db.project_id(),
            env!("CARGO_PKG_VERSION")
        )?;
        if self.0.is_empty() {
            writeln!(out, "\nThe project has no published analysis generations.")?;
        }
        for ReportGeneration { head, .. } in &self.0 {
            if !db.verify_generation_head_checked(head, fence)? {
                return Err(Condition::InputChanged.with_message(format_args!(
                    "selected {} generation failed verification",
                    head.output_group.as_str()
                )));
            }
            writeln!(
                out,
                "\n{} generation `{}` from `{}`.",
                head.output_group.as_str(),
                head.generation_id,
                head.stage
            )?;
        }
        write_runs(&mut out, db, fence)?;
        for ReportGeneration { head, files } in &self.0 {
            match head.output_group {
                OutputGroup::De => {
                    let manifest = read_manifest::<qc::Provenance>(files, head, fence)?;
                    write_de(
                        &mut out,
                        &Tables::Sealed(files, fence),
                        Some(&manifest.parameters),
                        alpha,
                        top,
                    )?;
                    manifest.write_versions(&mut out, manifest.parameters.request.as_ref())?;
                }
                OutputGroup::Corr => {
                    let manifest = read_manifest::<RequestField>(files, head, fence)?;
                    manifest.write_versions(&mut out, manifest.parameters.request.as_ref())?;
                    write_correlation_reference(&mut out, db, head, fence)?;
                    modules(&mut out, &Tables::Sealed(files, fence), top)?;
                }
                _ => {}
            }
        }
        Ok(out)
    }
}

#[derive(Deserialize)]
struct ReportManifest<P> {
    stage: String,
    id: String,
    parameters: P,
    tool_versions: BTreeMap<String, String>,
}

#[derive(Deserialize)]
struct RequestField {
    request: Option<ReportRequest>,
}

#[derive(Deserialize)]
pub(super) struct ReportRequest {
    #[serde(default)]
    engines: BTreeMap<String, String>,
    parameters: Option<ReferenceRelease>,
}

#[derive(Deserialize)]
struct ReferenceRelease {
    release: Option<String>,
}

fn read_manifest<P: serde::de::DeserializeOwned>(
    files: &[ManifestArtifact],
    head: &GenerationHead,
    fence: &Fence<'_>,
) -> Result<ReportManifest<P>> {
    let (path, stage) = if head.output_group == OutputGroup::De {
        (
            head.payload_path
                .join("de")
                .join(&head.subject)
                .join("deseq2_manifest.json"),
            "deseq2",
        )
    } else {
        (
            head.payload_path
                .join("manifests")
                .join(&head.stage)
                .join(format!("{}.json", head.subject)),
            head.stage.as_str(),
        )
    };
    let source = files
        .iter()
        .find(|file| file.kind == "MANIFEST" && Path::new(&file.path) == path)
        .context("project report could not locate the sealed stage manifest")?;
    let manifest: ReportManifest<P> = source.read_required_json(fence)?;
    if manifest.stage != stage || manifest.id != head.subject {
        bail!("report manifest identity differs from its published generation");
    }
    Ok(manifest)
}

impl<P> ReportManifest<P> {
    fn write_versions(&self, out: &mut String, request: Option<&ReportRequest>) -> Result<()> {
        let mut versions = self.tool_versions.iter().collect::<BTreeMap<_, _>>();
        if let Some(request) = request {
            for (tool, version) in &request.engines {
                versions.entry(tool).or_insert(version);
            }
        }
        for (tool, version) in versions {
            if tool != "dependency_lock" {
                writeln!(
                    out,
                    "\n`{}` used `{} {}`.",
                    self.stage,
                    cell(tool),
                    cell(version)
                )?;
            }
        }
        Ok(())
    }
}

fn write_correlation_reference(
    out: &mut String,
    db: &Database,
    head: &GenerationHead,
    fence: &Fence<'_>,
) -> Result<()> {
    let lineage = db.generation_lineage(head)?;
    for dependency in lineage.dependencies {
        // The annotation and mapping are the reference files consumed by correlation.
        if !matches!(dependency.input.kind.as_str(), "ANNOTATION" | "TX2GENE") {
            continue;
        }
        fence.check()?;
        let Some((reference, files)) =
            db.committed_generation_outputs(&dependency.producer_generation_id)?
        else {
            continue;
        };
        if reference.output_group != OutputGroup::Refs {
            continue;
        }
        let manifest = read_manifest::<RequestField>(&files, &reference, fence)?;
        if let Some(release) = manifest
            .parameters
            .request
            .and_then(|request| request.parameters)
            .and_then(|parameters| parameters.release)
        {
            writeln!(
                out,
                "\nCorrelation reference `{}`, release `{}`.",
                cell(&reference.subject),
                cell(&release)
            )?;
        }
        break;
    }
    Ok(())
}

#[derive(Deserialize)]
struct Mapping {
    n_processed: Option<u64>,
    n_pseudoaligned: Option<u64>,
    #[serde(default)]
    rnaa_quant: Option<Details>,
}

#[derive(Deserialize)]
struct Details {
    unique_counts: Option<UniqueFragments>,
    reads: Option<GeneFragments>,
}

#[derive(Deserialize)]
struct GeneFragments {
    processed: u64,
    one_gene: u64,
    several_genes: u64,
}

#[derive(Deserialize)]
struct UniqueFragments {
    unique_forward: u64,
    unique_reverse: u64,
}

fn write_runs(out: &mut String, db: &Database, fence: &Fence<'_>) -> Result<()> {
    let runs = db.report_runs(fence)?;
    if runs.is_empty() {
        return Ok(());
    }
    writeln!(out, "\n## Current runs, preprocessing QC and mapping\n")?;
    writeln!(
        out,
        "Run status and QC describe the current catalog. Mapping rates use the identified quantification generation for each run. One / several genes gives the share of all fragments that fit transcripts of one gene, and of more genes. Unique forward / reverse splits the fragments that belong to a single gene by library orientation, for runs quantified with unique counts.\n"
    )?;
    writeln!(
        out,
        "| Run | Sample accession | State | Preprocess gate | Read pass rate | Pseudoaligned | One / several genes | Unique forward / reverse | Quant generation |\n| --- | --- | --- | --- | ---: | ---: | ---: | ---: | --- |"
    )?;
    for run in runs {
        fence.check()?;
        let qc = run.qc.as_ref();
        let gate = qc.map_or_else(
            || "—".to_owned(),
            |qc| {
                if qc.gate_passed {
                    "Pass".to_owned()
                } else {
                    format!(
                        "Fail{}",
                        qc.gate_reason
                            .as_deref()
                            .map_or_else(String::new, |reason| format!(" ({})", cell(reason)))
                    )
                }
            },
        );
        let pass = qc.map_or_else(
            || "—".to_owned(),
            |qc| format!("{:.1}%", qc.pass_rate * 100.0),
        );
        let (generation, source) = run
            .quantification
            .as_ref()
            .map_or(("—", None), |(id, info)| (id.as_str(), info.as_ref()));
        let [mapping, genes, unique] = mapping_rates(source, fence)?;
        writeln!(
            out,
            "| {} | {} | {} | {gate} | {pass} | {} | {} | {} | {} |",
            cell(&run.run_accession),
            cell(run.sample_accession.as_deref().unwrap_or("—")),
            run.state.as_str(),
            mapping.as_deref().unwrap_or("—"),
            genes.as_deref().unwrap_or("—"),
            unique.as_deref().unwrap_or("—"),
            generation
        )?;
    }
    Ok(())
}

/// The pseudoaligned share, that of fragments of one and more genes, and how unique fragments split by orientation.
fn mapping_rates(
    source: Option<&ManifestArtifact>,
    fence: &Fence<'_>,
) -> Result<[Option<String>; 3]> {
    let Some(source) = source else {
        return Ok([None, None, None]);
    };
    let mapping: Mapping = source.read_required_json(fence)?;
    let (unique, reads) = mapping.rnaa_quant.map_or((None, None), |details| {
        (details.unique_counts, details.reads)
    });
    let genes = reads.filter(|reads| reads.processed > 0).map(|reads| {
        let share = |count: u64| 100.0 * count as f64 / reads.processed as f64;
        let [one, several] = [reads.one_gene, reads.several_genes].map(share);
        format!("{one:.1}% / {several:.1}%")
    });
    let unique = unique.and_then(|unique| {
        let UniqueFragments {
            unique_forward: forward,
            unique_reverse: reverse,
        } = unique;
        let total = forward.checked_add(reverse).filter(|&total| total > 0)?;
        let share = |side: u64| 100.0 * side as f64 / total as f64;
        Some(format!("{:.1}% / {:.1}%", share(forward), share(reverse)))
    });
    let aligned = mapping
        .n_pseudoaligned
        .zip(mapping.n_processed)
        .filter(|(aligned, processed)| *processed > 0 && aligned <= processed)
        .map(|(aligned, processed)| {
            format!(
                "{:.1}% ({aligned}/{processed})",
                100.0 * aligned as f64 / processed as f64
            )
        });
    Ok([aligned, genes, unique])
}
