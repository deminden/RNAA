//! One directory per run with its counts and manifests under stable names.
use super::*;
use rnaa_stages::tximport::gene_counts;
use rnaa_storage::{
    Fence, QuantArtifacts, RunRecord, RunState, StageManifest,
    eligibility::EligibilityState,
    generations::GenerationHead,
    references::ReferenceSelection,
    resources::{ExecutionResources, ResourceRequest},
};
use std::{
    collections::HashMap,
    fs::{self, File},
    io::{BufRead, BufReader, BufWriter, Write},
};

pub(super) const DESCRIPTION: &str = "rnaa_run.json";
const GENE_COUNTS: &str = "gene_counts.tsv";
const EXCLUDED: &str = "excluded";
const EXCLUDED_TABLE: &str = "excluded_runs.tsv";
/// One decoded abundance table, the gene tables and their text.
const MEMORY: u64 = 1024 * MIB;

#[derive(Serialize)]
struct Description<'a> {
    schema_version: u32,
    rnaa_version: &'static str,
    run_accession: &'a str,
    sample_accession: Option<&'a str>,
    study_accession: &'a str,
    library_layout: &'a str,
    reference_id: &'a str,
    reference_index_sha256: &'a str,
    /// Changes when the run is counted again.
    quantification: &'a str,
    /// Fragments of transcripts that the reference assigns to no gene.
    est_counts_without_gene: f64,
    files: Vec<DescribedFile>,
}

#[derive(Serialize)]
struct DescribedFile {
    name: String,
    bytes: u64,
    sha256: String,
}

#[derive(serde::Deserialize)]
struct Exported {
    quantification: String,
}

struct Reference {
    selection: ReferenceSelection,
    manifest: ManifestArtifact,
    names: HashMap<String, String>,
}

impl Reference {
    fn read(db: &Database, fence: &Fence<'_>) -> Result<Self> {
        let selection = db
            .selected_reference()?
            .context("this project has no prepared reference")?;
        let outputs = db
            .verified_generation_outputs(&selection.generation, fence)?
            .context("the prepared reference failed verification")?;
        let manifest = outputs
            .into_iter()
            .find(|file| file.kind == ArtifactKind::Manifest.as_str())
            .context("the prepared reference has no manifest")?;
        let mut names = HashMap::new();
        for line in BufReader::new(File::open(selection.annotation.path())?).lines() {
            let line = line?;
            let mut fields = line.split('\t');
            if let (Some(gene), Some(name)) = (fields.next(), fields.next()) {
                names.insert(gene.to_owned(), name.to_owned());
            }
        }
        Ok(Self {
            selection,
            manifest,
            names,
        })
    }
}

/// The committed files of a run that are exported, with their exported names.
fn sources(
    db: &Database,
    run: &RunRecord,
    reference: &Reference,
    fence: &Fence<'_>,
) -> Result<(GenerationHead, Vec<(&'static str, ManifestArtifact)>)> {
    let accession = &run.run_accession;
    let quant = db
        .generation_head(OutputGroup::Quant, accession)?
        .with_context(|| format!("{accession} has no counts from RNAA"))?;
    let mut files = Vec::new();
    for (group, manifest) in [
        (OutputGroup::Quant, "manifests/quant.json"),
        (OutputGroup::Preprocess, "manifests/preprocess.json"),
        (OutputGroup::Extract, "manifests/extract.json"),
        (OutputGroup::Download, "manifests/download.json"),
    ] {
        let Some(head) = db.generation_head(group, accession)? else {
            continue;
        };
        let outputs = db
            .verified_generation_outputs(&head, fence)?
            .with_context(|| format!("the {group} result of {accession} failed verification"))?;
        for file in outputs {
            let name = file.path().file_name().and_then(|name| name.to_str());
            let exported = match name {
                _ if file.kind == ArtifactKind::Manifest.as_str() => manifest,
                Some("fasterp.json") => "fasterp.json",
                Some(name) if group == OutputGroup::Quant => {
                    let Some(name) = [
                        QuantArtifacts::ABUNDANCE_H5,
                        QuantArtifacts::UNIQUE_COUNTS,
                        QuantArtifacts::BOOTSTRAP_SUMMARY,
                        QuantArtifacts::BOOTSTRAPS,
                        QuantArtifacts::CLASSES,
                        QuantArtifacts::RUN_INFO,
                    ]
                    .into_iter()
                    .find(|known| *known == name) else {
                        continue;
                    };
                    name
                }
                _ => continue,
            };
            files.push((exported, file));
        }
    }
    files.push(("manifests/reference.json", reference.manifest.clone()));
    Ok((quant, files))
}

fn write_gene_counts(
    path: &Path,
    abundance: &ManifestArtifact,
    reference: &Reference,
    fence: &Fence<'_>,
) -> Result<f64> {
    let (genes, unmapped) = gene_counts(abundance, &reference.selection.mapping, fence)?;
    let mut output = BufWriter::new(File::create_new(path)?);
    writeln!(output, "gene_id\tgene_name\test_counts\ttpm")?;
    for gene in genes {
        let name = reference
            .names
            .get(&gene.gene_id)
            .map_or("", String::as_str);
        writeln!(
            output,
            "{}\t{name}\t{}\t{}",
            gene.gene_id, gene.est_counts, gene.tpm
        )?;
    }
    output.flush()?;
    Ok(unmapped)
}

/// Replace the directory of a run as a whole, unless it has the same counts.
fn export_run(
    db: &Database,
    run: &RunRecord,
    reference: &Reference,
    directory: &Path,
    fence: &Fence<'_>,
) -> Result<bool> {
    let accession = &run.run_accession;
    let target = directory.join(accession);
    let (quant, files) = sources(db, run, reference, fence)?;
    if target.exists() {
        let earlier = fs::read(target.join(DESCRIPTION))
            .ok()
            .and_then(|text| serde_json::from_slice::<Exported>(&text).ok())
            .with_context(|| {
                format!(
                    "{} exists and is not an earlier export of RNAA; move it away",
                    target.display()
                )
            })?;
        if earlier.quantification == quant.generation_id {
            return Ok(false);
        }
    }
    let find = |name: &str| files.iter().find(|(known, _)| *known == name);
    let (_, abundance) = find(QuantArtifacts::ABUNDANCE_H5)
        .with_context(|| format!("{accession} has no native abundance table"))?;
    let (_, manifest) = find("manifests/quant.json").context("counts without a manifest")?;
    let manifest = manifest.read_required_json::<StageManifest>(fence)?;
    let index = manifest.parameters["index_sha256"].as_str();
    if index != Some(&reference.selection.index.checksum) {
        return Err(Condition::InputChanged.with_message(format_args!(
            "{accession} was counted with another reference than the project has now; run `rnaa quant`"
        )));
    }

    let staging = tempfile::Builder::new()
        .prefix(".rnaa-run-")
        .tempdir_in(directory)?;
    // New files and directories get the user's default permissions.
    let staged = staging.path().join(accession);
    fs::create_dir_all(staged.join("manifests"))?;
    let mut described = Vec::new();
    for (name, file) in &files {
        file.copy_into(&mut File::create_new(staged.join(name))?, fence)?;
        described.push(DescribedFile {
            name: (*name).into(),
            bytes: file.bytes,
            sha256: file.checksum.clone(),
        });
    }
    let genes = staged.join(GENE_COUNTS);
    let without_gene = write_gene_counts(&genes, abundance, reference, fence)?;
    let genes = ManifestArtifact::snapshot_checked(GENE_COUNTS, &genes, fence)?;
    described.push(DescribedFile {
        name: GENE_COUNTS.into(),
        bytes: genes.bytes,
        sha256: genes.checksum,
    });
    let description = Description {
        schema_version: 1,
        rnaa_version: env!("CARGO_PKG_VERSION"),
        run_accession: accession,
        sample_accession: run.sample_accession.as_deref(),
        study_accession: &run.study_accession,
        library_layout: run.library_layout.as_str(),
        reference_id: &reference.selection.reference_id,
        reference_index_sha256: &reference.selection.index.checksum,
        quantification: &quant.generation_id,
        est_counts_without_gene: without_gene,
        files: described,
    };
    fs::write(
        staged.join(DESCRIPTION),
        serde_json::to_vec_pretty(&description)?,
    )?;
    fence.check_now()?;
    if target.exists() {
        let old = tempfile::Builder::new()
            .prefix(".rnaa-old-")
            .tempdir_in(directory)?;
        fs::rename(&target, old.path().join("run"))?;
    }
    fs::rename(&staged, &target)?;
    Ok(true)
}

/// Write the trimming reports of the runs that the QC limits exclude, and a
/// table with their rates and the limits that they crossed.
fn export_excluded(db: &Database, directory: &Path, fence: &Fence<'_>) -> Result<usize> {
    let rejected: Vec<_> = db
        .current_eligibilities()?
        .into_iter()
        .filter(|decision| decision.descriptor.state == EligibilityState::Rejected)
        .collect();
    let target = directory.join(EXCLUDED);
    let table = directory.join(EXCLUDED_TABLE);
    let rates: HashMap<_, _> = if rejected.is_empty() {
        HashMap::new()
    } else {
        let runs = db.report_runs(fence)?.into_iter();
        runs.filter_map(|run| Some((run.run_accession, run.qc?)))
            .collect()
    };
    let staging = tempfile::Builder::new()
        .prefix(".rnaa-excluded-")
        .tempdir_in(directory)?;
    let reports = staging.path().join(EXCLUDED);
    fs::create_dir(&reports)?;
    let staged = staging.path().join(EXCLUDED_TABLE);
    let mut output = BufWriter::new(File::create_new(&staged)?);
    writeln!(
        output,
        "run\treason\treads\tpass_rate\tlow_quality\ttoo_short\ttoo_many_n\tlow_complexity\treport"
    )?;
    let mut written = 0;
    for decision in &rejected {
        fence.poll()?;
        let run = &decision.run_accession;
        let Some(qc) = rates.get(run) else {
            continue;
        };
        let mut name = String::new();
        if let Some(evidence) = &decision.descriptor.evidence {
            let file = format!("{run}.fasterp.json");
            evidence
                .report
                .copy_into(&mut File::create_new(reports.join(&file))?, fence)?;
            name = format!("{EXCLUDED}/{file}");
        }
        writeln!(
            output,
            "{run}\t{}\t{}\t{:.4}\t{}\t{}\t{}\t{}\t{name}",
            decision.descriptor.reason.as_deref().unwrap_or_default(),
            qc.reads,
            qc.pass_rate,
            qc.low_quality,
            qc.too_short,
            qc.too_many_n,
            qc.low_complexity,
        )?;
        written += 1;
    }
    output.flush()?;
    drop(output);
    fence.check_now()?;
    // Runs that are not excluded any more must not stay in an earlier export.
    if target.exists() {
        fs::rename(&target, staging.path().join("old"))?;
    }
    if written > 0 {
        fs::rename(&reports, &target)?;
        fs::rename(&staged, &table)?;
    } else if table.exists() {
        fs::rename(&table, staging.path().join("old.tsv"))?;
    }
    Ok(written)
}

/// Write one counted run into `directory`. False if a command still works on it.
pub(crate) fn publish_run(
    db: &Database,
    run: &RunRecord,
    directory: &Path,
    fence: &Fence<'_>,
) -> Result<bool> {
    let reference = Reference::read(db, fence)?;
    let written = db.with_idle_run(&run.run_accession, |db| {
        export_run(db, run, &reference, directory, fence)
    })?;
    Ok(written.is_some())
}

pub(super) fn run(
    ctx: ProjectCtx<'_>,
    resources: &ExecutionResources,
    directory: &Path,
    fence: &Fence<'_>,
) -> Result<()> {
    let ProjectCtx { db, .. } = ctx;
    fs::create_dir_all(directory)?;
    let _claim = resources.reserve(
        "write",
        ResourceRequest::on_disk(1, MEMORY, directory.into(), 512 * MIB),
        fence,
    )?;
    let runs: Vec<_> = db
        .list_active_runs_for_progress()?
        .into_iter()
        .filter(|run| run.state == RunState::QuantDone)
        .collect();
    let excluded = export_excluded(db, directory, fence)?;
    if runs.is_empty() && excluded > 0 {
        println!("runs_written\t0");
        println!("runs_excluded\t{excluded}");
        return Ok(());
    }
    if runs.is_empty() {
        return Err(
            Condition::InvalidInput.with_message("no run has counts yet; run `rnaa quant` first")
        );
    }
    let reference = Reference::read(db, fence)?;
    let mut written = 0;
    for run in &runs {
        fence.poll()?;
        let done = db.with_idle_run(&run.run_accession, |db| {
            export_run(db, run, &reference, directory, fence)
        })?;
        written += usize::from(done.with_context(|| {
            format!("{} is in use by another command; retry", run.run_accession)
        })?);
    }
    println!("runs_written\t{written}");
    println!("runs_unchanged\t{}", runs.len() - written);
    if excluded > 0 {
        println!("runs_excluded\t{excluded}");
    }
    Ok(())
}
