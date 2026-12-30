//! Bootstrap samples as one compact matrix for each biological sample.
//!
//! A column is one estimate of all transcripts together, so it keeps how their
//! uncertainties depend on each other. The runs of a sample are added up.
use super::{
    drawn::{Drawn, publish},
    kallisto::{check_number, runs_in},
};
use crate::{analysis::draws, context::ProjectCtx};
use anyhow::{Context, Result, bail};
use rnaa_ingest::quant::{classes::run_seed, write_draws};
use rnaa_storage::{
    Fence, QuantArtifacts, RunState,
    cohorts::BiologicalSample,
    resources::{ExecutionResources, ResourceRequest},
    util::sanitize_basename,
};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::{Path, PathBuf},
    sync::Mutex,
};

const INDEX: &str = "samples.tsv";

struct Sample {
    name: String,
    file: PathBuf,
    /// With the seed of the run, or nothing for the one in its file.
    runs: Vec<(QuantArtifacts, Option<u64>)>,
}

/// What stands in the index about each file.
struct Written {
    runs: String,
    reads: u64,
}

/// All counted runs of a project, pooled as tests of genes pool them.
pub(super) fn of_project(
    project: ProjectCtx<'_>,
    resources: &ExecutionResources,
    directory: &Path,
    samples: u32,
    fence: &Fence<'_>,
) -> Result<()> {
    let ProjectCtx { paths, db, config } = project;
    let paths = paths.with_generation_heads(db)?;
    let mut groups = BTreeMap::<String, Vec<_>>::new();
    for run in db.list_active_runs_for_progress()? {
        if run.state == RunState::QuantDone {
            let sample = BiologicalSample::for_run(&run)?.id;
            let run = run.run_accession.as_str();
            let seed = run_seed(config.quant.bootstrap_seed, run);
            let files = QuantArtifacts::for_run(&paths, run);
            groups.entry(sample).or_default().push((files, Some(seed)));
        }
    }
    let limits = resources.limits();
    let threads = usize::try_from(limits.cpu_threads)?;
    write(
        directory,
        groups,
        samples,
        (threads, limits.memory_bytes),
        |bytes| {
            let request = ResourceRequest::compute(limits.cpu_threads, bytes);
            resources.reserve("export of draws", request, fence)
        },
    )
}

/// Runs in directories, without a project. `table` names the sample of each run.
pub(crate) fn of_directories(
    directories: &[PathBuf],
    table: Option<&Path>,
    directory: &Path,
    samples: u32,
) -> Result<()> {
    let mut names = table.map(read_table).transpose()?;
    let mut groups = BTreeMap::<String, Vec<_>>::new();
    for run in runs_in(directories)? {
        let sample = match &mut names {
            None => run.run_accession.clone(),
            // Runs that the table leaves out are not wanted.
            Some(names) => match names.remove(&run.run_accession) {
                Some(sample) => sample,
                None => continue,
            },
        };
        groups.entry(sample).or_default().push((run, None));
    }
    if let Some(missing) = names.as_ref().and_then(BTreeMap::first_key_value) {
        bail!(
            "no directory has run {} of the table, and {} other(s)",
            missing.0,
            names.as_ref().map_or(0, |names| names.len() - 1)
        );
    }
    let threads = rnaa_runtime::usage::available_threads();
    let memory = rnaa_storage::resources::ResourceConfig::default()
        .limits()?
        .memory_bytes;
    write(directory, groups, samples, (threads, memory), |_| Ok(()))
}

/// Two columns with the names `run` and `sample`, in any order beside others.
fn read_table(path: &Path) -> Result<BTreeMap<String, String>> {
    let text =
        fs::read_to_string(path).with_context(|| format!("cannot read {}", path.display()))?;
    let mut lines = text.lines();
    let header: Vec<_> = lines.next().unwrap_or_default().split('\t').collect();
    let column = |name: &str| {
        let place = header.iter().position(|column| column.trim() == name);
        place.with_context(|| format!("{} has no column {name:?}", path.display()))
    };
    let (run, sample) = (column("run")?, column("sample")?);
    let mut found = BTreeMap::new();
    for line in lines.filter(|line| !line.trim().is_empty()) {
        let cells: Vec<_> = line.split('\t').map(str::trim).collect();
        let cell = |place: usize| cells.get(place).copied().filter(|cell| !cell.is_empty());
        let (Some(run), Some(sample)) = (cell(run), cell(sample)) else {
            bail!(
                "{} has a line without a run or a sample: {line}",
                path.display()
            );
        };
        if found.insert(run.to_owned(), sample.to_owned()).is_some() {
            bail!("{} has run {run} twice", path.display());
        }
    }
    Ok(found)
}

fn write<Claim>(
    directory: &Path,
    groups: BTreeMap<String, Vec<(QuantArtifacts, Option<u64>)>>,
    samples: u32,
    (threads, memory): (usize, u64),
    reserve: impl FnOnce(u64) -> Result<Claim>,
) -> Result<()> {
    check_number(samples)?;
    anyhow::ensure!(!groups.is_empty(), "no run is counted yet");
    let without: Vec<_> = groups
        .values()
        .flatten()
        .filter(|(run, _)| !run.classes.exists())
        .map(|(run, _)| run.run_accession.as_str())
        .collect();
    if let Some(first) = without.first() {
        bail!(
            "{} run(s) have no read classes to draw from, such as {first}; `rnaa quant --bootstraps 0` counts them again and keeps the classes",
            without.len()
        );
    }
    let mut names = BTreeSet::new();
    let groups = groups
        .into_iter()
        .map(|(name, runs)| {
            let file = format!("{}.h5", sanitize_basename(&name));
            anyhow::ensure!(
                names.insert(file.clone()),
                "two samples would have the file {file}"
            );
            let file = directory.join(file);
            Ok(Sample { name, file, runs })
        })
        .collect::<Result<Vec<_>>>()?;
    fs::create_dir_all(directory)?;
    let classes = groups
        .iter()
        .flat_map(|sample| &sample.runs)
        .map(|(run, _)| run.classes.as_path());
    // A run, and the sum of those before it.
    let each = 2 * draws::bytes_each(classes, (samples, true))?;
    let workers = draws::workers(threads, each, memory, groups.len());
    let _claim = reserve(each * workers as u64)?;
    let written = Mutex::new(BTreeMap::new());
    draws::each(
        &groups,
        threads,
        workers,
        |sample| &sample.name,
        |sample, threads| {
            let entry = write_sample(sample, samples, threads)
                .with_context(|| format!("no draws for sample {}", sample.name))?;
            written.lock().unwrap().insert(sample.name.clone(), entry);
            Ok(())
        },
    )?;
    let written = written.into_inner().unwrap();
    let mut index = String::from("sample\tfile\tdraws\treads\truns\n");
    for sample in &groups {
        let entry = &written[&sample.name];
        let file = sample.file.file_name().unwrap_or_default();
        index += &format!(
            "{}\t{}\t{samples}\t{}\t{}\n",
            sample.name,
            file.display(),
            entry.reads,
            entry.runs
        );
    }
    publish(&directory.join(INDEX), |staged| {
        Ok(fs::write(staged, &index)?)
    })?;
    println!("samples\t{}", groups.len());
    println!("index\t{}", directory.join(INDEX).display());
    Ok(())
}

fn write_sample(sample: &Sample, samples: u32, threads: usize) -> Result<Written> {
    let fence = &Fence::never();
    let mut sum: Option<Drawn> = None;
    for (run, seed) in &sample.runs {
        let drawn = Drawn::new(run, samples, *seed, threads, fence)
            .with_context(|| format!("run {}", run.run_accession))?;
        match &mut sum {
            None => sum = Some(drawn),
            Some(sum) => sum.pool(drawn)?,
        }
    }
    let sum = sum.context("a sample has no runs")?;
    publish(&sample.file, |staged| {
        sum.with_table(|table| write_draws(staged, table, &sum.samples))
    })?;
    let runs: Vec<_> = sample
        .runs
        .iter()
        .map(|(run, _)| run.run_accession.as_str())
        .collect();
    Ok(Written {
        runs: runs.join(","),
        reads: sum.with_table(|table| Ok(table.processed))?,
    })
}
