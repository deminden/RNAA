//! Bootstrap samples as one compact matrix for each biological sample.
//!
//! A column is one estimate of all transcripts together, so it keeps how their
//! uncertainties depend on each other. The runs of a sample are added up.
use super::{
    drawn::{Drawn, publish},
    kallisto::{check_number, runs_in},
};
use crate::{
    analysis::{
        draw_cache::{DrawCache, Origin},
        draws,
    },
    cli::ExportArgs,
    context::ProjectCtx,
    quality::count_blocked,
};
use anyhow::{Context, Result, bail};
use rnaa_formats::run_draws::{self, RunDraws, Sums};
use rnaa_ingest::quant::{
    Kallisto,
    classes::{RunClasses, kept_seed, run_seed},
    write_draws,
};
use rnaa_storage::{
    Fence, ManifestArtifact, QuantArtifacts, RunState,
    cohorts::BiologicalSample,
    config::Deseq2Config,
    resources::{ExecutionResources, ResourceRequest},
    util::{sanitize_basename, some_of},
};
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::{Path, PathBuf},
    sync::{
        Mutex,
        atomic::{AtomicUsize, Ordering},
    },
};

const INDEX: &str = "samples.tsv";

/// How many samples to draw, for which part of the biological samples, and where to keep
/// what later tests need.
pub(crate) struct Wanted {
    samples: u32,
    shard: Option<(usize, usize)>,
    cache: Option<DrawCache>,
    /// Whether to keep the values of each run too.
    per_run_values: bool,
}

impl Wanted {
    pub fn of(args: &ExportArgs) -> Result<Self> {
        check_number(args.bootstraps)?;
        let directory = args.bootstrap_cache.as_deref();
        Ok(Self {
            samples: args.bootstraps,
            shard: args.shard,
            cache: directory.map(DrawCache::at),
            per_run_values: args.per_run_values,
        })
    }
}

/// `2/8` is the second of eight parts.
pub(crate) fn parse_shard(text: &str) -> Result<(usize, usize), String> {
    let parts = text.split_once('/');
    parts
        .and_then(|(part, parts)| Some((part.parse().ok()?, parts.parse().ok()?)))
        .filter(|(part, parts)| (1..=*parts).contains(part))
        .ok_or_else(|| "a part is written as I/N, such as 2/8".into())
}

struct Sample {
    name: String,
    file: PathBuf,
    /// With the seed of the run, or nothing for the one in its file.
    runs: Vec<(QuantArtifacts, Option<u64>)>,
}

/// All that the matrix of a sample follows from. It stands in `SAMPLE.json` and in the
/// file itself, at `aux/call`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
struct Description {
    sample: String,
    draws: u32,
    /// Draws of the same runs with the same method and kallistors are equal, so that more
    /// of them continue those that exist.
    method: u32,
    kallistors: String,
    /// Names and lengths of the transcripts in the order of the rows of `est_counts`.
    transcripts_sha256: String,
    /// The index that the runs were counted with, where it is known.
    #[serde(skip_serializing_if = "Option::is_none")]
    reference_index_sha256: Option<String>,
    runs: Vec<DrawnRun>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
struct DrawnRun {
    run: String,
    /// A text, because many programs round numbers of this size.
    seed: String,
    classes_sha256: String,
    abundance_sha256: String,
    reads: u64,
}

/// `SAMPLE.json`, which is written after the matrix.
#[derive(Serialize, Deserialize)]
struct Complete {
    #[serde(flatten)]
    description: Description,
    file: String,
    sha256: String,
    /// The values of each run, if they were wanted and there are several.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    per_run_values: Option<Part>,
}

#[derive(Serialize, Deserialize)]
struct Part {
    file: String,
    sha256: String,
}

/// All counted runs of a project, pooled as tests of genes pool them.
pub(super) fn of_project(
    project: ProjectCtx<'_>,
    resources: &ExecutionResources,
    directory: &Path,
    wanted: &Wanted,
    fence: &Fence<'_>,
) -> Result<()> {
    let ProjectCtx { paths, db, config } = project;
    let paths = paths.with_generation_heads(db)?;
    let mut groups = BTreeMap::<String, Vec<_>>::new();
    let mut open = BTreeMap::<String, Vec<String>>::new();
    let mut runs = db.list_active_runs_for_progress()?;
    let decisions = db.eligibilities_for(runs.iter().map(|run| run.run_accession.as_str()))?;
    runs.retain(|run| count_blocked(std::slice::from_ref(run), config, &decisions) == 0);
    let counted = runs.iter().filter(|run| run.state == RunState::QuantDone);
    let mut passing = counted.map(|run| run.run_accession.clone()).collect();
    crate::count_limits::apply(&paths, &config.qc, &runs, &mut passing, fence)?;
    for run in runs {
        // Tests leave out those that fail too.
        if run.state == RunState::QuantDone && !passing.contains(&run.run_accession) {
            continue;
        }
        let sample = BiologicalSample::for_run(&run)?.id;
        if run.state != RunState::QuantDone {
            open.entry(sample).or_default().push(run.run_accession);
            continue;
        }
        let run = run.run_accession.as_str();
        let seed = run_seed(config.quant.bootstrap_seed, run);
        let files = QuantArtifacts::for_run(&paths, run);
        groups.entry(sample).or_default().push((files, Some(seed)));
    }
    // A sum without some of the runs would look like the whole sample.
    let incomplete: Vec<_> = open
        .iter()
        .filter(|(sample, _)| groups.remove(*sample).is_some())
        .map(|(sample, runs)| format!("{sample} ({})", runs.join(", ")))
        .collect();
    let index = db
        .selected_reference()?
        .map(|selection| selection.index.checksum.clone());
    let limits = resources.limits();
    let threads = usize::try_from(limits.cpu_threads)?;
    if !groups.is_empty() || incomplete.is_empty() {
        write(
            directory,
            groups,
            (wanted, index),
            (threads, limits.memory_bytes),
            |bytes| {
                let request = ResourceRequest::compute(limits.cpu_threads, bytes);
                resources.reserve("export of draws", request, fence)
            },
        )?;
    }
    let names: Vec<_> = incomplete.iter().map(String::as_str).collect();
    anyhow::ensure!(
        names.is_empty(),
        "{} sample(s) have no draws, because some of their runs are not counted: {}. Count these runs, or take them out with `rnaa remove`",
        names.len(),
        some_of(&names)
    );
    Ok(())
}

/// Runs in directories, without a project. `table` names the sample of each run.
pub(crate) fn of_directories(
    directories: &[PathBuf],
    table: Option<&Path>,
    directory: &Path,
    wanted: &Wanted,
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
    write(directory, groups, (wanted, None), (threads, memory), |_| {
        Ok(())
    })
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
    (wanted, index): (&Wanted, Option<String>),
    (threads, memory): (usize, u64),
    reserve: impl FnOnce(u64) -> Result<Claim>,
) -> Result<()> {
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
    let mut groups = groups
        .into_iter()
        .map(|(name, runs)| {
            let file = format!("{}.h5", sanitize_basename(&name));
            let file = directory.join(file);
            for file in [&file, &runs_file(&file)] {
                anyhow::ensure!(
                    names.insert(file.clone()),
                    "two samples would have the file {}",
                    file.display()
                );
            }
            Ok(Sample { name, file, runs })
        })
        .collect::<Result<Vec<_>>>()?;
    let mut table = INDEX.to_owned();
    if let Some((part, parts)) = wanted.shard {
        table = format!("samples.{part}-of-{parts}.tsv");
        let mut place = 0..;
        groups.retain(|_| place.next().is_some_and(|place| place % parts == part - 1));
    }
    fs::create_dir_all(directory)?;
    let classes = groups
        .iter()
        .flat_map(|sample| &sample.runs)
        .map(|(run, _)| run.classes.as_path());
    // A run, and the sum of those before it.
    let mut each = 2;
    if wanted.per_run_values {
        // All of them, and the file.
        each += groups
            .iter()
            .map(|sample| sample.runs.len())
            .max()
            .unwrap_or(0) as u64;
    }
    each *= draws::bytes_each(classes, (wanted.samples, true))?;
    let workers = draws::workers(threads, each, memory, groups.len());
    let _claim = reserve(each * workers as u64)?;
    let written = Mutex::new(BTreeMap::new());
    let kept = AtomicUsize::new(0);
    draws::each(
        &groups,
        threads,
        workers,
        |sample| &sample.name,
        |sample, threads| {
            let (entry, was_there) = write_sample(sample, (wanted, index.as_deref()), threads)
                .with_context(|| format!("no draws for sample {}", sample.name))?;
            kept.fetch_add(usize::from(was_there), Ordering::Relaxed);
            written.lock().unwrap().insert(sample.name.clone(), entry);
            Ok(())
        },
    )?;
    let written = written.into_inner().unwrap();
    let mut text = String::from("sample\tfile\tdraws\treads\truns\tsha256\n");
    for sample in &groups {
        let Complete {
            description,
            file,
            sha256,
            ..
        } = &written[&sample.name];
        let reads: u64 = description.runs.iter().map(|run| run.reads).sum();
        let runs: Vec<_> = description.runs.iter().map(|run| &*run.run).collect();
        text += &format!(
            "{}\t{file}\t{}\t{reads}\t{}\t{sha256}\n",
            sample.name,
            description.draws,
            runs.join(",")
        );
    }
    let table = directory.join(table);
    publish(&table, |staged| Ok(fs::write(staged, &text)?))?;
    println!("samples\t{}", groups.len());
    println!("already_there\t{}", kept.into_inner());
    println!("index\t{}", table.display());
    Ok(())
}

/// Samples of one run from its directory, as `RUN.h5` and `RUN.json` in `target`.
pub(crate) fn draw_run(
    run: &str,
    source: &Path,
    target: &Path,
    (samples, seed): (u32, u64),
    threads: usize,
) -> Result<()> {
    let files = QuantArtifacts::in_directory(run, source.into());
    anyhow::ensure!(
        files.classes.exists(),
        "{run} has no read classes to draw from"
    );
    let sample = Sample {
        name: run.into(),
        file: target.join(format!("{run}.h5")),
        runs: vec![(files, Some(seed))],
    };
    let wanted = Wanted {
        samples,
        shard: None,
        cache: None,
        per_run_values: false,
    };
    write_sample(&sample, (&wanted, None), threads).map(drop)
}

/// Memory that this takes at most.
pub(crate) fn bytes_of_run(source: &Path, samples: u32) -> Result<u64> {
    let classes = source.join(QuantArtifacts::CLASSES);
    draws::bytes_each([classes.as_path()], (samples, true))
}

fn digest(path: &Path) -> Result<String> {
    Ok(ManifestArtifact::snapshot_checked("FILE", path, &Fence::never())?.checksum)
}

impl Wanted {
    /// The numbers of samples whose summaries others may ask for.
    fn summaries(&self, origin: &Origin) -> Vec<Origin> {
        let usual = Deseq2Config::usual_draws().into_iter();
        let numbers: BTreeSet<_> = usual
            .filter(|&number| number <= self.samples)
            .chain((self.samples > 1).then_some(self.samples))
            .collect();
        let of = |samples| Origin {
            samples,
            ..origin.clone()
        };
        numbers.into_iter().map(of).collect()
    }
}

/// What an earlier command wrote for this sample, if it is complete and the same.
fn known_sample(
    sample: &Sample,
    wanted: &Wanted,
    origins: &[Origin],
    with_runs: bool,
) -> Result<Option<Complete>> {
    let Ok(known) = read_complete(&sample.file.with_extension("json")) else {
        return Ok(None);
    };
    let is = |path: &Path, sha256: &str| digest(path).is_ok_and(|now| now == sha256);
    let runs_file = runs_file(&sample.file);
    let has_runs = || {
        let part = known.per_run_values.as_ref();
        part.is_some_and(|part| is(&runs_file, &part.sha256))
    };
    let current = known.description.is_of(origins, wanted.samples)
        && is(&sample.file, &known.sha256)
        && (!with_runs || has_runs());
    let cached = || {
        let mut all = origins.iter().flat_map(|origin| wanted.summaries(origin));
        wanted
            .cache
            .as_ref()
            .is_none_or(|cache| all.all(|origin| cache.has(&origin).unwrap_or(false)))
    };
    Ok((current && cached()).then_some(known))
}

/// The complete file of a sample, and whether it was there before.
fn write_sample(
    sample: &Sample,
    (wanted, index): (&Wanted, Option<&str>),
    threads: usize,
) -> Result<(Complete, bool)> {
    let fence = &Fence::never();
    let mut origins = Vec::new();
    for (run, seed) in &sample.runs {
        let seed = match seed {
            Some(seed) => *seed,
            None => seed_of(run)?,
        };
        let files = (run.classes.as_path(), run.abundance_h5.as_path());
        let drawn = (wanted.samples, seed);
        origins.push(Origin::of(&run.run_accession, files, drawn, fence)?);
    }
    let record = sample.file.with_extension("json");
    let runs_file = runs_file(&sample.file);
    let with_runs = wanted.per_run_values && sample.runs.len() > 1;
    if let Some(known) = known_sample(sample, wanted, &origins, with_runs)? {
        return Ok((known, true));
    }

    let mut sum: Option<Drawn> = None;
    let mut runs = Vec::new();
    let mut values = with_runs.then(|| RunDraws::new(wanted.samples as usize));
    for ((run, _), origin) in sample.runs.iter().zip(&origins) {
        let drawn = Drawn::new(run, wanted.samples, Some(origin.seed), threads, fence)
            .with_context(|| format!("run {}", run.run_accession))?;
        if let Some(cache) = &wanted.cache {
            for origin in wanted.summaries(origin) {
                let samples = &drawn.samples[..origin.samples as usize];
                let summary = RunClasses::summary_of(samples, origin.seed)?;
                let mut file = tempfile::NamedTempFile::new()?;
                summary.write(file.as_file_mut(), fence)?;
                cache.put(&origin, file.path(), fence)?;
            }
        }
        runs.push(DrawnRun {
            run: origin.run.clone(),
            seed: origin.seed.to_string(),
            classes_sha256: origin.classes_sha256.clone(),
            abundance_sha256: origin.abundance_sha256.clone(),
            reads: drawn.with_table(|table| Ok(table.processed))?,
        });
        if let Some(values) = &mut values {
            drawn.with_table(|table| {
                let (lengths, counts) = (table.effective_lengths, table.counts);
                values.add(&origin.run, lengths, counts, &drawn.samples);
                Ok(())
            })?;
        }
        match &mut sum {
            None => sum = Some(drawn),
            Some(sum) => sum.pool(drawn)?,
        }
    }
    let mut sum = sum.context("a sample has no runs")?;
    let origin = &origins[0];
    let description = Description {
        sample: sample.name.clone(),
        draws: wanted.samples,
        method: origin.method,
        kallistors: origin.kallistors.clone(),
        transcripts_sha256: sum.transcripts_sha256(),
        reference_index_sha256: index
            .map(str::to_owned)
            .or_else(|| super::kallisto::index_of(&sample.runs[0].0)),
        runs,
    };
    let per_run_values = values
        .map(|values| {
            publish(&runs_file, |staged| {
                values.write(staged, &description.transcripts_sha256)?;
                let check = |table: Kallisto<'_>| {
                    let sums = Sums {
                        counts: table.counts,
                        effective_lengths: table.effective_lengths,
                        samples: &sum.samples,
                    };
                    run_draws::check(staged, &sums)
                };
                sum.with_table(check)
                    .context("the values of the runs do not give those of the sample")
            })?;
            anyhow::Ok(Part {
                file: name_of(&runs_file),
                sha256: digest(&runs_file)?,
            })
        })
        .transpose()?;
    sum.describe(serde_json::to_string(&description)?);
    publish(&sample.file, |staged| {
        sum.with_table(|table| write_draws(staged, table, &sum.samples))
    })?;
    let complete = Complete {
        description,
        file: name_of(&sample.file),
        sha256: digest(&sample.file)?,
        per_run_values,
    };
    publish(&record, |staged| {
        Ok(fs::write(staged, serde_json::to_vec_pretty(&complete)?)?)
    })?;
    Ok((complete, false))
}

/// The values of each run stand beside the file of their sample.
fn runs_file(sample: &Path) -> PathBuf {
    sample.with_extension("runs.h5")
}

fn name_of(path: &Path) -> String {
    let name = path.file_name().unwrap_or_default();
    name.to_string_lossy().into_owned()
}

fn read_complete(path: &Path) -> Result<Complete> {
    Ok(serde_json::from_slice(&fs::read(path)?)?)
}

/// The seed that the project had when it counted the run.
fn seed_of(run: &QuantArtifacts) -> Result<u64> {
    kept_seed(&run.classes, &run.run_accession)?.context("the classes name no seed")
}

impl Description {
    fn is_of(&self, origins: &[Origin], draws: u32) -> bool {
        self.draws == draws
            && self.runs.len() == origins.len()
            && self.runs.iter().zip(origins).all(|(run, origin)| {
                (self.method, &self.kallistors) == (origin.method, &origin.kallistors)
                    && (&run.run, &run.seed) == (&origin.run, &origin.seed.to_string())
                    && run.classes_sha256 == origin.classes_sha256
                    && run.abundance_sha256 == origin.abundance_sha256
            })
    }
}
