//! Bootstrap samples of the counted runs of a queue, in the form of `rnaa export --draws`.
//!
//! - `draws/RUN.h5`, `draws/RUN.json`: the samples, and what they were drawn from
//! - `draws/RUN.claim`: a worker draws them now
//! - `draws/RUN.failed`: why that was not possible
//! - `draws-except.txt`: runs that get none; workers before 0.15.2 do not know it
//!
//! Two workers that draw the same run write the same bytes, so a claim only saves time.
use super::{
    files::{Life, Outcome, Queue, names},
    options::{Draws, Options},
};
use crate::export;
use anyhow::{Context, Result, bail};
use rnaa_ingest::quant::classes::run_seed;
use serde::Serialize;
use std::{
    collections::{BTreeMap, BTreeSet, HashSet},
    fs,
    path::{Path, PathBuf},
    time::Duration,
};

const DIRECTORY: &str = "draws";
/// Nobody writes the samples of a run for so long.
const STALE: Duration = Duration::from_secs(3600);
pub(super) const NOT_WANTED: &str =
    "this queue wants no draws; `rnaa queue create QUEUE --draws N` changes that";

/// Runs that get no samples.
pub(super) struct Without<'a> {
    /// Those of a file.
    pub listed: Option<&'a Path>,
    /// All that are counted now.
    pub counted: bool,
}

impl Without<'_> {
    fn runs(&self, queue: &Queue) -> Result<BTreeSet<String>> {
        let mut without = BTreeSet::new();
        if let Some(path) = self.listed {
            let text = fs::read_to_string(path)
                .with_context(|| format!("cannot read {}", path.display()))?;
            let listed: HashSet<_> = accessions(&text).collect();
            let known = queue.listed()?.into_iter().map(|unit| unit.run);
            without.extend(known.filter(|run| listed.contains(run.as_str())));
            if without.is_empty() {
                bail!("no run of {} is in this queue", path.display());
            }
            if without.len() < listed.len() {
                eprintln!(
                    "note: {} of the {} names in {} are not runs of this queue",
                    listed.len() - without.len(),
                    listed.len(),
                    path.display()
                );
            }
        }
        if self.counted {
            let shelf = Shelf::look(queue)?;
            let snapshot = queue.snapshot()?;
            let counted = queue.listed()?.into_iter().map(|unit| unit.run);
            without.extend(counted.filter(|run| {
                snapshot.of(run).outcome() == Some(Outcome::Done) && !shelf.drawn.contains(run)
            }));
        }
        Ok(without)
    }
}

fn accessions(text: &str) -> impl Iterator<Item = &str> {
    text.lines()
        .filter_map(|line| line.split_whitespace().next())
        .filter(|name| !name.starts_with('#') && *name != "run_accession")
}

fn exceptions(queue: &Queue) -> PathBuf {
    queue.root.join("draws-except.txt")
}

/// Wish for samples in a new or an old queue. Those that exist stay valid. Returns how many
/// runs get none.
pub(super) fn want(queue: &Queue, wanted: Draws, without: &Without<'_>) -> Result<usize> {
    export::check_number(wanted.samples)?;
    let mut options = Options::read(queue)?;
    if let Some(known) = options.draws
        && known != wanted
        && !Shelf::look(queue)?.drawn.is_empty()
    {
        bail!(
            "this queue has {} draws of each run with seed {}. To have others, remove {}",
            known.samples,
            known.seed,
            queue.directory(DIRECTORY).display()
        );
    }
    let mut without = without.runs(queue)?;
    without.extend(Shelf::look(queue)?.without);
    if !without.is_empty() {
        // Before the wish, so that no worker begins with them.
        let mut text = without.iter().cloned().collect::<Vec<_>>().join("\n");
        text.push('\n');
        queue.replace(&exceptions(queue), text.as_bytes())?;
    }
    fs::create_dir_all(queue.directory(DIRECTORY))?;
    options.draws = Some(wanted);
    options.write(queue)?;
    Ok(without.len())
}

/// What the directory of the samples holds.
#[derive(Default)]
pub(super) struct Shelf {
    pub drawn: HashSet<String>,
    pub failed: HashSet<String>,
    claimed: HashSet<String>,
    /// Those that get none.
    pub without: HashSet<String>,
}

impl Shelf {
    pub fn look(queue: &Queue) -> Result<Self> {
        let mut shelf = Self::default();
        let without = exceptions(queue);
        if without.exists() {
            let text = fs::read_to_string(&without)?;
            shelf.without = accessions(&text).map(str::to_owned).collect();
        }
        let directory = queue.directory(DIRECTORY);
        if !directory.exists() {
            return Ok(shelf);
        }
        for name in names(&directory)? {
            let Some((run, kind)) = name.rsplit_once('.') else {
                continue;
            };
            let runs = match kind {
                "json" => &mut shelf.drawn,
                "failed" => &mut shelf.failed,
                "claim" => &mut shelf.claimed,
                _ => continue,
            };
            runs.insert(run.to_owned());
        }
        Ok(shelf)
    }

    /// Whether a worker can draw this run now.
    pub fn is_free(&self, queue: &Queue, run: &str, living: &BTreeMap<String, Life>) -> bool {
        let settled = [&self.drawn, &self.failed, &self.without];
        if settled.iter().any(|runs| runs.contains(run)) {
            return false;
        }
        let owner = || fs::read_to_string(file(queue, run, "claim")).ok();
        let lives =
            |owner: String| matches!(living.get(owner.trim()), Some(life) if *life != Life::Gone);
        !(self.claimed.contains(run) && owner().is_some_and(lives))
    }
}

fn file(queue: &Queue, run: &str, kind: &str) -> PathBuf {
    queue.directory(DIRECTORY).join(format!("{run}.{kind}"))
}

pub(super) fn claim(queue: &Queue, run: &str, worker: &str) -> Result<()> {
    queue.replace(&file(queue, run, "claim"), worker.as_bytes())
}

pub(super) fn holds(queue: &Queue, run: &str, worker: &str) -> bool {
    fs::read_to_string(file(queue, run, "claim")).is_ok_and(|owner| owner.trim() == worker)
}

/// The worker does not draw this run any more. With a reason, no other one tries it.
pub(super) fn leave(queue: &Queue, run: &str, reason: Option<&str>) -> Result<()> {
    if let Some(reason) = reason {
        queue.replace(
            &file(queue, run, "failed"),
            format!("{reason}\n").as_bytes(),
        )?;
    }
    match fs::remove_file(file(queue, run, "claim")) {
        // Two workers can draw the same run, if they claim it at the same moment.
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => Ok(()),
        result => result.context("a claim of draws cannot be removed"),
    }
}

/// Remove what a program that was killed while it wrote has left of this run.
pub(super) fn sweep(queue: &Queue, run: &str, older_than: Duration) -> Result<()> {
    let prefixes = ["h5", "json"].map(|kind| export::staged_prefix(&file(queue, run, kind)));
    for entry in fs::read_dir(queue.directory(DIRECTORY))? {
        let entry = entry?;
        let name = entry.file_name();
        let name = name.to_string_lossy();
        if prefixes.iter().any(|prefix| name.starts_with(prefix)) {
            let age = entry.metadata()?.modified()?.elapsed().unwrap_or_default();
            if age >= older_than {
                fs::remove_file(entry.path())?;
            }
        }
    }
    Ok(())
}

/// Try failed ones again: of these runs, or of all.
pub(super) fn retry(queue: &Queue, runs: &[String]) -> Result<usize> {
    let failed = Shelf::look(queue)?.failed;
    let mut back = 0;
    for run in &failed {
        if runs.is_empty() || runs.contains(run) {
            fs::remove_file(file(queue, run, "failed"))?;
            back += 1;
        }
    }
    Ok(back)
}

/// Memory for the samples of a run.
pub(super) fn bytes(queue: &Queue, run: &str, wanted: Draws) -> Result<u64> {
    export::bytes_of_run(&queue.directory("runs").join(run), wanted.samples)
}

/// `rnaa queue draw QUEUE RUN`, which a worker starts beside its counting command. Whatever
/// happens here cannot harm the counts, and the processors are for them first.
pub(super) fn draw(directory: &Path, run: &str, threads: usize) -> Result<()> {
    #[cfg(unix)]
    // SAFETY: the call only lowers the priority of this process.
    unsafe {
        libc::nice(19);
    }
    let (queue, _) = Queue::open(directory)?;
    let wanted = Options::read(&queue)?.draws;
    let wanted = wanted.context(NOT_WANTED)?;
    // Another worker may have been killed with its whole job.
    sweep(&queue, run, STALE)?;
    let source = queue.directory("runs").join(run);
    let drawn = (wanted.samples, run_seed(wanted.seed, run));
    export::draw_run(run, &source, &queue.directory(DIRECTORY), drawn, threads)
}

/// For `queue status`.
#[derive(Serialize)]
pub(super) struct Report {
    samples: u32,
    seed: u64,
    drawn: usize,
    /// Counted runs without them.
    left: usize,
    /// Counted runs that get none, by `--draws-except` or `--draws-from-now`.
    left_out: usize,
    failed: BTreeMap<String, String>,
}

impl Report {
    pub fn of<'a>(queue: &Queue, done: impl Iterator<Item = &'a str>) -> Result<Option<Self>> {
        let Some(wanted) = Options::read(queue)?.draws else {
            return Ok(None);
        };
        let shelf = Shelf::look(queue)?;
        let (drawn, others): (Vec<_>, Vec<_>) = done.partition(|run| shelf.drawn.contains(*run));
        let (left_out, others): (Vec<_>, Vec<_>) = others
            .into_iter()
            .partition(|run| shelf.without.contains(*run));
        let failed: BTreeMap<_, _> = others
            .iter()
            .filter(|run| shelf.failed.contains(**run))
            .map(|run| {
                let reason = fs::read_to_string(file(queue, run, "failed")).unwrap_or_default();
                ((*run).to_owned(), reason.trim().to_owned())
            })
            .collect();
        Ok(Some(Self {
            samples: wanted.samples,
            seed: wanted.seed,
            drawn: drawn.len(),
            left: others.len() - failed.len(),
            left_out: left_out.len(),
            failed,
        }))
    }

    pub fn print(&self, most: usize) {
        println!(
            "draws\t{} of each run: {} runs have them, {} do not yet, {} failed{}",
            self.samples,
            self.drawn,
            self.left,
            self.failed.len(),
            match self.left_out {
                0 => String::new(),
                runs => format!(", {runs} get none"),
            }
        );
        for (run, reason) in self.failed.iter().take(most) {
            println!("draws_failed\t{run}\t{reason}");
        }
    }
}
