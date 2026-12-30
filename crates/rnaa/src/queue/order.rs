//! Which runs of a queue come first, and to which group each belongs.
use super::files::Queue;
use anyhow::{Context, Result, bail};
use rnaa_storage::util::some_of;
use std::{
    collections::{BTreeMap, HashMap, HashSet},
    fs,
    path::Path,
};

/// Beside `runs.tsv`, which workers of earlier releases read alone.
const FILE: &str = "priority.tsv";

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(super) struct Place {
    /// Runs with a higher number are taken first.
    pub priority: i64,
    pub group: String,
}

/// The priority and the group of a line.
type Given = (Option<i64>, Option<String>);

/// A table with the columns `run_accession` (or `run`) and `priority`, `group` or both.
/// Nothing stands for a value that the table does not give.
fn parse(path: &Path) -> Result<BTreeMap<String, Given>> {
    let shown = path.display();
    let text = fs::read_to_string(path).with_context(|| format!("cannot read {shown}"))?;
    let mut lines = text.lines();
    let header: Vec<_> = lines.next().unwrap_or_default().split('\t').collect();
    let column = |name: &str| header.iter().position(|column| column.trim() == name);
    let run = column("run_accession").or_else(|| column("run"));
    let run = run.with_context(|| format!("{shown} has no column \"run_accession\""))?;
    let (priority, group) = (column("priority"), column("group"));
    if priority.or(group).is_none() {
        bail!("{shown} has neither a column \"priority\" nor \"group\"");
    }
    let mut places = BTreeMap::new();
    for line in lines.filter(|line| !line.trim().is_empty()) {
        let cells: Vec<_> = line.split('\t').map(str::trim).collect();
        let cell =
            |place: Option<usize>| cells.get(place?).copied().filter(|cell| !cell.is_empty());
        let run = cell(Some(run)).with_context(|| format!("{shown} has a line without a run"))?;
        let priority = cell(priority)
            .map(|text| text.parse().ok().context("a priority is a whole number"))
            .transpose()
            .with_context(|| format!("{shown}: {line}"))?;
        let place = (priority, cell(group).map(str::to_owned));
        if places.insert(run.to_owned(), place).is_some() {
            bail!("{shown} has {run} twice");
        }
    }
    Ok(places)
}

pub(super) fn read(queue: &Queue) -> Result<HashMap<String, Place>> {
    let path = queue.root.join(FILE);
    if !path.exists() {
        return Ok(HashMap::new());
    }
    let places = parse(&path)?.into_iter().map(|(run, (priority, group))| {
        let place = Place {
            priority: priority.unwrap_or_default(),
            group: group.unwrap_or_default(),
        };
        (run, place)
    });
    Ok(places.collect())
}

/// Change the places of the runs in `file`. Workers see it when they take their next run.
pub(super) fn prioritize(directory: &Path, file: &Path) -> Result<()> {
    let (queue, _) = Queue::open(directory)?;
    let known: HashSet<_> = queue.listed()?.into_iter().map(|unit| unit.run).collect();
    let changes = parse(file)?;
    let unknown: Vec<_> = changes
        .keys()
        .filter(|run| !known.contains(*run))
        .map(String::as_str)
        .collect();
    if !unknown.is_empty() {
        bail!(
            "{} run(s) are not in this queue: {}",
            unknown.len(),
            some_of(&unknown)
        );
    }
    let changed = changes.len();
    let mut places: BTreeMap<_, _> = read(&queue)?.into_iter().collect();
    for (run, (priority, group)) in changes {
        let place = places.entry(run).or_default();
        place.priority = priority.unwrap_or(place.priority);
        place.group = group.unwrap_or_else(|| std::mem::take(&mut place.group));
    }
    let mut text = String::from("run_accession\tpriority\tgroup\n");
    for (run, place) in &places {
        text += &format!("{run}\t{}\t{}\n", place.priority, place.group);
    }
    queue.replace(&queue.root.join(FILE), text.as_bytes())?;
    println!("prioritized\t{changed}");
    Ok(())
}
