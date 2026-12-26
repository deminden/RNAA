//! Runs whose FASTQ files are already on disk.
//!
//! `rnaa add` checks and hashes the files once and stores a description next to
//! the other metadata of the project. `rnaa resolve` turns it into a run of the
//! cohort. The files stay where they are.
use anyhow::{Context, Result};
use rnaa_storage::{
    ArtifactRecord, Database, Fence, InputType, LibraryLayout, ManifestArtifact, ProjectPaths,
    RunRecord, RunState,
    error::Condition,
    model::ArtifactKind,
    util::{now_rfc3339, write_json_pretty_fenced},
};
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::{Path, PathBuf},
};

/// One run as given by the user.
#[derive(Clone, Debug, Default)]
pub struct LocalReads {
    pub run: String,
    pub sample: String,
    /// Files of the first mate, or all files of a single-end run.
    pub first: Vec<PathBuf>,
    pub second: Vec<PathBuf>,
    pub metadata: BTreeMap<String, String>,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct LocalRun {
    schema_version: u32,
    run: String,
    sample: String,
    layout: LibraryLayout,
    files: Vec<ManifestArtifact>,
    metadata: BTreeMap<String, String>,
}

pub const STUDY: &str = "local";

fn invalid(message: impl std::fmt::Display) -> anyhow::Error {
    Condition::InvalidInput.with_message(message)
}

fn description(paths: &ProjectPaths, run: &str) -> PathBuf {
    paths
        .metadata_dir
        .join("local_runs")
        .join(format!("{run}.json"))
}

/// Read a table with the columns run, sample, fastq_1 and fastq_2. Other
/// columns become metadata. Relative paths start at the table's directory.
pub fn read_table(table: &Path) -> Result<Vec<LocalReads>> {
    let content =
        fs::read_to_string(table).with_context(|| format!("cannot read {}", table.display()))?;
    let delimiter = if content.lines().next().unwrap_or_default().contains('\t') {
        b'\t'
    } else {
        b','
    };
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(delimiter)
        .trim(csv::Trim::All)
        .from_reader(content.as_bytes());
    let headers = reader.headers()?.clone();
    for required in ["run", "fastq_1"] {
        if !headers.iter().any(|header| header == required) {
            return Err(invalid(format_args!(
                "{} needs the columns run and fastq_1, and can have sample, fastq_2 and metadata",
                table.display()
            )));
        }
    }
    let directory = table.parent().unwrap_or(Path::new(""));
    let mut runs = Vec::new();
    for row in reader.records() {
        let row = row?;
        let mut reads = LocalReads::default();
        for (header, value) in headers
            .iter()
            .zip(&row)
            .filter(|(_, value)| !value.is_empty())
        {
            let files = || {
                value
                    .split(';')
                    .map(|file| directory.join(file.trim()))
                    .collect()
            };
            match header {
                "run" => reads.run = value.into(),
                "sample" => reads.sample = value.into(),
                "fastq_1" => reads.first = files(),
                "fastq_2" => reads.second = files(),
                _ => {
                    reads.metadata.insert(header.into(), value.into());
                }
            }
        }
        runs.push(reads);
    }
    if runs.is_empty() {
        return Err(invalid(format_args!("{} has no runs", table.display())));
    }
    Ok(runs)
}

/// Check, hash and store runs. Nothing is stored unless all of them are valid.
/// With `copy`, the project gets its own copy of the files.
pub fn add(
    db: &Database,
    paths: &ProjectPaths,
    runs: Vec<LocalReads>,
    copy: bool,
    fence: &Fence<'_>,
) -> Result<()> {
    let mut names = BTreeSet::new();
    let mut described = Vec::with_capacity(runs.len());
    for reads in runs {
        if !names.insert(reads.run.clone()) {
            return Err(invalid(format_args!(
                "the run {} is given twice",
                reads.run
            )));
        }
        described.push(LocalRun::describe(reads, fence)?);
    }
    // The catalog knows one run for each file.
    let mut owners = BTreeMap::new();
    let stored = db
        .list_inputs()?
        .into_iter()
        .filter(|input| input.input_type == InputType::Local && !names.contains(&input.input_id))
        .map(|input| LocalRun::load(paths, &input.input_id))
        .collect::<Result<Vec<_>>>()?;
    for run in stored.iter().chain(&described) {
        for file in &run.files {
            if let Some(other) = owners.insert(&file.path, &run.run) {
                return Err(invalid(format_args!(
                    "{} belongs to both {other} and {}",
                    file.path, run.run
                )));
            }
        }
    }
    for mut run in described {
        if copy {
            run.copy_into(paths, fence)?;
        }
        let path = description(paths, &run.run);
        fs::create_dir_all(path.parent().expect("descriptions have a directory"))?;
        write_json_pretty_fenced(&path, &run, None, fence)?;
        db.add_input(&run.run, InputType::Local)?;
    }
    Ok(())
}

impl LocalRun {
    fn describe(reads: LocalReads, fence: &Fence<'_>) -> Result<Self> {
        let LocalReads {
            run,
            sample,
            first,
            second,
            metadata,
        } = reads;
        let plain = |name: &str| {
            !name.is_empty()
                && name.len() <= 100
                && !name.starts_with(['.', '-'])
                && name
                    .bytes()
                    .all(|byte| byte.is_ascii_alphanumeric() || b"_.-".contains(&byte))
        };
        if !plain(&run) {
            return Err(invalid(format_args!(
                "the run name {run:?} can have only ASCII letters, digits, `_`, `.` and `-`"
            )));
        }
        let layout = LibraryLayout::from_fastq_counts(
            if second.is_empty() { first.len() } else { 0 },
            if second.is_empty() { 0 } else { first.len() },
            second.len(),
        )
        .ok_or_else(|| {
            invalid(format_args!(
                "{run} needs one FASTQ file, or the same number of files for both mates"
            ))
        })?;
        let (kind, mate) = if second.is_empty() {
            (ArtifactKind::FastqSingle, None)
        } else {
            (ArtifactKind::FastqR1, Some(ArtifactKind::FastqR2))
        };
        let files = first
            .iter()
            .map(|file| (kind, file))
            .chain(second.iter().map(|file| (mate.unwrap_or(kind), file)))
            .map(|(kind, file)| {
                let path = fs::canonicalize(file)
                    .with_context(|| format!("{run}: cannot open {}", file.display()))?;
                if !path.is_file() {
                    return Err(invalid(format_args!("{} is not a file", path.display())));
                }
                let kind = kind.as_str();
                ManifestArtifact::snapshot_checked(kind, &path, fence)
            })
            .collect::<Result<Vec<_>>>()?;
        // Reports wrong names of lanes now instead of at quantification.
        crate::fastq::validate_fastq_layout(layout, &files)?;
        Ok(Self {
            schema_version: 1,
            sample: if sample.is_empty() {
                run.clone()
            } else {
                sample
            },
            run,
            layout,
            files,
            metadata,
        })
    }

    fn copy_into(&mut self, paths: &ProjectPaths, fence: &Fence<'_>) -> Result<()> {
        let directory = paths.raw_dir.join("local").join(&self.run);
        fs::create_dir_all(&directory)?;
        let directory = fs::canonicalize(directory)?;
        for file in &mut self.files {
            let name = file
                .path()
                .file_name()
                .context("a FASTQ file has no name")?;
            let target = directory.join(name);
            if target == file.path() {
                continue;
            }
            let mut staged = tempfile::NamedTempFile::new_in(&directory)?;
            file.copy_into(staged.as_file_mut(), fence)?;
            staged.as_file().sync_all()?;
            staged.persist(&target)?;
            *file = file.at_path(&target);
        }
        Ok(())
    }

    pub(crate) fn load(paths: &ProjectPaths, run: &str) -> Result<Self> {
        let path = description(paths, run);
        let content = fs::read(&path)
            .with_context(|| format!("{} is missing; add the run {run} again", path.display()))?;
        let described: Self = serde_json::from_slice(&content)
            .with_context(|| format!("{} is damaged", path.display()))?;
        if described.schema_version != 1 || described.run != run {
            return Err(invalid(format_args!(
                "{} does not describe the run {run}",
                path.display()
            )));
        }
        Ok(described)
    }

    pub(crate) fn record(&self, project: &str) -> RunRecord {
        RunRecord {
            sample_accession: Some(self.sample.clone()),
            metadata: self.metadata.clone(),
            ..RunRecord::new(project, STUDY, &self.run, self.layout, RunState::Verified)
        }
    }

    /// The files decide the layout, and an accession cannot have the same name.
    pub(crate) fn check_record(&self, runs: &[RunRecord]) -> Result<()> {
        for run in runs.iter().filter(|run| run.run_accession == self.run) {
            if run.library_layout != self.layout {
                return Err(invalid(format_args!(
                    "{} has local files for the layout {}, but a metadata table says {}. Joined mates in one local file have to be split first",
                    self.run, self.layout, run.library_layout
                )));
            }
        }
        Ok(())
    }

    /// Register the files with the run. Files that replace others make the run
    /// ready for quantification again.
    pub(crate) fn register(&self, db: &Database) -> Result<()> {
        let kinds = &ArtifactKind::RAW_FASTQS;
        let registered = db.run_artifacts_by_kind([self.run.as_str()], kinds)?;
        let same = registered.len() == self.files.len()
            && self.files.iter().all(|file| {
                registered.iter().any(|current| {
                    current.path == file.path
                        && current.kind.as_str() == file.kind
                        && current.checksum == file.checksum
                })
            });
        // Finished counts can have outlived the project's copy of the files.
        if same
            || registered.is_empty() && {
                let used = db.verified_retained_inputs(&self.run)?;
                self.files.iter().all(|file| used.contains(file))
            }
        {
            return Ok(());
        }
        for file in &registered {
            db.delete_artifact(&file.path)?;
        }
        for file in &self.files {
            db.record_artifact(&ArtifactRecord {
                project_id: db.project_id().into(),
                run_accession: Some(self.run.clone()),
                kind: file.kind.parse()?,
                path: file.path.clone(),
                blob_id: None,
                shared_path: None,
                checksum_type: file.checksum_type.clone(),
                checksum: file.checksum.clone(),
                bytes: file.bytes,
                created_at: now_rfc3339(),
            })?;
        }
        db.set_run_state(&self.run, RunState::Verified, None)
    }
}
