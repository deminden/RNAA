//! The classes of all counted runs in one file for each study, for kallistors.
use crate::context::ProjectCtx;
use anyhow::{Context, Result};
use rnaa_ingest::quant::classes;
use rnaa_storage::{
    Fence, QuantArtifacts, RunState,
    resources::{ExecutionResources, ResourceRequest},
    util::sanitize_basename,
};
use std::{
    collections::BTreeMap,
    fs,
    path::{Path, PathBuf},
};

/// For the sets of transcripts of a study, which are in memory while it is written.
const MEMORY: u64 = 2 * 1024 * 1024 * 1024;

pub(super) fn run(
    project: ProjectCtx<'_>,
    resources: &ExecutionResources,
    directory: &Path,
    fence: &Fence<'_>,
) -> Result<()> {
    let ProjectCtx { paths, db, .. } = project;
    let selection = db
        .selected_reference()?
        .context("this project has no prepared reference")?;
    let paths = paths.with_generation_heads(db)?;
    let mut studies = BTreeMap::<String, Vec<PathBuf>>::new();
    let mut without = 0;
    for run in db.list_active_runs_for_progress()? {
        if run.state != RunState::QuantDone {
            continue;
        }
        let classes = QuantArtifacts::for_run(&paths, &run.run_accession).classes;
        if classes.exists() {
            studies
                .entry(run.study_accession)
                .or_default()
                .push(classes);
        } else {
            without += 1;
        }
    }
    anyhow::ensure!(
        !studies.is_empty(),
        "no counted run has a file of classes; count with quant.keep_classes = true"
    );
    if without > 0 {
        eprintln!("note: {without} counted runs have no file of classes and are left out");
    }
    fs::create_dir_all(directory)?;
    let limits = resources.limits();
    let request = ResourceRequest::compute(limits.cpu_threads, MEMORY.min(limits.memory_bytes));
    let _claim = resources.reserve("export of classes", request, fence)?;
    println!("study\truns\tbytes\tfile");
    for (study, mut files) in studies {
        files.sort();
        let name = match study.as_str() {
            "" => "runs".into(),
            study => sanitize_basename(study),
        };
        let target = directory.join(format!("{name}.kec"));
        // Only a complete file gets the name.
        let staged = tempfile::Builder::new()
            .prefix(".rnaa-")
            .permissions(super::kallisto::like_others())
            .tempfile_in(directory)?;
        let runs = files.iter().map(PathBuf::as_path);
        let threads = usize::try_from(limits.cpu_threads)?;
        classes::merge(staged.path(), selection.index.path(), runs, threads, fence)?;
        staged.persist(&target)?;
        println!(
            "{study}\t{}\t{}\t{}",
            files.len(),
            target.metadata()?.len(),
            target.display()
        );
    }
    Ok(())
}
