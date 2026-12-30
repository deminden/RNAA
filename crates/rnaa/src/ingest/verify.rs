//! Read the known files of a project once, several at a time, before the runs are
//! checked in order. The digests are remembered, so the checks themselves are quick.
use crate::progress::Steps;
use anyhow::Result;
use rnaa_storage::{
    ArtifactKind, Database, ManifestArtifact, ProjectConfig, generations::OutputGroup,
};
use std::{
    collections::BTreeSet,
    path::PathBuf,
    sync::{
        Mutex,
        atomic::{AtomicUsize, Ordering},
    },
};

pub(super) fn known_files(db: &Database, config: &ProjectConfig, threads: usize) -> Result<()> {
    let runs = db.list_active_runs_for_progress()?;
    let names = || runs.iter().map(|run| run.run_accession.as_str());
    let kinds = ArtifactKind::RAW_FASTQS
        .iter()
        .chain(&ArtifactKind::TRIMMED_FASTQS)
        .chain([&ArtifactKind::Sra]);
    let mut files: BTreeSet<PathBuf> = db
        .run_artifacts_by_kind(names(), kinds)?
        .into_iter()
        .map(|file| file.path.into())
        .collect();
    let mut groups = vec![OutputGroup::Quant];
    if config.quant.preprocess {
        groups.push(OutputGroup::Preprocess);
    }
    for group in groups {
        for head in db.generation_heads_for_subjects(group, names())? {
            files.insert(head.payload_path);
        }
    }
    let files: Vec<_> = files.into_iter().collect();
    let fence = db.job_fence();
    let steps = Mutex::new(Steps::new("verifying files", files.len() as u64));
    let next = AtomicUsize::new(0);
    std::thread::scope(|scope| {
        for _ in 0..threads.clamp(1, 32).min(files.len()) {
            scope.spawn(|| {
                while let Some(path) = files.get(next.fetch_add(1, Ordering::Relaxed)) {
                    if fence.poll().is_err() {
                        return;
                    }
                    for file in walkdir::WalkDir::new(path).into_iter().flatten() {
                        if file.file_type().is_file() {
                            // Whatever is wrong with a file is found and told later.
                            let _ = ManifestArtifact::snapshot_checked("", file.path(), &fence);
                        }
                    }
                    if let Ok(mut steps) = steps.lock() {
                        steps.advance();
                    }
                }
            });
        }
    });
    fence.poll()?;
    Ok(())
}
