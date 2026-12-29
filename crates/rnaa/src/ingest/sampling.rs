//! Paired-end counts of one project come from the same sampling of fragment lengths.
use anyhow::Result;
use rnaa_storage::{
    Database, LibraryLayout, ProjectConfig, RunRecord, RunState, error::Condition,
    generations::OutputGroup,
};
use std::collections::{BTreeMap, HashMap, HashSet};

/// The number of mapping threads in the settings of paired-end counts.
pub(crate) fn recorded(settings: &serde_json::Value) -> Option<usize> {
    settings["paired_sampling_threads"]
        .as_u64()
        .and_then(|threads| threads.try_into().ok())
}

pub(crate) fn is_paired(run: &RunRecord) -> bool {
    run.library_layout.of_reads() == LibraryLayout::Paired
}

/// Refuse to count new paired-end runs beside others that keep different counts.
/// `again` are the runs that this command counts anew.
pub(super) fn require_same(
    db: &Database,
    config: &ProjectConfig,
    again: &HashSet<&str>,
) -> Result<()> {
    if config.quant.mix_fragment_length_threads {
        return Ok(());
    }
    let wanted = config.quant.sampling_threads();
    let runs = db.list_active_runs_for_progress()?;
    let mut open: HashMap<_, _> = runs
        .iter()
        .filter(|run| is_paired(run))
        .map(|run| (run.run_accession.as_str(), run.state))
        .collect();
    let kept: Vec<_> = open
        .keys()
        .copied()
        .filter(|run| !again.contains(run))
        .collect();
    // Imported counts have no request.
    open.retain(|run, state| *state != RunState::QuantDone || again.contains(run));
    let mut others = BTreeMap::<usize, usize>::new();
    for head in db.generation_heads_for_subjects(OutputGroup::Quant, kept)? {
        open.remove(head.subject.as_str());
        if let Some(request) = db.scientific_request(&head.request_sha256)?
            && let Some(threads) = recorded(&request.parameters)
            && threads != wanted
        {
            *others.entry(threads).or_default() += 1;
        }
    }
    if open.is_empty() {
        return Ok(());
    }
    let Some((threads, _)) = others.iter().max_by_key(|(_, runs)| **runs) else {
        return Ok(());
    };
    Err(Condition::InvalidConfiguration.with_message(format_args!(
        "{} paired-end run(s) of this project were counted with {threads} mapping threads, and {} more would be counted with {wanted}. \
         Their sample of fragment lengths differs, and so do the counts, slightly. \
         Set quant.fragment_length_threads = {threads} in rnaa.toml to go on as before, or quant.mix_fragment_length_threads = true to accept both",
        others.values().sum::<usize>(),
        open.len(),
    )))
}
