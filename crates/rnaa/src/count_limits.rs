//! Depth and mapping limits, asked of biological samples or of their runs.
use anyhow::{Context, Result};
use rnaa_storage::{
    Database, Fence, ProjectConfig, ProjectPaths, QuantArtifacts, RunRecord, RunState,
    cohorts::BiologicalSample, config::CountLimits,
};
use serde::Serialize;
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
};

/// The counts of a sample, or of one run, against the limits.
#[derive(Debug, Default, PartialEq, Serialize)]
pub(crate) struct Assessed {
    pub name: String,
    pub runs: Vec<String>,
    processed: u64,
    mapped: u64,
    /// Nothing is known about the reads of counts from other programs.
    unknown: bool,
    /// The limits that it does not reach.
    pub reasons: Vec<String>,
}

impl Assessed {
    fn share(&self) -> f64 {
        match self.processed {
            0 => 0.0,
            processed => self.mapped as f64 / processed as f64,
        }
    }

    fn judge(&mut self, limits: &CountLimits) {
        if self.unknown {
            return;
        }
        if self.mapped < limits.min_mapped_fragments {
            let (mapped, least) = (self.mapped, limits.min_mapped_fragments);
            self.reasons
                .push(format!("{mapped} mapped fragments are fewer than {least}"));
        }
        if self.share() < limits.min_mapped_share {
            let (share, least) = (100.0 * self.share(), 100.0 * limits.min_mapped_share);
            self.reasons
                .push(format!("{share:.1}% are mapped, less than {least:.1}%"));
        }
    }
}

/// Judge the counted `runs`, one at a time or as the samples that they belong to.
pub(crate) fn assess<'a>(
    paths: &ProjectPaths,
    limits: &CountLimits,
    runs: impl IntoIterator<Item = &'a RunRecord>,
    fence: &Fence<'_>,
) -> Result<Vec<Assessed>> {
    let mut all = BTreeMap::<String, Assessed>::new();
    for run in runs {
        fence.poll()?;
        let accession = &run.run_accession;
        let name = match limits.each_run {
            true => accession.clone(),
            false => BiologicalSample::for_run(run)?.id,
        };
        let entry = all.entry(name.clone()).or_default();
        entry.name = name;
        entry.runs.push(accession.clone());
        let path = QuantArtifacts::for_run(paths, accession).run_info_json;
        let info: serde_json::Value = match fs::read(&path) {
            Ok(text) => serde_json::from_slice(&text)
                .with_context(|| format!("{} is damaged", path.display()))?,
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => Default::default(),
            Err(error) => {
                return Err(error).with_context(|| format!("cannot read {}", path.display()));
            }
        };
        let number = |name: &str| info[name].as_u64();
        match (number("n_processed"), number("n_pseudoaligned")) {
            (Some(processed), Some(mapped)) => {
                entry.processed += processed;
                entry.mapped += mapped;
            }
            _ => entry.unknown = true,
        }
    }
    let mut all: Vec<_> = all.into_values().collect();
    all.iter_mut().for_each(|entry| entry.judge(limits));
    Ok(all)
}

/// Take the runs of samples that fail out of `eligible`.
pub(crate) fn apply(
    paths: &ProjectPaths,
    limits: &CountLimits,
    runs: &[RunRecord],
    eligible: &mut BTreeSet<String>,
    fence: &Fence<'_>,
) -> Result<()> {
    if !limits.are_set() {
        return Ok(());
    }
    let candidates = runs
        .iter()
        .filter(|run| eligible.contains(&run.run_accession));
    for failed in assess(paths, limits, candidates, fence)? {
        if !failed.reasons.is_empty() {
            eligible.retain(|run| !failed.runs.contains(run));
        }
    }
    Ok(())
}

/// `rnaa qc samples`.
pub(crate) fn print(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    (all, json): (bool, bool),
) -> Result<()> {
    let limits = &config.qc;
    let runs = db.list_active_runs_for_progress()?;
    let decisions = db.eligibilities_for(runs.iter().map(|run| run.run_accession.as_str()))?;
    // Runs that trimming excluded are in no sample.
    let counted = runs.iter().filter(|run| {
        run.state == RunState::QuantDone
            && crate::quality::count_blocked(std::slice::from_ref(run), config, &decisions) == 0
    });
    let paths = paths.with_generation_heads(db)?;
    let mut entries = assess(&paths, limits, counted, &Fence::never())?;
    let (total, failed) = (
        entries.len(),
        entries
            .iter()
            .filter(|entry| !entry.reasons.is_empty())
            .count(),
    );
    entries.retain(|entry| all || !entry.reasons.is_empty());
    if json {
        return crate::print_json(&serde_json::json!({
            "limits": limits, "assessed": total, "failed": failed, "entries": entries,
        }));
    }
    let of = if limits.each_run { "run" } else { "sample" };
    println!("{of}\truns\tfragments\tmapped\tmapped_share\tfails");
    for entry in &entries {
        let numbers = match entry.unknown {
            true => "\t\t".to_owned(),
            false => format!(
                "{}\t{}\t{:.4}",
                entry.processed,
                entry.mapped,
                entry.share()
            ),
        };
        println!(
            "{}\t{}\t{numbers}\t{}",
            entry.name,
            entry.runs.len(),
            entry.reasons.join("; ")
        );
    }
    if limits.are_set() {
        eprintln!("note: {failed} of {total} {of}(s) fail and are left out of analyses");
    } else {
        eprintln!(
            "note: no limits are set; min_mapped_fragments and min_mapped_share under [qc] in rnaa.toml leave {of}s out of analyses"
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn counts_fail_for_each_limit_that_they_miss() {
        let limits = CountLimits {
            min_mapped_fragments: 100,
            min_mapped_share: 0.3,
            each_run: false,
        };
        let reasons = |processed, mapped, unknown| {
            let mut entry = Assessed {
                processed,
                mapped,
                unknown,
                ..Default::default()
            };
            entry.judge(&limits);
            entry.reasons
        };
        assert!(reasons(300, 100, false).is_empty());
        assert_eq!(
            reasons(100, 99, false),
            ["99 mapped fragments are fewer than 100"]
        );
        assert_eq!(
            reasons(1000, 299, false),
            ["29.9% are mapped, less than 30.0%"]
        );
        assert_eq!(reasons(0, 0, false).len(), 2);
        assert!(reasons(0, 0, true).is_empty());
    }
}
