//! Warn when ENA names an assay that the settings do not suit.
use rnaa_analysis::tximport::CountMode;
use rnaa_storage::{Database, ProjectConfig, RunRecord};
use std::collections::BTreeMap;

const GUIDE: &str = "docs/non-standard-assays.md";

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Kind {
    /// Reads mark one end of a transcript.
    EndTags,
    SmallRna,
    NotRna,
}

fn field<'a>(run: &'a RunRecord, name: &str) -> &'a str {
    let ena = run.metadata.get(&format!("ena_{name}"));
    ena.or_else(|| run.metadata.get(name))
        .map_or("", String::as_str)
        .trim()
}

/// What the submitters declared, and what it means here. Nothing for RNA-seq, and
/// for `OTHER` alone, which says nothing.
fn assay(run: &RunRecord) -> Option<(Kind, String)> {
    let strategy = field(run, "library_strategy");
    let selection = field(run, "library_selection");
    let is =
        |value: &str, names: &[&str]| names.iter().any(|name| value.eq_ignore_ascii_case(name));
    let kind = if is(selection, &["CAGE", "RACE"]) || is(strategy, &["CAGE"]) {
        Kind::EndTags
    } else if is(strategy, &["miRNA-Seq", "ncRNA-Seq"])
        || is(selection, &["size fractionation"]) && is(strategy, &["OTHER"])
    {
        Kind::SmallRna
    } else if strategy.is_empty()
        || is(
            strategy,
            &["RNA-Seq", "ssRNA-seq", "FL-cDNA", "EST", "OTHER"],
        )
        || is(
            field(run, "library_source"),
            &["TRANSCRIPTOMIC", "TRANSCRIPTOMIC SINGLE CELL"],
        )
    {
        return None;
    } else {
        Kind::NotRna
    };
    let name = [strategy, selection]
        .into_iter()
        .filter(|part| !part.is_empty())
        .collect::<Vec<_>>()
        .join("/");
    Some((kind, name))
}

/// One warning for each kind of assay among the runs that the settings do not suit.
pub(crate) fn warnings(runs: &[RunRecord], config: &ProjectConfig) -> Vec<String> {
    let mut found = BTreeMap::<Kind, BTreeMap<String, usize>>::new();
    for (kind, name) in runs.iter().filter_map(assay) {
        *found.entry(kind).or_default().entry(name).or_default() += 1;
    }
    let settings = &config.deseq2;
    let tags_suited = settings.counts_from_abundance == CountMode::Raw && !settings.isoforms;
    found
        .into_iter()
        .filter(|(kind, _)| *kind != Kind::EndTags || !tags_suited)
        .map(|(kind, names)| {
            let count: usize = names.values().sum();
            let names = names.into_keys().collect::<Vec<_>>().join(", ");
            let why = match kind {
                Kind::EndTags => format!(
                    "these reads mark one end of a transcript. Counts scaled by transcript length ({}) are probably wrong for them, and transcript-level estimates cannot be interpreted. Set counts_from_abundance = \"raw\" and isoforms = false under [deseq2] in rnaa.toml",
                    settings.counts_from_abundance.as_str()
                ),
                Kind::SmallRna => "the reference holds long transcripts, and small RNAs map badly to it, if at all".into(),
                Kind::NotRna => "this is not RNA sequencing. Take such runs out with `rnaa add --where library_strategy=RNA-Seq`".into(),
            };
            format!("ENA lists {count} of {} run(s) as {names}: {why}; see {GUIDE}", runs.len())
        })
        .collect()
}

pub(crate) fn warn(db: &Database, config: &ProjectConfig) {
    // Only advice, so a catalog that cannot be read is left to the command itself.
    for warning in db
        .list_active_runs_for_progress()
        .map_or_else(|_| Vec::new(), |runs| warnings(&runs, config))
    {
        eprintln!("warning: {warning}");
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rnaa_storage::{LibraryLayout, RunState};

    fn run(strategy: &str, selection: &str, source: &str) -> RunRecord {
        let mut run = RunRecord::new("p", "s", "r", LibraryLayout::Single, RunState::Resolved);
        for (name, value) in [
            ("ena_library_strategy", strategy),
            ("ena_library_selection", selection),
            ("ena_library_source", source),
        ] {
            run.metadata.insert(name.into(), value.into());
        }
        run
    }

    #[test]
    fn tag_assays_are_named_until_the_settings_suit_them() {
        let runs = [
            run("OTHER", "CAGE", "TRANSCRIPTOMIC"),
            run("RNA-Seq", "cDNA", "TRANSCRIPTOMIC"),
        ];
        let mut config = ProjectConfig::default();
        let found = warnings(&runs, &config);
        assert_eq!(found.len(), 1);
        assert!(
            found[0].contains("1 of 2 run(s) as OTHER/CAGE"),
            "{found:?}"
        );
        assert!(found[0].contains("lengthScaledTPM"));
        config.deseq2.counts_from_abundance = CountMode::Raw;
        config.deseq2.isoforms = false;
        assert!(warnings(&runs, &config).is_empty());
    }

    #[test]
    fn only_clear_declarations_lead_to_a_warning() {
        let config = ProjectConfig::default();
        let count = |run: RunRecord| warnings(&[run], &config).len();
        for quiet in [
            run("", "", ""),
            run("OTHER", "other", "TRANSCRIPTOMIC"),
            run("RNA-Seq", "PolyA", "TRANSCRIPTOMIC"),
            run("Targeted-Capture", "Hybrid Selection", "TRANSCRIPTOMIC"),
        ] {
            assert_eq!(count(quiet), 0);
        }
        assert_eq!(
            count(run("miRNA-Seq", "size fractionation", "TRANSCRIPTOMIC")),
            1
        );
        assert_eq!(count(run("ChIP-Seq", "ChIP", "GENOMIC")), 1);
    }
}
