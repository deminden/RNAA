//! Runs whose declared layout does not fit their reads, with and without
//! `extract.layout_mismatch`.
#![cfg(unix)]
use crate::joined_mates_integration::{
    Files, GENES, PAIRS, Project, Stream, archive, blocks, fastq, library, reference,
};
use crate::support::catalog::{generation_head, run_state};
use crate::support::commands::{command, json_output, success};
use crate::support::quant::fixture_sequence;
use rnaa_storage::{LibraryLayout, RunState, generations::OutputGroup};
use serde_json::{Value, json};

const ARCHIVE: &[&str] = &["quant", "--layout-mismatch", "archive"];
const JOINED: &[&str] = &["quant", "--layout-mismatch", "archive+joined"];

/// An archive with both mates in each spot.
fn pairs(mates: &[Vec<String>; 2]) -> Vec<u8> {
    let mut text = String::new();
    for (index, (first, second)) in mates[0].iter().zip(&mates[1]).enumerate() {
        for (place, read) in [first, second].into_iter().enumerate() {
            let quality = "I".repeat(read.len());
            text += &format!("@archive.{}.{place}\n{read}\n+\n{quality}\n", index + 1);
        }
    }
    crate::support::sra::archive(&text, mates[0].len())
}

fn mate(mates: &[Vec<String>; 2], mate: usize) -> Stream {
    mates[mate]
        .iter()
        .map(|read| (mate, read.clone()))
        .collect()
}

impl Project {
    /// The entry of the run in `rnaa status --json`, after a command that fails.
    fn refused_by(&self, args: &[&str], state: RunState) -> Value {
        let output = command(self.root(), args);
        assert_eq!(output.status.code(), Some(3), "{args:?}");
        assert_eq!(run_state(&self.db, "RUN1"), state);
        let run = json_output(self.root(), &["status", "--json"])["active_runs"][0].clone();
        assert_eq!(run["failure_class"], "needs_setting", "{run}");
        // The last lines of the command have the same facts.
        let text = String::from_utf8(output.stderr).unwrap();
        let line = text.lines().find(|line| line.starts_with("failed: RUN1"));
        let suggested = run["suggested_layout"].as_str().unwrap_or("none");
        let suggested = format!("suggested layout {suggested}]");
        assert!(
            line.is_some_and(|line| line.ends_with(&suggested)),
            "{text}"
        );
        run
    }

    fn quantified(self, args: &[&str]) -> Self {
        success(self.root(), args);
        assert_eq!(run_state(&self.db, "RUN1"), RunState::QuantDone);
        self
    }

    fn downloaded(self) -> Self {
        success(self.root(), &["download"]);
        self
    }

    /// The setting for commands without the flag.
    fn allowing(self, policy: &str) -> Self {
        let policy = serde_json::from_value(json!(policy)).unwrap();
        crate::support::project::configure_project(&self.paths, &self.db, |config| {
            config.extract.layout_mismatch = policy;
        });
        self
    }

    /// The number of spots that ENA counted.
    fn with_spots(self, spots: usize) -> Self {
        let mut run = self.db.list_runs().unwrap().remove(0);
        run.metadata.insert("read_count".into(), spots.to_string());
        self.db.upsert_run(&run).unwrap();
        self
    }

    /// Check all places that tell how the run was used.
    fn assert_change(&self, declared: &str, used: &str, rule: &str, lengths: Value) {
        for group in ["extract", "quant"] {
            let library = self.library(group);
            if group == "extract" && library.is_null() {
                continue; // FASTQ files are not extracted.
            }
            assert_eq!(library["declared_layout"], declared, "{group} {library}");
            assert_eq!(library["layout_used"], used, "{group} {library}");
            assert_eq!(library["rule"], rule, "{group} {library}");
            assert_eq!(library["mean_read_lengths"], lengths, "{group} {library}");
            let reads = lengths.as_array().unwrap().len();
            assert_eq!(library["reads_per_spot"], reads, "{group} {library}");
        }
        let status = json_output(self.root(), &["status", "--json"]);
        let change = &status["layout_changes"][0];
        assert_eq!(change["run_accession"], "RUN1");
        assert_eq!(change["declared_layout"], declared);
        assert_eq!(change["layout_used"], used);
        assert_eq!(change["rule"], rule);
        let text = String::from_utf8(command(self.root(), &["status"]).stdout).unwrap();
        assert!(
            text.contains(&format!(
                "layout_changed\tRUN1\t{used}\tdeclared {declared}"
            )),
            "{text}"
        );
        let sheet = std::fs::read_to_string(self.paths.samplesheet_path()).unwrap();
        let mut lines = sheet.lines();
        let columns: Vec<_> = lines.next().unwrap().split('\t').collect();
        let column = |name: &str| columns.iter().position(|column| *column == name).unwrap();
        let row: Vec<_> = lines.next().unwrap().split('\t').collect();
        assert_eq!(row[column("library_layout")], used);
        assert_eq!(row[column("declared_library_layout")], declared);
    }
}

#[test]
fn two_equal_reads_of_a_single_run_are_paired_only_when_allowed() {
    let transcripts = reference();
    let mates = library(&transcripts);
    let archive = || Files::Archive(pairs(&mates));
    let expected = Project::new(&transcripts, archive(), LibraryLayout::Paired).counted();
    let project = Project::new(&transcripts, archive(), LibraryLayout::Single).downloaded();
    let run = project.refused_by(&["quant"], RunState::ExtractFailed);
    assert_eq!(run["suggested_layout"], "PAIRED");
    assert_eq!(run["declared_layout"], "SINGLE");
    assert_eq!(run["reads_per_spot"], 2);
    assert_eq!(run["mean_read_lengths"], json!([80.0, 80.0]));

    let requests = project.server.count("GET");
    let project = project.quantified(ARCHIVE);
    assert_eq!(project.server.count("GET"), requests, "no second download");
    assert_eq!(project.results(), expected.results());
    project.assert_change(
        "SINGLE",
        "PAIRED",
        "two_reads_per_spot",
        json!([80.0, 80.0]),
    );
    let check = &project.library("quant")["pairing_check"];
    assert_eq!(check["pairs"], PAIRS);
    assert_eq!(check["agreeing_pairs"], check["both_mates_mapped"]);
    // The flag is not needed again, and nothing is repeated.
    let head = generation_head(&project.db, OutputGroup::Quant, "RUN1");
    let project = project.quantified(&["quant"]);
    assert_eq!(
        generation_head(&project.db, OutputGroup::Quant, "RUN1"),
        head
    );
    assert_eq!(project.server.count("GET"), requests);
}

#[test]
fn the_setting_works_in_one_command_and_with_trimming() {
    let transcripts = reference();
    let mates = library(&transcripts);
    let results = [LibraryLayout::Paired, LibraryLayout::Single].map(|layout| {
        let project = Project::new(&transcripts, Files::Archive(pairs(&mates)), layout)
            .allowing("archive")
            .downloaded();
        // The check also needs fragment lengths from an index without strands.
        crate::support::project::configure_project(&project.paths, &project.db, |config| {
            config.quant.unique_counts = false;
        });
        let project = project.quantified(&["quant", "--preprocess"]);
        rnaa_storage::util::file_checksum::<rnaa_storage::util::Sha256>(
            &project.files().abundance_h5,
        )
        .unwrap()
    });
    assert_eq!(results[0], results[1]);
}

#[test]
fn barcodes_and_reads_that_do_not_map_are_never_paired() {
    let transcripts = reference();
    let mates = library(&transcripts);
    let mut random = 99;
    for length in [8, 28] {
        let mut barcoded = mates.clone();
        for read in &mut barcoded[1] {
            *read = fixture_sequence(length, &mut random);
        }
        let project = Project::new(
            &transcripts,
            Files::Archive(pairs(&barcoded)),
            LibraryLayout::Single,
        )
        .downloaded();
        for args in [&["quant"][..], ARCHIVE] {
            let run = project.refused_by(args, RunState::ExtractFailed);
            assert!(run["suggested_layout"].is_null(), "{run}");
            assert_eq!(run["mean_read_lengths"], json!([80.0, length as f64]));
            let error = run["last_error"].as_str().unwrap();
            assert!(
                error.contains(&format!("mean length 80 and {length}")),
                "{error}"
            );
            assert!(error.contains("probably a barcode"), "{error}");
        }
    }
    let mut unmapped = mates.clone();
    for read in &mut unmapped[1] {
        *read = fixture_sequence(80, &mut random);
    }
    let project = Project::new(
        &transcripts,
        Files::Archive(pairs(&unmapped)),
        LibraryLayout::Single,
    )
    .downloaded();
    let run = project.refused_by(ARCHIVE, RunState::QuantFailed);
    assert!(run["suggested_layout"].is_null(), "{run}");
    let error = run["last_error"].as_str().unwrap();
    assert!(error.contains("failed the pairing check"), "{error}");
}

#[test]
fn one_read_of_a_paired_run_is_single_when_allowed() {
    let transcripts = reference();
    let reads = archive(&mate(&library(&transcripts), 0));
    let file = || Files::Archive(reads.clone());
    let expected = Project::new(&transcripts, file(), LibraryLayout::Single).counted();
    let project = Project::new(&transcripts, file(), LibraryLayout::Paired).downloaded();
    let run = project.refused_by(&["quant"], RunState::ExtractFailed);
    assert_eq!(run["suggested_layout"], "SINGLE");
    assert_eq!(run["reads_per_spot"], 1);
    let project = project.quantified(ARCHIVE);
    assert_eq!(project.results(), expected.results());
    project.assert_change("PAIRED", "SINGLE", "one_read_per_spot", json!([80.0]));
}

#[test]
fn joined_mates_need_their_own_permission_and_the_pairing_check() {
    let transcripts = reference();
    let mates = library(&transcripts);
    let expected = Project::new(
        &transcripts,
        Files::Archive(pairs(&mates)),
        LibraryLayout::Paired,
    )
    .counted();
    for order in [[0, 1], [1, 0]] {
        let reads = archive(&blocks(&mates, order));
        let project = Project::new(&transcripts, Files::Archive(reads), LibraryLayout::Paired);
        let project = project.downloaded();
        for args in [&["quant"][..], ARCHIVE] {
            let run = project.refused_by(args, RunState::ExtractFailed);
            assert_eq!(run["suggested_layout"], "PAIRED_JOINED");
            assert_eq!(run["reads_per_spot"], 1);
        }
        let project = project.quantified(JOINED);
        assert_eq!(project.results(), expected.results(), "{order:?}");
        project.assert_change("PAIRED", "PAIRED_JOINED", "joined_mates", json!([80.0]));
    }
    let mut shuffled = mates.clone();
    shuffled[1].rotate_left(PAIRS / GENES);
    let reads = archive(&blocks(&shuffled, [0, 1]));
    let project = Project::new(&transcripts, Files::Archive(reads), LibraryLayout::Paired);
    let project = project.downloaded();
    assert!(!command(project.root(), JOINED).status.success());
    assert_eq!(run_state(&project.db, "RUN1"), RunState::QuantFailed);
    let status = json_output(project.root(), &["status", "--json"]);
    let error = status["active_runs"][0]["last_error"].as_str().unwrap();
    assert!(
        error.contains("pairing check failed for the joined mates"),
        "{error}"
    );
}

#[test]
fn fastq_files_follow_the_same_rules() {
    let transcripts = reference();
    let mates = library(&transcripts);
    let single = |number| fastq(&mate(&mates, number));
    let pair = || Files::Pair(single(0), single(1));
    let paired = Project::new(&transcripts, pair(), LibraryLayout::Paired).counted();

    // A file for each mate of a run that is declared single.
    let project = Project::new(&transcripts, pair(), LibraryLayout::Single);
    let run = project.refused_by(&["download"], RunState::DownloadFailed);
    assert_eq!(run["suggested_layout"], "PAIRED");
    assert!(run["reads_per_spot"].is_null(), "{run}");
    assert_eq!(
        project.server.count("GET"),
        0,
        "refused before the download"
    );
    let project = project
        .allowing("archive")
        .downloaded()
        .quantified(&["quant"]);
    assert_eq!(project.results(), paired.results());
    project.assert_change("SINGLE", "PAIRED", "two_fastq_files", json!([80.0, 80.0]));

    // The second file has barcodes.
    let mut random = 7;
    let barcodes: Stream = (0..PAIRS)
        .map(|_| (1, fixture_sequence(16, &mut random)))
        .collect();
    let files = Files::Pair(single(0), fastq(&barcodes));
    let project = Project::new(&transcripts, files, LibraryLayout::Single).allowing("archive");
    let run = project.refused_by(&["download"], RunState::DownloadFailed);
    assert!(run["suggested_layout"].is_null(), "{run}");
    assert_eq!(run["mean_read_lengths"], json!([80.0, 16.0]));

    // Three files fit neither layout.
    let files = Files::Three([single(0), single(1), single(0)]);
    let project = Project::new(&transcripts, files, LibraryLayout::Single).allowing("archive");
    let run = project.refused_by(&["download"], RunState::DownloadFailed);
    assert!(run["suggested_layout"].is_null(), "{run}");

    // One file of a run that is declared paired: single reads.
    let expected = Project::new(
        &transcripts,
        Files::Joined(single(0)),
        LibraryLayout::Single,
    );
    let expected = expected.counted();
    let one = |reads: Vec<u8>, spots: usize, policy: &str| {
        Project::new(&transcripts, Files::Joined(reads), LibraryLayout::Paired)
            .with_spots(spots)
            .allowing(policy)
    };
    let project = one(single(0), PAIRS, "archive")
        .downloaded()
        .quantified(&["quant"]);
    assert_eq!(project.results(), expected.results());
    project.assert_change("PAIRED", "SINGLE", "one_fastq_file", json!([80.0]));

    // Both mates in turn, with and without a label.
    let mut interleaved = Stream::new();
    for (first, second) in mates[0].iter().zip(&mates[1]) {
        interleaved.extend([(0, first.clone()), (1, second.clone())]);
    }
    let labelled = fastq(&interleaved);
    let unlabelled = String::from_utf8(labelled.clone()).unwrap();
    let unlabelled = unlabelled.replace("/1\n", "\n").replace("/2\n", "\n");
    for (reads, spots) in [(labelled, 2 * PAIRS), (unlabelled.into_bytes(), PAIRS)] {
        let project = one(reads, spots, "archive+joined");
        let run = project.refused_by(&["download"], RunState::DownloadFailed);
        assert!(run["suggested_layout"].is_null(), "{run}");
        let error = run["last_error"].as_str().unwrap();
        assert!(error.contains("holds both mates"), "{error}");
    }

    // Joined mates.
    let joined = fastq(&blocks(&mates, [1, 0]));
    let project = one(joined.clone(), 2 * PAIRS, "archive");
    let run = project.refused_by(&["download"], RunState::DownloadFailed);
    assert_eq!(run["suggested_layout"], "PAIRED_JOINED");
    let project = one(joined, 2 * PAIRS, "archive+joined");
    let project = project.downloaded().quantified(&["quant"]);
    assert_eq!(project.results(), paired.results());
    project.assert_change("PAIRED", "PAIRED_JOINED", "joined_mates", json!([80.0]));
}
