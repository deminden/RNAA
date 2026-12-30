//! Runs whose mates are stored one after the other in a single read stream.
#![cfg(unix)]
use crate::support::catalog::{generation_head, run_state};
use crate::support::commands::{command, json_output, success};
use crate::support::download::{self, Server};
use crate::support::project::{temporary_project, write_reference_sources};
use crate::support::quant::fixture_sequence;
use rnaa_storage::{
    Database, LibraryLayout, ProjectConfig, ProjectPaths, QuantArtifacts, RemoteFileKind, RunState,
    generations::OutputGroup,
    util::{Sha256, file_checksum},
};
use std::path::Path;

pub(crate) const PAIRS: usize = 400;
pub(crate) const GENES: usize = 12;

pub(crate) fn reverse_complement(sequence: &str) -> String {
    let complement = |base| match base {
        'A' => 'T',
        'C' => 'G',
        'G' => 'C',
        _ => 'A',
    };
    sequence.chars().rev().map(complement).collect()
}

/// Fragments of 230 to 269 bases from genes of different abundance.
pub(crate) fn library(transcripts: &[String]) -> [Vec<String>; 2] {
    library_of(transcripts, PAIRS)
}

pub(crate) fn library_of(transcripts: &[String], pairs: usize) -> [Vec<String>; 2] {
    let fragment = |pair: usize| {
        let transcript = &transcripts[pair * pair % GENES];
        let length = 230 + pair % 40;
        let start = pair * 37 % (transcript.len() - length);
        &transcript[start..start + length]
    };
    let first = (0..pairs).map(|pair| fragment(pair)[..80].to_owned());
    let second = (0..pairs).map(|pair| {
        let fragment = fragment(pair);
        reverse_complement(&fragment[fragment.len() - 80..])
    });
    [first.collect(), second.collect()]
}

/// Reads with their mate, in the order of the stream.
pub(crate) type Stream = Vec<(usize, String)>;

pub(crate) fn blocks(mates: &[Vec<String>; 2], order: [usize; 2]) -> Stream {
    let block = |mate: usize| mates[mate].iter().map(move |read| (mate, read.clone()));
    block(order[0]).chain(block(order[1])).collect()
}

/// The records of ENA: a running number and the label of the mate.
pub(crate) fn fastq(stream: &Stream) -> Vec<u8> {
    let records = stream.iter().enumerate().map(|(index, (mate, read))| {
        let number = index + 1;
        format!(
            "@RUN1.{number} {number}/{}\n{read}\n+\n{}\n",
            mate + 1,
            "I".repeat(read.len())
        )
    });
    records.collect::<String>().into_bytes()
}

/// One read per spot, at the place of its mate.
pub(crate) fn archive(stream: &Stream) -> Vec<u8> {
    let records = stream.iter().enumerate().map(|(index, (mate, read))| {
        format!(
            "@archive.{}.{mate}\n{read}\n+\n{}\n",
            index + 1,
            "I".repeat(read.len())
        )
    });
    crate::support::sra::archive(&records.collect::<String>(), stream.len())
}

pub(crate) enum Files {
    Pair(Vec<u8>, Vec<u8>),
    /// Both mates, and reads that lost their mate.
    Three([Vec<u8>; 3]),
    Joined(Vec<u8>),
    Archive(Vec<u8>),
}

pub(crate) struct Project {
    _root: tempfile::TempDir,
    pub(crate) server: Server,
    pub(crate) paths: ProjectPaths,
    pub(crate) db: Database,
}

impl Project {
    pub(crate) fn new(transcripts: &[String], files: Files, layout: LibraryLayout) -> Self {
        let (root, paths, db) = temporary_project(download::setup);
        let mut config = ProjectConfig::load(&paths.config_path).unwrap();
        let fasta = transcripts
            .iter()
            .enumerate()
            .map(|(gene, sequence)| format!(">tx{gene}.1\n{sequence}\n"))
            .collect::<String>();
        let gtf = (0..transcripts.len())
            .map(|gene| format!("chr1\tx\ttranscript\t1\t900\t.\t+\t.\tgene_id \"G{gene}.1\"; transcript_id \"tx{gene}.1\";\n"))
            .collect::<String>();
        write_reference_sources(root.path(), &mut config, &fasta, &gtf);
        config.quant.unique_counts = true;
        config.quant.worker_budget = 3;
        config.quant.threads = 2;
        config.resources.cpu_threads = 3;
        config.resources.memory_mb = 2048;
        config.resources.disk_headroom_mb = 0;
        config.extract.timeout_seconds = 30;
        let server = Server::new();
        let mut remotes = Vec::new();
        let mut add = |name: &str, kind, body: Vec<u8>| {
            let path = format!("/{name}");
            server.origin(&path, body, Some("\"v1\""), 200);
            let mut remote = server.remote(root.path(), &path, name, true);
            remote.kind = kind;
            remotes.push(remote);
        };
        let mate_kinds = if layout == LibraryLayout::Single {
            [RemoteFileKind::Fastq; 2]
        } else {
            [RemoteFileKind::FastqR1, RemoteFileKind::FastqR2]
        };
        match files {
            Files::Pair(first, second) => {
                add("RUN1_1.fastq", mate_kinds[0], first);
                add("RUN1_2.fastq", mate_kinds[1], second);
            }
            Files::Three([first, second, single]) => {
                add("RUN1.fastq", RemoteFileKind::Fastq, single);
                add("RUN1_1.fastq", mate_kinds[0], first);
                add("RUN1_2.fastq", mate_kinds[1], second);
            }
            Files::Joined(reads) => {
                let kind = if layout == LibraryLayout::PairedJoined {
                    RemoteFileKind::FastqJoined
                } else {
                    RemoteFileKind::Fastq
                };
                add("RUN1.fastq", kind, reads);
            }
            Files::Archive(reads) => {
                add("RUN1.sra", RemoteFileKind::Sra, reads);
            }
        }
        crate::support::project::save_config(&paths, &db, &config);
        download::choose(&db, remotes);
        let mut run = db.list_runs().unwrap().remove(0);
        run.library_layout = layout;
        db.upsert_run(&run).unwrap();
        Self {
            _root: root,
            server,
            paths,
            db,
        }
    }

    pub(crate) fn root(&self) -> &Path {
        &self.paths.root
    }

    pub(crate) fn counted(self) -> Self {
        success(self.root(), &["download"]);
        success(self.root(), &["quant"]);
        assert_eq!(run_state(&self.db, "RUN1"), RunState::QuantDone);
        self
    }

    /// The message that the failed run shows in `rnaa status`.
    pub(crate) fn refused(self, state: RunState) -> String {
        success(self.root(), &["download"]);
        assert!(!command(self.root(), &["quant"]).status.success());
        assert_eq!(run_state(&self.db, "RUN1"), state);
        let status = command(self.root(), &["status"]);
        assert!(status.status.success());
        String::from_utf8(status.stdout).unwrap()
    }

    pub(crate) fn files(&self) -> QuantArtifacts {
        let paths = self.paths.with_generation_heads(&self.db).unwrap();
        QuantArtifacts::for_run(&paths, "RUN1")
    }

    pub(crate) fn results(&self) -> [String; 2] {
        let files = self.files();
        [&files.abundance_h5, &files.unique_counts]
            .map(|path| file_checksum::<Sha256>(path).unwrap())
    }

    pub(crate) fn library(&self, group: &str) -> serde_json::Value {
        let lineage = json_output(self.root(), &["lineage", "--group", group, "--verify"]);
        lineage["generations"][0]["library"].clone()
    }
}

pub(crate) fn reference() -> Vec<String> {
    let mut random = 4242;
    (0..GENES)
        .map(|_| fixture_sequence(900, &mut random))
        .collect()
}

#[test]
fn joined_mates_give_the_results_of_the_same_reads_as_two_files() {
    let transcripts = reference();
    let mates = library(&transcripts);
    let single = |mate: usize| {
        fastq(
            &mates[mate]
                .iter()
                .map(|read| (mate, read.clone()))
                .collect(),
        )
    };
    let split = Project::new(
        &transcripts,
        Files::Pair(single(0), single(1)),
        LibraryLayout::Paired,
    )
    .counted();
    assert!(split.library("quant").is_null());
    for order in [[0, 1], [1, 0]] {
        let stream = blocks(&mates, order);
        for (files, group) in [
            (Files::Joined(fastq(&stream)), "FASTQ"),
            (Files::Archive(archive(&stream)), "SRA"),
        ] {
            let joined = Project::new(&transcripts, files, LibraryLayout::PairedJoined).counted();
            assert_eq!(joined.results(), split.results(), "{group} {order:?}");
            let source = joined.library("extract");
            assert_eq!(source["layout_used"], "PAIRED_JOINED");
            assert_eq!(source["detected"]["pattern"], "joined mates");
            assert_eq!(source["detected"]["first_block_mate"], order[0] + 1);
            assert_eq!(source["detected"]["reads_per_mate"], PAIRS);
            let counts = joined.library("quant");
            assert_eq!(counts["layout_used"], "PAIRED_JOINED");
            let check = &counts["pairing_check"];
            assert_eq!(check["pairs"], PAIRS);
            assert_eq!(check["agreeing_pairs"], check["both_mates_mapped"]);
            let median = check["fragment_length_percentiles"][1].as_i64().unwrap();
            assert!((230..270).contains(&median), "{check}");
            // Unchanged runs keep their counts.
            let head = generation_head(&joined.db, OutputGroup::Quant, "RUN1");
            success(joined.root(), &["quant"]);
            assert_eq!(
                generation_head(&joined.db, OutputGroup::Quant, "RUN1"),
                head
            );
        }
    }
}

#[test]
fn trimming_joined_mates_gives_the_trimmed_pair() {
    let transcripts = reference();
    let mates = library(&transcripts);
    let single = |mate: usize| {
        fastq(
            &mates[mate]
                .iter()
                .map(|read| (mate, read.clone()))
                .collect(),
        )
    };
    let results = [
        (Files::Pair(single(0), single(1)), LibraryLayout::Paired),
        (
            Files::Joined(fastq(&blocks(&mates, [1, 0]))),
            LibraryLayout::PairedJoined,
        ),
    ]
    .map(|(files, layout)| {
        let project = Project::new(&transcripts, files, layout);
        // The check also needs fragment lengths from an index without strands.
        crate::support::project::configure_project(&project.paths, &project.db, |config| {
            config.quant.unique_counts = false;
        });
        success(project.root(), &["download"]);
        success(project.root(), &["quant", "--preprocess"]);
        file_checksum::<Sha256>(&project.files().abundance_h5).unwrap()
    });
    assert_eq!(results[0], results[1]);
}

/// A second mate that holds a barcode maps nowhere, and the first one maps alone.
#[test]
fn pairs_without_a_fragment_length_are_counted_with_a_warning() -> anyhow::Result<()> {
    let transcripts = reference();
    let mates = library(&transcripts);
    let file = |mate: usize, reads: Vec<String>| {
        fastq(&reads.into_iter().map(|read| (mate, read)).collect())
    };
    let mut random = 9;
    let barcodes = mates[1]
        .iter()
        .map(|read| fixture_sequence(read.len(), &mut random));
    let files = Files::Pair(file(0, mates[0].clone()), file(1, barcodes.collect()));
    let project = Project::new(&transcripts, files, LibraryLayout::Paired);
    crate::support::project::configure_project(&project.paths, &project.db, |config| {
        config.quant.unique_counts = false;
    });
    success(project.root(), &["download"]);
    let counted = command(project.root(), &["quant"]);
    let told = String::from_utf8(counted.stderr)?;
    assert!(counted.status.success(), "{told}");
    assert!(
        told.contains("no read pair of RUN1 shows the length"),
        "{told}"
    );
    let files = project.files();
    let info: serde_json::Value = serde_json::from_slice(&std::fs::read(&files.run_info_json)?)?;
    let assumed = serde_json::json!({"mean": 200.0, "sd": 20.0});
    assert_eq!(info["rnaa_quant"]["assumed_fragment_length"], assumed);
    let status = json_output(project.root(), &["status", "--json"]);
    assert_eq!(status["fragment_lengths_assumed"]["RUN1"], assumed);
    let classes = kallistors::classes::ClassFile::open(&files.classes)?;
    let (sample, _) = classes.sample("RUN1", None)?;
    // What kallistors takes for counts from this file.
    let given = kallistors::classes::Fragments::Given {
        mean: 200.0,
        sd: 20.0,
    };
    assert_eq!(sample.fragments, given);
    Ok(())
}

#[test]
fn the_pairing_check_reads_more_than_one_window() {
    let transcripts = reference();
    // Each mate has over 5 MB, and the check holds 2 MB at a time.
    let pairs = 30_000;
    let mates = library_of(&transcripts, pairs);
    let project = Project::new(
        &transcripts,
        Files::Joined(fastq(&blocks(&mates, [0, 1]))),
        LibraryLayout::PairedJoined,
    )
    .counted();
    let check = &project.library("quant")["pairing_check"];
    assert_eq!(check["pairs"], pairs);
    assert_eq!(check["agreeing_pairs"], check["both_mates_mapped"]);
    assert_eq!(check["both_mates_mapped"], pairs);
}

#[test]
fn a_shuffled_second_block_fails_the_pairing_check() {
    let transcripts = reference();
    let mut mates = library(&transcripts);
    mates[1].rotate_left(PAIRS / 3);
    for files in [
        Files::Joined(fastq(&blocks(&mates, [0, 1]))),
        Files::Archive(archive(&blocks(&mates, [0, 1]))),
    ] {
        let status = Project::new(&transcripts, files, LibraryLayout::PairedJoined)
            .refused(RunState::QuantFailed);
        assert!(
            status.contains("pairing check failed for the joined mates of RUN1"),
            "{status}"
        );
    }
}

#[test]
fn a_paired_run_with_joined_mates_is_named_and_never_paired_silently() {
    let transcripts = reference();
    let mates = library(&transcripts);
    let stream = blocks(&mates, [1, 0]);
    let status = Project::new(
        &transcripts,
        Files::Archive(archive(&stream)),
        LibraryLayout::Paired,
    )
    .refused(RunState::ExtractFailed);
    for part in [
        "RUN1 has joined mates: its reads are one stream with 400 reads of mate 2, then 400 of mate 1",
        "PAIRED_JOINED",
        "SINGLE",
    ] {
        assert!(status.contains(part), "{status}");
    }
    // One FASTQ file cannot be inspected before it is downloaded.
    let project = Project::new(
        &transcripts,
        Files::Joined(fastq(&stream)),
        LibraryLayout::Paired,
    );
    command(project.root(), &["download"]);
    assert_eq!(run_state(&project.db, "RUN1"), RunState::DownloadFailed);
    let status = String::from_utf8(command(project.root(), &["status"]).stdout).unwrap();
    assert!(
        status.contains("(joined mates), set library_layout to PAIRED_JOINED"),
        "{status}"
    );
}

#[test]
fn joined_mates_count_as_single_reads_from_both_sources() {
    let transcripts = reference();
    let mates = library(&transcripts);
    let stream = blocks(&mates, [0, 1]);
    let results = [
        (Files::Joined(fastq(&stream)), "download"),
        (Files::Archive(archive(&stream)), "extract"),
    ]
    .map(|(files, group)| {
        let project = Project::new(&transcripts, files, LibraryLayout::Single).counted();
        let library = project.library(group);
        assert_eq!(library["layout_used"], "SINGLE");
        assert_eq!(library["detected"]["reads_per_mate"], PAIRS);
        let info: serde_json::Value =
            crate::support::tables::read_json(&project.files().run_info_json);
        assert_eq!(info["n_processed"], 2 * PAIRS);
        project.results()
    });
    assert_eq!(results[0], results[1]);
}

#[test]
fn single_reads_from_two_places_of_the_spots_are_counted_one_by_one() {
    let transcripts = reference();
    let whole = blocks(&library(&transcripts), [0, 1]);
    let unequal = whole[..whole.len() - 1].to_vec();
    let mut switches = whole;
    switches.swap(10, PAIRS + 10);
    for reads in [unequal, switches] {
        let [archived, file] = [archive(&reads), fastq(&reads)]
            .into_iter()
            .zip([Files::Archive as fn(Vec<u8>) -> Files, Files::Joined])
            .map(|(bytes, files)| files(bytes))
            .map(|files| Project::new(&transcripts, files, LibraryLayout::Single).counted())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap_or_else(|_| panic!("two projects"));
        assert_eq!(archived.results(), file.results());
        assert!(archived.library("extract").is_null());
    }
}

#[test]
fn streams_that_are_not_two_equal_labelled_blocks_are_refused() {
    let transcripts = reference();
    let mates = library(&transcripts);
    let whole = blocks(&mates, [0, 1]);
    let unequal = whole[..whole.len() - 1].to_vec();
    let mut switches = whole.clone();
    switches.swap(10, PAIRS + 10);
    let mut unlabelled = String::from_utf8(fastq(&whole)).unwrap();
    unlabelled = unlabelled.replacen("@RUN1.5 5/1", "@RUN1.5 5", 1);
    for (files, reason) in [
        (Files::Joined(fastq(&unequal)), "400 and 399 reads"),
        (Files::Joined(fastq(&switches)), "changes more than once"),
        (
            Files::Joined(unlabelled.into_bytes()),
            "read 5 has no mate label",
        ),
        (Files::Archive(archive(&unequal)), "400 and 399 reads"),
        (Files::Archive(archive(&switches)), "changes more than once"),
    ] {
        let status = Project::new(&transcripts, files, LibraryLayout::PairedJoined)
            .refused(RunState::ExtractFailed);
        assert!(status.contains(reason), "{reason}: {status}");
    }
    // An archive that only looks similar keeps the general message.
    let status = Project::new(
        &transcripts,
        Files::Archive(archive(&unequal)),
        LibraryLayout::Paired,
    )
    .refused(RunState::ExtractFailed);
    assert!(
        status.contains("RUN1 is declared PAIRED, but its archive has 1 biological read per spot"),
        "{status}"
    );
}
