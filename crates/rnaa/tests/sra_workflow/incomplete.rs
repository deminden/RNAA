//! Archives in which spots lack reads.
use super::*;
use crate::support::commands::{command, json_output};

/// Spot 5 is absent and spot 9 has only its first mate.
fn incomplete() -> String {
    let text = archive_text(true);
    let lines: Vec<_> = text.split_inclusive('\n').collect();
    lines
        .chunks(4)
        .filter(|read| !read[0].starts_with("@archive.5.") && read[0] != "@archive.9.3\n")
        .flatten()
        .copied()
        .collect()
}

/// The two files that ENA makes from the complete spots, and one with the rest.
fn ena_files(f: &Fixture) -> Vec<rnaa_storage::RemoteFile> {
    let text = incomplete();
    let lines: Vec<_> = text.split_inclusive('\n').collect();
    let mut files = [String::new(), String::new()];
    for read in lines.chunks(4) {
        let mut name = read[0].trim().split('.').skip(1);
        let (spot, segment) = (name.next().unwrap(), name.next().unwrap());
        if spot == "9" {
            continue;
        }
        let mate = usize::from(segment == "3");
        files[mate] += &format!("@RUN1.{spot}/{}\n{}", mate + 1, read[1..].concat());
    }
    let [first, second] = files;
    [
        ("RUN1_1.fastq", RemoteFileKind::FastqR1, first),
        ("RUN1_2.fastq", RemoteFileKind::FastqR2, second),
        (
            "RUN1.fastq",
            RemoteFileKind::Fastq,
            "@RUN1.9\nACGT\n+\nIIII\n".into(),
        ),
    ]
    .map(|(name, kind, text)| {
        let path = format!("/{name}");
        f.server
            .origin(&path, text.into_bytes(), Some("\"v1\""), 200);
        let mut file = f.server.remote(f.root(), &path, name, true);
        file.kind = kind;
        file
    })
    .into()
}

fn fixture(ena: bool, read_count: &str, configure: impl FnOnce(&mut ProjectConfig)) -> Fixture {
    let f = Fixture::archived(crate::support::sra::archive(&incomplete(), 32), configure);
    let mut run = annotated_run(&f.db, "RUN1");
    if ena {
        run.remote_files.extend(ena_files(&f));
    }
    run.metadata.insert("read_count".into(), read_count.into());
    f.db.upsert_run(&run).unwrap();
    f
}

fn checksums(f: &Fixture) -> Vec<String> {
    let files =
        f.db.generation_output_artifacts(&f.head(OutputGroup::Preprocess))
            .unwrap();
    let mut reads: Vec<_> = files
        .into_iter()
        .filter(|file| file.is_trimmed_fastq())
        .collect();
    reads.sort_by(|a, b| a.kind.cmp(&b.kind));
    reads.into_iter().map(|file| file.checksum).collect()
}

#[test]
fn fastq_from_ena_replaces_an_incomplete_archive_and_equals_skipping_its_spots() {
    let ena = fixture(true, "32", |_| {});
    let output = command(ena.root(), &["quant"]);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "{stderr}");
    assert!(
        stderr.contains("note: RUN1: using the FASTQ files from ENA instead of the archive")
            && stderr.contains("spot 5 of 32 in the archive has no read"),
        "{stderr}"
    );
    assert_eq!(run_state(&ena.db, "RUN1"), RunState::QuantDone);
    let manifest = fs::read_to_string(
        ena.head(OutputGroup::Download)
            .payload_path
            .join("manifests/download/RUN1.json"),
    )
    .unwrap();
    assert!(
        manifest.contains("spot 5 of 32 in the archive has no read"),
        "{manifest}"
    );
    // The choice stays, also for later commands.
    let counts = ena.head(OutputGroup::Quant);
    success(ena.root(), &["download"]);
    ena.quant();
    assert_eq!(ena.head(OutputGroup::Quant), counts);

    let skipping = fixture(false, "32", |config| {
        config.extract.incomplete_spots = rnaa_storage::config::IncompleteSpots::Skip;
    });
    let output = command(skipping.root(), &["quant"]);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "{stderr}");
    let note = "left out 2 of 32 spots: 1 with a read of only one mate, 1 without a read";
    assert!(stderr.contains(note), "{stderr}");
    let manifest: serde_json::Value = crate::support::tables::read_json(
        skipping
            .head(OutputGroup::Extract)
            .payload_path
            .join("extract/RUN1/rnaa_extract_manifest.json"),
    );
    let skipped = &manifest["execution"]["skipped_spots"];
    assert_eq!(skipped, &serde_json::json!({"one_mate": 1, "absent": 1}));
    assert_eq!(checksums(&skipping), checksums(&ena));
}

#[test]
fn without_fitting_fastq_the_run_needs_the_setting() {
    for (ena, read_count) in [(false, "32"), (true, "40")] {
        let f = fixture(ena, read_count, |_| {});
        let output = command(f.root(), &["quant"]);
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert_eq!(output.status.code(), Some(3), "{stderr}");
        assert!(stderr.contains("incomplete_spots = \"skip\""), "{stderr}");
        let status = json_output(f.root(), &["status", "--json"]);
        let run = &status["active_runs"][0];
        assert_eq!(run["failure_class"], "needs_setting", "{run}");
        assert_eq!(run["failure_setting"], "extract.incomplete_spots");
        // The setting repairs the run without another download.
        let requests = f.server.count("GET");
        f.configure(|config| {
            config.extract.incomplete_spots = rnaa_storage::config::IncompleteSpots::Skip;
        });
        f.quant();
        assert_eq!(run_state(&f.db, "RUN1"), RunState::QuantDone);
        assert_eq!(f.server.count("GET"), requests);
    }
}
