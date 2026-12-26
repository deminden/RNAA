//! Reads that go from the decoder to trimming without being stored.
use super::*;
use rnaa_ingest::extract::{ReadDemand, XsraOptions, extract_owned, selected_archive};
use rnaa_storage::{
    ManifestArtifact, jobs::JobLease, manifest::file_checksum, subprocess::GuardianLaunch,
};
use sha2::Sha256;

fn plain_fastqs(directory: &Path) -> usize {
    fs::read_dir(directory)
        .unwrap()
        .map(|entry| {
            let path = entry.unwrap().path();
            if path.is_dir() {
                plain_fastqs(&path)
            } else {
                usize::from(path.extension().is_some_and(|name| name == "fastq"))
            }
        })
        .sum()
}

fn content(mut files: Vec<ManifestArtifact>) -> Vec<(String, String)> {
    files.retain(|file| file.is_raw_fastq() || file.is_trimmed_fastq());
    files.sort_by(|a, b| a.kind.cmp(&b.kind));
    files
        .into_iter()
        .map(|file| (file.kind, file.checksum))
        .collect()
}

impl Fixture {
    fn reads(&self, group: OutputGroup) -> Vec<(String, String)> {
        content(
            self.db
                .generation_output_artifacts(&self.head(group))
                .unwrap(),
        )
    }

    fn counts(&self) -> String {
        let quant = self.head(OutputGroup::Quant);
        let path = quant
            .payload_path
            .join("quant/RUN1/kallistors/abundance.h5");
        file_checksum::<Sha256>(&path).unwrap()
    }

    fn waiting_reads(&self) -> std::path::PathBuf {
        self.paths.support_dir.join("trimmed/RUN1")
    }

    /// Decode the archive as the scheduler does, and stop there.
    fn extract_only(&self) {
        let config = ProjectConfig::load(&self.paths.config_path).unwrap();
        let run = annotated_run(&self.db, "RUN1");
        let lease = JobLease::try_acquire(&self.db, JobStage::Extract, Some("RUN1"), &[run.state])
            .unwrap()
            .unwrap();
        let (_, archive) = selected_archive(&self.db, &run, &config).unwrap().unwrap();
        let mut options = XsraOptions::from_config(&config.extract).unwrap();
        options.guardian = Some(GuardianLaunch {
            executable: env!("CARGO_BIN_EXE_rnaa").into(),
            arguments: vec![],
        });
        extract_owned(
            lease,
            &self.paths,
            &config,
            &run,
            &archive,
            &options,
            ReadDemand::Physical,
        )
        .unwrap();
    }
}

#[test]
fn trimming_while_decoding_gives_the_same_reads_and_counts_without_storing_the_original() {
    for paired in [false, true] {
        let files = Fixture::extracting_to_files(paired);
        files.quant();
        assert_eq!(plain_fastqs(files.root()), 1 + usize::from(paired));

        let streamed = Fixture::new(paired);
        streamed.quant();
        assert_eq!(plain_fastqs(streamed.root()), 0);
        assert!(!streamed.waiting_reads().exists());
        for group in [OutputGroup::Extract, OutputGroup::Preprocess] {
            assert!(!streamed.reads(group).is_empty());
            assert_eq!(streamed.reads(group), files.reads(group));
        }
        let requests = [&streamed, &files].map(|f| f.head(OutputGroup::Preprocess).request_sha256);
        assert_eq!(requests[0], requests[1]);
        assert_eq!(streamed.counts(), files.counts());
        let heads = [
            streamed.head(OutputGroup::Extract),
            streamed.head(OutputGroup::Quant),
        ];
        assert_verified_heads(&streamed.db, &heads.each_ref());
        success(
            streamed.root(),
            &["lineage", "--group", "quant", "--verify"],
        );
    }
}

#[test]
fn an_interruption_after_decoding_uses_the_waiting_reads_or_decodes_again() {
    for lost in [false, true] {
        let f = Fixture::new(true);
        f.extract_only();
        let extraction = f.head(OutputGroup::Extract);
        assert!(f.waiting_reads().is_dir());
        if lost {
            fs::remove_dir_all(f.waiting_reads()).unwrap();
        }
        f.quant();
        assert_eq!(run_state(&f.db, "RUN1"), RunState::QuantDone);
        assert_eq!(f.head(OutputGroup::Extract) == extraction, !lost);
        assert!(!f.waiting_reads().exists());
        assert_eq!(plain_fastqs(f.root()), 0);
    }
}

#[test]
fn counting_untrimmed_reads_later_extracts_them_to_files() {
    let f = Fixture::new(false);
    f.quant();
    f.configure(|config| config.quant.preprocess = false);
    f.quant();
    assert_eq!(run_state(&f.db, "RUN1"), RunState::QuantDone);
    assert_eq!(plain_fastqs(f.root()), 1);
}

#[test]
fn a_read_longer_than_the_reserved_memory_allows_is_extracted_to_files_first() {
    let f = Fixture::new(false);
    // The description still says 100 bases.
    let tool = fs::read_to_string(f.tool()).unwrap();
    let long = format!(
        "@archive.33.0\\n{}\\n+\\n{}\\n",
        "ACGT".repeat(500),
        "I".repeat(2000)
    );
    let tool = tool
        .replace("\"total_spots\":32", "\"total_spots\":33")
        .replace(
            "/bin/cat \"$last\"",
            &format!("/bin/cat \"$last\"; printf '{long}'"),
        );
    fs::write(f.tool(), tool).unwrap();
    f.quant();
    assert_eq!(run_state(&f.db, "RUN1"), RunState::QuantDone);
    assert_eq!(plain_fastqs(f.root()), 1);
}

#[test]
fn a_decoder_that_crashes_is_started_again() {
    let whole = Fixture::new(true);
    whole.quant();
    for (crashes, stored) in [(1, 0), (3, 2), (4, 0)] {
        let f = if stored == 0 {
            Fixture::new(true)
        } else {
            Fixture::extracting_to_files(true)
        };
        let marks = f.root().join("crashes");
        let tool = fs::read_to_string(f.tool()).unwrap().replace(
            "/bin/cat \"$last\"",
            &format!(
                "if [ \"$(/bin/cat '{0}' 2>/dev/null)\" != \"{1}\" ]; then printf x >> '{0}'; /usr/bin/head -c 3000 \"$last\"; kill -s SEGV $$; fi; /bin/cat \"$last\"",
                marks.display(),
                "x".repeat(crashes),
            ),
        );
        fs::write(f.tool(), tool).unwrap();
        if crashes < 4 {
            f.quant();
            for group in [OutputGroup::Extract, OutputGroup::Preprocess] {
                assert_eq!(f.reads(group), whole.reads(group));
            }
            assert_eq!(f.counts(), whole.counts());
        } else {
            let output = commands::command(f.root(), &["quant"]);
            assert_eq!(output.status.code(), Some(4));
            assert_eq!(run_state(&f.db, "RUN1"), RunState::ExtractFailed);
        }
        assert_eq!(plain_fastqs(f.root()), stored);
        assert_eq!(fs::read(&marks).unwrap().len(), crashes);
        assert!(!f.waiting_reads().exists());
    }
}
