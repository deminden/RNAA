//! Reads that go from the decoder to trimming without being stored.
use super::*;
use crate::support::sra::plain_fastqs;
use rnaa_ingest::extract::{ExtractOptions, ReadDemand, extract_owned, selected_archive};
use rnaa_ingest::quant::{QuantIndexGroup, direct::DirectMapping};
use rnaa_runtime::sha256::Sha256;
use rnaa_storage::{ManifestArtifact, jobs::JobLease, manifest::file_checksum};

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

    /// All that counting wrote, apart from records of the execution.
    fn results(&self) -> Vec<(String, String)> {
        let quant = self.head(OutputGroup::Quant);
        let files = self.db.generation_output_artifacts(&quant).unwrap();
        let mut results: Vec<_> = files
            .into_iter()
            .filter(|file| !file.path.ends_with(".json"))
            .map(|file| {
                if file.kind != "CLASSES" {
                    return (file.kind, file.checksum);
                }
                // The file also has its time.
                let classes = kallistors::classes::ClassFile::open(Path::new(&file.path)).unwrap();
                let (sample, counts) = classes.sample("RUN1", None).unwrap();
                let sample = (sample.reads_processed, sample.strand, sample.fragments);
                let classes = (&counts.classes, &counts.counts, &counts.strands);
                (file.kind, format!("{sample:?} {classes:?}"))
            })
            .collect();
        results.sort();
        results
    }

    fn directly(paired: bool, configure: impl FnOnce(&mut ProjectConfig)) -> Self {
        Self::new_with_config(paired, |config| {
            config.quant.fastq_retention = FastqRetention::None;
            config.quant.unique_counts = true;
            config.quant.keep_classes = true;
            configure(config);
        })
    }

    /// The trimmed reads are on record, and were never stored.
    fn assert_mapped_directly(&self) {
        let trimmed = self.head(OutputGroup::Preprocess);
        let seal: serde_json::Value = serde_json::from_slice(&read_seal(&trimmed)).unwrap();
        let log = fs::read_to_string(self.root().join("logs/quant.log")).unwrap_or_default();
        assert!(seal["streamed"].is_array(), "{log}");
        assert_eq!(plain_fastqs(self.root()), 0);
        assert!(!self.waiting_reads().exists());
    }

    fn extract_only(&self) {
        self.extract_with(None);
    }

    /// Decode the archive as the scheduler does, and stop there.
    fn extract_with(&self, direct: Option<DirectMapping>) {
        let config = ProjectConfig::load(&self.paths.config_path).unwrap();
        let run = annotated_run(&self.db, "RUN1");
        let lease = JobLease::try_acquire(&self.db, JobStage::Extract, Some("RUN1"), &[run.state])
            .unwrap()
            .unwrap();
        let (_, archive) = selected_archive(&self.db, &run, &config).unwrap().unwrap();
        let mut options = ExtractOptions::from_config(&config.extract).unwrap();
        options.direct = direct;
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
        let files = Fixture::extracted_to_files(paired);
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
    // The mean length stays near 100 bases.
    let mut text = archive_text(false);
    text += &format!(
        "@archive.33.0\n{}\n+\n{}\n",
        "ACGT".repeat(500),
        "I".repeat(2000)
    );
    let archive = crate::support::sra::archive(&text, 33);
    let f = Fixture::described(false, archive, |_| {});
    f.quant();
    assert_eq!(run_state(&f.db, "RUN1"), RunState::QuantDone);
    assert_eq!(plain_fastqs(f.root()), 1);
}

#[test]
fn mapping_while_trimming_gives_the_same_results_without_storing_any_reads() {
    use rnaa_storage::config::QuantStrand;
    // Sums of one thread have another order than those of several.
    for (paired, strand, threads) in [
        (false, QuantStrand::Auto, 1),
        (false, QuantStrand::Auto, 2),
        (true, QuantStrand::Auto, 2),
        (true, QuantStrand::Unstranded, 1),
    ] {
        let configure = |config: &mut ProjectConfig| {
            config.quant.strand = strand;
            config.quant.threads = threads;
        };
        let stored = Fixture::directly(paired, |config| {
            configure(config);
            config.quant.fastq_retention = FastqRetention::Both;
        });
        stored.quant();
        let direct = Fixture::directly(paired, configure);
        direct.quant();
        direct.assert_mapped_directly();
        assert!(stored.results().len() > 2);
        assert_eq!(direct.results(), stored.results());

        // The counts stay valid without the reads.
        let heads = direct.count_and_extraction();
        assert_verified_heads(&direct.db, &heads.each_ref());
        direct.quant();
        direct.assert_quant_sources(&heads[0], &heads[1]);
        success(direct.root(), &["lineage", "--group", "quant", "--verify"]);
    }
}

#[test]
fn other_counts_of_a_directly_mapped_run_decode_its_archive_again() {
    let f = Fixture::directly(true, |_| {});
    f.quant();
    f.assert_mapped_directly();
    let [counts, extraction] = f.count_and_extraction();
    let reads = f.reads(OutputGroup::Preprocess);
    f.configure(|config| config.quant.strand = rnaa_storage::config::QuantStrand::Reverse);
    f.quant();
    assert_eq!(run_state(&f.db, "RUN1"), RunState::QuantDone);
    f.assert_mapped_directly();
    let [again, decoded] = f.count_and_extraction();
    assert_ne!(again, counts);
    assert_ne!(decoded, extraction);
    // The same reads have the same names.
    assert_eq!(f.reads(OutputGroup::Preprocess), reads);
}

#[test]
fn a_run_whose_direct_counts_are_lost_or_impossible_is_still_counted() {
    let whole = Fixture::directly(true, |_| {});
    whole.quant();
    for known in [true, false] {
        let f = Fixture::directly(true, |_| {});
        // Prepares the reference.
        success(f.root(), &["refs", "prepare"]);
        let index = std::sync::Arc::<std::sync::OnceLock<QuantIndexGroup>>::default();
        let config = ProjectConfig::load(&f.paths.config_path).unwrap();
        if known {
            let path =
                f.db.generation_output_artifacts(
                    &f.db.generation_heads_for_group(OutputGroup::Refs).unwrap()[0],
                )
                .unwrap()
                .into_iter()
                .find(|file| file.kind.contains("INDEX"))
                .unwrap();
            let group = QuantIndexGroup::new(path, config.quant.strand)
                .unwrap()
                .with_unique_counts(true);
            assert!(index.set(group).is_ok());
        }
        // This process keeps the counts, so the command cannot see them.
        f.extract_with(Some(DirectMapping { index, threads: 1 }));
        let extraction = f.head(OutputGroup::Extract);
        let stored = fs::read_dir(f.waiting_reads().join(&extraction.generation_id)).unwrap();
        let stored = stored
            .filter(|file| {
                let name = file.as_ref().unwrap().file_name();
                name.to_string_lossy().ends_with(".fastq.gz")
            })
            .count();
        assert_eq!(stored, if known { 0 } else { 2 });
        f.quant();
        assert_eq!(run_state(&f.db, "RUN1"), RunState::QuantDone);
        assert_eq!(f.head(OutputGroup::Extract) == extraction, !known);
        assert_eq!(f.results(), whole.results());
    }
}

/// Pairs with mates of these lengths, and a few of 100 and 100 that pass trimming. In
/// `alone`, spots have only the first one.
fn unequal(lengths: [usize; 2], spots: usize, alone: std::ops::Range<usize>) -> Vec<u8> {
    let sequence = native::sequence();
    let quality = "I".repeat(1024);
    let mut text = String::new();
    for spot in 1..=spots {
        let lengths = if spot.is_multiple_of(50) {
            [100; 2]
        } else {
            lengths
        };
        for (place, length) in [1, 3].into_iter().zip(lengths) {
            if place == 3 && alone.contains(&spot) {
                continue;
            }
            let start = (spot * 7 + place) % (sequence.len() - length);
            let (bases, quality) = (&sequence[start..start + length], &quality[..length]);
            text += &format!("@archive.{spot}.{place}\n{bases}\n+\n{quality}\n");
        }
    }
    crate::support::sra::archive(&text, spots)
}

#[test]
fn mates_of_very_different_lengths_do_not_stop_each_other() {
    // Each long mate has more text than all queues together.
    for (lengths, alone, threads) in [
        ([150, 1], 0..0, &[1, 2, 4][..]),
        ([8, 75], 0..0, &[2]),
        ([75, 16], 10_000..50_000, &[2]),
    ] {
        let archive = unequal(lengths, 60_000, alone);
        let fixture = |threads: usize, files: bool| {
            let f = Fixture::archived(archive.clone(), |config| {
                let gate = &mut config.quant.qc_gate;
                (gate.min_pass_rate, gate.max_too_short_rate) = (None, None);
                config.extract.incomplete_spots = rnaa_storage::config::IncompleteSpots::Skip;
                config.extract.timeout_seconds = 300;
                config.quant.worker_budget = threads;
                config.quant.preprocess_threads = threads;
                config.resources.cpu_threads = threads as u64;
                if files {
                    config.quant.preprocess_max_input_mb = 1_000_000;
                }
            });
            f.quant();
            f
        };
        let files = fixture(2, true);
        for &threads in threads {
            let streamed = fixture(threads, false);
            for group in [OutputGroup::Extract, OutputGroup::Preprocess] {
                assert!(!streamed.reads(group).is_empty());
                assert_eq!(streamed.reads(group), files.reads(group), "{lengths:?}");
            }
        }
    }
}
