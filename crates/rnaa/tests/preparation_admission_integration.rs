//! Decoded admission rejects fresh work and preserves healthy historical results.
use crate::support::catalog::assert_no_generation;
use crate::support::catalog::assert_verified_generation;
use crate::support::catalog::published_paths;
use crate::support::catalog::{
    annotated_run, assert_run_failure_conditions, generation_head, run_state,
};
use crate::support::cli_fixture::write_gzip;
use crate::support::commands;
use crate::support::project::temporary_project;
use crate::support::project::{configure_project, save_config as save};
use crate::support::quant as quant_support;
use crate::support::tables::quant_manifest;
use commands::{command, success, success_metrics};
use quant_support::{QUANT_TWO_CPUS as QUANT, record_raw, set_memory, setup};
use rnaa_storage::{
    Database, ProjectConfig, ProjectPaths, RunState, error::Condition, generations::OutputGroup,
};
use std::{fs, io::Write};

fn write_long_header_lane(
    paths: &ProjectPaths,
    db: &Database,
    short_records: usize,
    header_bytes: usize,
) -> usize {
    let path = paths.raw_run_dir("RUN1").join("reads.fastq");
    let read = fs::read(&path).unwrap();
    let body = &read[read.iter().position(|&byte| byte == b'\n').unwrap()..];
    let mut lane = read.repeat(short_records);
    lane.extend_from_slice(b"@long");
    lane.extend(std::iter::repeat_n(b'H', header_bytes));
    lane.extend_from_slice(body);
    fs::write(&path, lane).unwrap();
    record_raw(db, "RUN1", &path);
    b"@long".len() + header_bytes + body.len()
}

fn add_lanes(paths: &ProjectPaths, db: &Database) {
    let reads = fs::read(paths.raw_run_dir("RUN1").join("reads.fastq"))
        .unwrap()
        .repeat(3000);
    for lane in ["lane_a.fastq.gz", "lane_b.fastq.gz"] {
        let path = paths.raw_run_dir("RUN1").join(lane);
        write_gzip(&path, &reads);
        assert!(fs::metadata(&path).unwrap().len() < 1024 * 1024);
        record_raw(db, "RUN1", &path);
    }
}
const PREPROCESS: &[&str] = &[
    "quant",
    "--worker-budget",
    "2",
    "--threads",
    "1",
    "--preprocess",
    "--preprocess-threads",
    "2",
];
const THREADED_QUANT: &[&str] = &["quant", "--worker-budget", "2", "--threads", "2"];

fn streamed_parameters(
    paths: &ProjectPaths,
    db: &Database,
    arguments: &[&str],
    decodes: u64,
) -> serde_json::Value {
    let counters = success_metrics(&paths.root, arguments).counters;
    assert_eq!(counters.fastq_decode_passes, decodes);
    assert_eq!(counters.temp_bytes_written, 0);
    assert_verified_generation(db, OutputGroup::Quant, "RUN1");
    let current = published_paths(paths, db);
    let mut manifest: serde_json::Value = crate::support::tables::quant_manifest(&current, "RUN1");
    manifest["parameters"].take()
}

#[test]
fn large_line_limit_does_not_force_a_large_reservation_for_short_reads() {
    let (root, paths, db) = temporary_project(|root| quant_support::setup_runs(root, 1, false));
    configure_project(&paths, &db, |config| {
        config.resources.memory_mb = 224;
        config.quant.fastq_max_line_mb = 64;
    });
    let counters = success_metrics(root.path(), PREPROCESS).counters;
    assert_eq!(counters.fastq_decode_passes, 2);
    assert_eq!(counters.temp_bytes_written, 0);
    assert_verified_generation(&db, OutputGroup::Preprocess, "RUN1");
    assert_verified_generation(&db, OutputGroup::Quant, "RUN1");
}

#[test]
fn quantification_admits_total_decoded_lanes_and_reuses_without_reapplying_work_limits() {
    let (root, paths, db) = temporary_project(|root| setup(root, false));
    add_lanes(&paths, &db);
    configure_project(&paths, &db, |config| {
        config.resources.memory_mb = 1024;
        config.quant.fastq_max_decoded_mb = 1;
    });
    let result = command(root.path(), QUANT);
    assert!(!result.status.success());
    assert_eq!(run_state(&db, "RUN1"), RunState::QuantFailed);
    assert_run_failure_conditions(&db, 0, "quant", &["RUN1"], Condition::ResourceRefused);
    assert_no_generation(&db, OutputGroup::Quant, "RUN1");
    let good = ["RUN2", "RUN3", "RUN4"].map(|run| generation_head(&db, OutputGroup::Quant, run));
    configure_project(&paths, &db, |config| config.quant.fastq_max_decoded_mb = 0);
    success(root.path(), QUANT);
    assert_eq!(run_state(&db, "RUN1"), RunState::QuantDone);
    for head in good {
        assert_eq!(
            generation_head(&db, OutputGroup::Quant, &head.subject),
            head
        );
    }
    let current = published_paths(&paths, &db);
    let manifest: serde_json::Value = crate::support::tables::quant_manifest(&current, "RUN1");
    assert_eq!(manifest["parameters"]["fastq_execution"]["lanes"], 3);
    assert_eq!(
        manifest["parameters"]["resource_execution"]["estimate"]["staging_bytes"],
        0
    );
    assert_eq!(
        manifest["parameters"]["resource_execution"]["estimate"]["model"],
        "kallistors-streaming-mapping-em-v4"
    );
    assert!(
        manifest["parameters"]["fastq_execution"]["decoded_bytes"]
            .as_u64()
            .unwrap()
            > 1024 * 1024
    );
    let heads = db.generation_heads().unwrap();
    let attempts = db.list_job_attempts(100).unwrap().len();
    configure_project(&paths, &db, |config| config.quant.fastq_max_decoded_mb = 1);
    success(root.path(), QUANT);
    assert_eq!(db.generation_heads().unwrap(), heads);
    assert_eq!(db.list_job_attempts(100).unwrap().len(), attempts);
}

#[test]
fn single_end_plain_reads_stream_once_at_301_and_400_bases() {
    for length in [301, 400] {
        assert_single_end_admission(length, false);
    }
}

#[test]
fn uncapped_multimember_gzip_streams_once_at_400_bases() {
    assert_single_end_admission(400, true);
}

#[test]
fn mixed_plain_and_gzip_lanes_stream_under_a_tight_memory_limit() {
    let (_temp, paths, db) = temporary_project(|root| setup(root, false));
    set_memory(&paths, &db, 224);

    let raw = paths.raw_run_dir("RUN1");
    let plain = raw.join("reads.fastq");
    fs::write(&plain, fs::read(&plain).unwrap().repeat(400)).unwrap();
    record_raw(&db, "RUN1", &plain);
    let compressed = raw.join("reads.fastq.gz");
    write_gzip(
        &compressed,
        format!("@long\n{}\n+\n{}\n", "A".repeat(1000), "I".repeat(1000)),
    );
    record_raw(&db, "RUN1", &compressed);

    let execution = &streamed_parameters(&paths, &db, QUANT, 5)["fastq_execution"];
    assert_eq!(execution["lanes"], 2);
    assert_eq!(execution["fragments"], 401);
}

#[test]
fn many_small_lanes_stream_under_a_tight_memory_limit() {
    let (_temp, paths, db) = temporary_project(|root| setup(root, false));
    set_memory(&paths, &db, 224);

    let raw = paths.raw_run_dir("RUN1");
    let read = fs::read(raw.join("reads.fastq")).unwrap();
    let lane = read.repeat(2_500);
    for number in 0..8 {
        let path = raw.join(format!("lane_{number}.fastq"));
        fs::write(&path, &lane).unwrap();
        record_raw(&db, "RUN1", &path);
    }
    let compressed = raw.join("lane_gzip.fastq.gz");
    write_gzip(&compressed, &read);
    record_raw(&db, "RUN1", &compressed);

    let execution = &streamed_parameters(&paths, &db, QUANT, 13)["fastq_execution"];
    assert_eq!(execution["lanes"], 10);
    assert_eq!(execution["fragments"], 20_002);
}

// Keep each case individually runnable and eligible for test parallelism.
macro_rules! admission_cases {
    ($check:ident; $($test:ident: ($($argument:expr),+)),+ $(,)?) => {$(
        #[test]
        fn $test() {
            $check($($argument),+);
        }
    )+};
}

admission_cases!(assert_long_header_admission;
    large_lane_with_a_late_long_header_streams_in_a_small_pool: (4, 224, 48 * 1024, QUANT),
    late_header_streams_with_observed_bounds_when_growth_is_refused: (1, 258, 2 * 1024 * 1024, THREADED_QUANT),
    oversized_fastq_description_streams_with_a_smaller_scratch_claim: (1, 256, 16 * 1024 * 1024, QUANT),
);

#[test]
fn impossible_quant_memory_caps_do_not_trigger_exact_sizing() {
    const MIB: usize = 1024 * 1024;
    // Exercise a pool below fixed mapping costs and a pool that starts the
    // mapper but cannot retain the sequence and quality of a late long read.
    for (memory_mb, sequence_bytes, decodes) in [(104, 0, 0), (144, 10 * MIB, 1)] {
        let (root, paths, db) = temporary_project(|root| quant_support::setup_runs(root, 1, false));
        let mut config = ProjectConfig::load(&paths.config_path).unwrap();
        config.resources.memory_mb = memory_mb;
        config.quant.match_cache_mb = 64;
        config.quant.bootstraps = 0;
        if sequence_bytes > 0 {
            config.quant.fastq_max_line_mb = 12;
            let path = paths.raw_run_dir("RUN1").join("reads.fastq");
            let mut lane = fs::read(&path).unwrap().repeat(4_000);
            lane.extend_from_slice(b"@long\n");
            lane.extend(std::iter::repeat_n(b'A', sequence_bytes));
            lane.extend_from_slice(b"\n+\n");
            lane.extend(std::iter::repeat_n(b'I', sequence_bytes));
            lane.push(b'\n');
            fs::write(&path, lane).unwrap();
            record_raw(&db, "RUN1", &path);
        }
        save(&paths, &db, &config);

        let metrics = root.path().join("metrics.json");
        let output = commands::measured_command(root.path(), &metrics)
            .args(QUANT)
            .output()
            .unwrap();
        assert!(
            !output.status.success(),
            "quantification succeeded with {memory_mb} MiB of memory"
        );
        assert_run_failure_conditions(&db, 0, "quant", &["RUN1"], Condition::ResourceRefused);
        assert_eq!(run_state(&db, "RUN1"), RunState::QuantFailed);
        assert_no_generation(&db, OutputGroup::Quant, "RUN1");
        let report: serde_json::Value = crate::support::tables::read_json(metrics);
        assert_eq!(
            report["metrics"]["counters"]["fastq_decode_passes"],
            decodes
        );
        assert_eq!(report["metrics"]["counters"]["temp_bytes_written"], 0);
    }
}

fn assert_long_header_admission(
    runs: usize,
    memory_mb: u64,
    header_bytes: usize,
    arguments: &[&str],
) {
    let (_root, paths, db) = temporary_project(|root| quant_support::setup_runs(root, runs, false));
    configure_project(&paths, &db, |config| {
        config.resources.memory_mb = memory_mb;
        config.quant.fastq_max_line_mb = config
            .quant
            .fastq_max_line_mb
            .max((header_bytes + 6).div_ceil(1024 * 1024));
    });

    let record_bytes = write_long_header_lane(&paths, &db, 25_000, header_bytes);

    let parameters = streamed_parameters(&paths, &db, arguments, runs as u64);
    let execution = &parameters["fastq_execution"];
    assert_eq!(execution["fragments"], 25_001);
    assert_eq!(execution["max_record_bytes"], record_bytes);
}

#[test]
fn late_long_read_grows_the_mapping_reservation_in_one_pass() {
    let (root, paths, db) = temporary_project(|root| setup(root, false));
    set_memory(&paths, &db, 288);
    let path = paths.raw_run_dir("RUN1").join("reads.fastq");
    let short = fs::read(&path).unwrap();
    let reference = fs::read_to_string(root.path().join("transcripts.fa")).unwrap();
    let sequence = &reference.lines().nth(1).unwrap()[30..1030];
    let mut encoder = flate2::write::GzEncoder::new(
        fs::File::create(&path).unwrap(),
        flate2::Compression::default(),
    );
    for _ in 0..8_000 {
        encoder.write_all(&short).unwrap();
    }
    write!(encoder, "@long\n{sequence}\n+\n{}", "I".repeat(1000)).unwrap();
    encoder.finish().unwrap();
    record_raw(&db, "RUN1", &path);

    let parameters = streamed_parameters(&paths, &db, THREADED_QUANT, 4);
    assert_eq!(parameters["fastq_execution"]["fragments"], 8001);
    assert_eq!(parameters["fastq_execution"]["max_sequence_bytes"], 1000);
    let execution = &parameters["resource_execution"];
    let estimate = &execution["estimate"];
    assert_eq!(estimate["model"], "kallistors-streaming-mapping-em-v4");
    let claim = execution["reservations"]
        .as_array()
        .unwrap()
        .iter()
        .find(|claim| claim["owner"]["stage"] == "quant.run")
        .unwrap();
    assert_eq!(
        claim["requested"]["memory_bytes"],
        estimate["run_memory_bytes"]
    );
}

admission_cases!(assert_paired_admission;
    mixed_length_paired_jobs_fit_without_a_sizing_pass: (
        1024, &[([100, 350], 12_000), ([40; 2], 1), ([1000; 2], 1)], 5
    ),
    one_paired_batch_streams_when_the_usual_window_does_not_fit: (350, &[([100; 2], 3000), ([40; 2], 1)], 5),
    asymmetric_paired_reads_stream_under_a_compact_memory_limit: (320, &[([50, 250], 120_000)], 5),
    only_the_long_mate_grows_its_packed_sequence_buffer: (380, &[([50, 400], 24_000)], 5),
    observed_mate_lengths_keep_a_late_outlier_streaming: (340, &[([50, 350], 36_000), ([50, 1100], 1)], 5),
);

#[test]
fn short_library_with_many_mapping_targets_streams_below_a_batch_allowance() {
    assert_paired_fixture(352, &[([100; 2], 4)], 2, |root| {
        quant_support::setup_with_transcripts(root, 1, false, 1024)
    });
}

fn assert_paired_admission(memory_mb: u64, shapes: &[([usize; 2], usize)], decodes: u64) {
    assert_paired_fixture(memory_mb, shapes, decodes, |root| setup(root, false));
}

fn assert_paired_fixture(
    memory_mb: u64,
    shapes: &[([usize; 2], usize)],
    decodes: u64,
    fixture: impl FnOnce(&std::path::Path) -> (ProjectPaths, Database),
) {
    let (root, paths, db) = temporary_project(fixture);
    set_memory(&paths, &db, memory_mb);
    register_paired_reads(root.path(), &paths, &db, shapes);
    let execution = &streamed_parameters(&paths, &db, THREADED_QUANT, decodes)["fastq_execution"];
    assert_eq!(
        execution["fragments"],
        shapes.iter().map(|(_, count)| count).sum::<usize>()
    );
    let lengths = || shapes.iter().flat_map(|(lengths, _)| lengths);
    assert_eq!(execution["min_sequence_bytes"], *lengths().min().unwrap());
    assert_eq!(execution["max_sequence_bytes"], *lengths().max().unwrap());
}

fn register_paired_reads(
    root: &std::path::Path,
    paths: &ProjectPaths,
    db: &Database,
    shapes: &[([usize; 2], usize)],
) {
    use rnaa_storage::LibraryLayout;

    let mut run = annotated_run(db, "RUN1");
    run.library_layout = LibraryLayout::Paired;
    db.upsert_run(&run).unwrap();
    let raw = paths.raw_run_dir("RUN1");
    db.delete_artifact(raw.join("reads.fastq").to_str().unwrap())
        .unwrap();
    let reference = fs::read_to_string(root.join("transcripts.fa")).unwrap();
    let sequence = reference.lines().nth(1).unwrap();
    for (index, &kind) in LibraryLayout::Paired.raw_fastq_roles().iter().enumerate() {
        let mate = index + 1;
        let path = raw.join(format!("reads_{mate}.fastq.gz"));
        let mut encoder = flate2::write::GzEncoder::new(
            fs::File::create(&path).unwrap(),
            flate2::Compression::default(),
        );
        for &(lengths, count) in shapes {
            let length = lengths[index];
            let record = format!(
                "@read/{mate}\n{}\n+\n{}\n",
                &sequence[30..30 + length],
                "I".repeat(length)
            );
            for _ in 0..count {
                encoder.write_all(record.as_bytes()).unwrap();
            }
        }
        encoder.finish().unwrap();
        db.record_artifact(&crate::support::project::artifact_record(
            db.project_id(),
            Some("RUN1"),
            kind,
            &path,
        ))
        .unwrap();
    }
}

#[test]
fn paired_counts_reuse_requires_the_same_effective_sampling_threads() -> anyhow::Result<()> {
    use rnaa_storage::{StageManifest, generations::OutputGroup};

    let root = tempfile::tempdir()?;
    let (paths, db) = quant_support::setup_runs(root.path(), 1, false);
    register_paired_reads(root.path(), &paths, &db, &[([100; 2], 24)]);
    // As in projects from before `quant.fragment_length_threads`.
    crate::support::project::configure_project(&paths, &db, |config| {
        config.quant.fragment_length_threads = 0;
    });
    let config_text = fs::read(&paths.config_path)?;
    let run = |threads, budget, expected_threads| -> anyhow::Result<_> {
        success(
            root.path(),
            &["quant", "--threads", threads, "--worker-budget", budget],
        );
        let head = db.generation_head(OutputGroup::Quant, "RUN1")?.unwrap();
        let manifest: StageManifest = quant_manifest(&head.paths(&paths)?, "RUN1");
        let request = manifest.verified_request::<serde_json::Value>()?.unwrap();
        assert_eq!(
            request.parameters["paired_sampling_threads"],
            expected_threads
        );
        assert_eq!(manifest.parameters["threads"], expected_threads);
        assert_eq!(request.digest()?, head.request_sha256);
        assert_eq!(fs::read(&paths.config_path)?, config_text);
        Ok(head)
    };

    let serial = run("2", "1", 1)?;
    assert_eq!(run("1", "2", 1)?, serial);
    if std::thread::available_parallelism().is_ok_and(|cpus| cpus.get() >= 2) {
        let threaded = run("2", "2", 2)?;
        assert_ne!(threaded.request_sha256, serial.request_sha256);
        assert_eq!(run("2", "2", 2)?, threaded);
        assert_eq!(run("2", "1", 1)?, serial);
    }
    Ok(())
}

fn assert_single_end_admission(length: usize, gzip: bool) {
    let (root, paths, db) = temporary_project(|root| setup(root, false));
    set_memory(&paths, &db, 1024);
    let reference = fs::read_to_string(root.path().join("transcripts.fa")).unwrap();
    let sequence = &reference.lines().nth(1).unwrap()[30..30 + length];
    let path = paths.raw_run_dir("RUN1").join("reads.fastq");
    let read = format!("@long\n{sequence}\n+\n{}", "I".repeat(length));
    if gzip {
        let mut file = fs::File::create(&path).unwrap();
        for member in read.as_bytes().chunks(read.len().div_ceil(2)) {
            let mut encoder =
                flate2::write::GzEncoder::new(&mut file, flate2::Compression::default());
            encoder.write_all(member).unwrap();
            encoder.finish().unwrap();
        }
    } else {
        fs::write(&path, read).unwrap();
    }
    record_raw(&db, "RUN1", &path);

    let parameters = streamed_parameters(&paths, &db, QUANT, 4);
    assert_eq!(
        parameters["resource_execution"]["estimate"]["model"],
        "kallistors-streaming-mapping-em-v4"
    );
    assert_eq!(parameters["fastq_execution"]["max_sequence_bytes"], length);
    assert_eq!(parameters["fastq_execution"]["fragments"], 1);
}

#[test]
fn preprocessing_decoded_cap_is_aggregate_and_successful_outputs_survive_resource_changes() {
    let (root, paths, db) = temporary_project(|root| setup(root, false));
    add_lanes(&paths, &db);
    configure_project(&paths, &db, |config| {
        config.quant.preprocess_max_input_mb = 1
    });
    let result = command(root.path(), PREPROCESS);
    assert!(!result.status.success());
    assert_eq!(run_state(&db, "RUN1"), RunState::PreprocessFailed);
    assert_run_failure_conditions(&db, 0, "preprocess", &["RUN1"], Condition::ResourceRefused);
    assert_no_generation(&db, OutputGroup::Preprocess, "RUN1");
    configure_project(&paths, &db, |config| {
        config.quant.preprocess_max_input_mb = 4
    });
    success(root.path(), PREPROCESS);
    let current = generation_head(&db, OutputGroup::Preprocess, "RUN1").preprocess_dir();
    let manifest: serde_json::Value =
        crate::support::tables::read_json(current.join("rnaa_preprocess_manifest.json"));
    let execution = &manifest["parameters"]["resource_execution"];
    assert_eq!(
        execution["resource_estimate"]["model"],
        "fasterp-run-streaming-v1"
    );
    assert_eq!(execution["resource_estimate"]["staging_bytes"], 0);
    assert_eq!(execution["options"]["batch_bytes"], 2 * 1024 * 1024);
    assert_eq!(manifest["parameters"]["algorithm_version"], 5);
    assert_eq!(manifest["parameters"]["engine_version"], "0.4.0");
    let heads = db.generation_heads().unwrap();
    configure_project(&paths, &db, |config| {
        config.quant.preprocess_max_input_mb = 1
    });
    success(root.path(), PREPROCESS);
    assert_eq!(db.generation_heads().unwrap(), heads);
}
