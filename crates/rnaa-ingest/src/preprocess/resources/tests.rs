use super::super::PreprocessOutput;
use super::*;
use crate::fastq::FastqInputs;
use rnaa_storage::{ArtifactKind, LibraryLayout, VerifiedFile};
use std::io::{Read, Write};
fn run_fixture(layout: LibraryLayout) -> rnaa_storage::RunRecord {
    crate::test_support::run_record("test", "RUN1", layout, rnaa_storage::RunState::Verified)
}

#[test]
fn estimates_grow_with_real_records_and_capped_metadata_never_writes() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("reads.fastq");
    let input = crate::fastq::fixture_file(
        path,
        ArtifactKind::FastqSingle,
        format!("@read\n{}\n+\n{}\n", "ACGT".repeat(25), "I".repeat(100)),
    )?;
    let sources = FastqInputs::fixture(LibraryLayout::Single, &[input])?;
    let summary = sources.inspect(&rnaa_storage::Fence::never())?;
    let estimate = |threads| {
        let mut options = NativeProcessOptions::for_threads(threads);
        options.max_in_flight_batches = 1;
        Estimate::new(&summary, &sources, options)
    };
    let small = estimate(1)?;
    let parallel = estimate(4)?;
    // One record fits one batch. Only the extra thread stacks differ.
    assert_eq!(
        parallel.memory_bytes - small.memory_bytes,
        (4 - 1) * 2 * MIB
    );
    assert_eq!(small.staging_bytes, 0);
    assert!(small.read_output_bytes > summary.normalized_bytes()?);
    // Once one batch reserves the whole library, a larger window cannot
    // multiply its decoded data or its two record descriptors.
    let sparse = FastqSummary {
        fragments: 2,
        min_record_bytes: 8,
        max_record_bytes: 64 * 1024,
        r1_normalized_bytes: 64 * 1024 + 8,
        ..Default::default()
    };
    let mut options = NativeProcessOptions::for_threads(2);
    options.batch_bytes = 32 * 1024;
    let wide = Estimate::new(&sparse, &sources, options)?;
    options.max_in_flight_batches = 1;
    assert_eq!(
        wide.memory_bytes,
        Estimate::new(&sparse, &sources, options)?.memory_bytes
    );
    let out = root.path().join("report.json");
    let fence = rnaa_storage::Fence::never();
    let kind = ArtifactKind::PreprocessReport.as_str();
    let error = write_metadata(
        kind,
        &out,
        &serde_json::json!({"long":"payload"}),
        &mut 1,
        &fence,
    )
    .unwrap_err();
    assert!(error.downcast_ref::<ResourceAdmissionError>().is_some());
    assert!(!out.exists());
    let mut remaining = 1024;
    let witness = write_metadata(
        kind,
        &out,
        &serde_json::json!({"ok":true}),
        &mut remaining,
        &fence,
    )?;
    assert_eq!(1024 - remaining, std::fs::metadata(&out)?.len());
    assert_eq!(witness, ManifestArtifact::snapshot(kind, &out)?);
    assert_eq!(
        small.request(root.path(), 0)?.disk_bytes()?,
        small.metadata_bytes
    );
    assert_eq!(
        small.request(root.path(), 4096)?.disk_bytes()?,
        small.metadata_bytes + 4096
    );
    assert!(small.request(root.path(), u64::MAX).is_err());
    Ok(())
}

#[test]
fn long_record_streams_at_the_wire_limit_without_a_final_newline() -> Result<()> {
    // A 2044-base read with the fixture header takes exactly 4096 wire bytes.
    assert_long_record(1500, 511, 512, 3)
}

#[test]
fn late_long_record_grows_the_admitted_window_and_streams() -> Result<()> {
    assert_long_record(1500, 550, 512, 3)
}

#[test]
fn late_long_description_retries_with_one_compact_batch() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("reads.fastq.gz");
    let body = format!("\n{}\n+\n{}\n", &"ACGT".repeat(88)[..350], "I".repeat(350));
    let mut reads: String = (0..5000).map(|i| format!("@read{i:06}/1{body}")).collect();
    reads.push_str(&format!("@last/1 {}{body}", "H".repeat(2_100_000)));
    std::fs::write(&path, crate::fastq::gzip_fixture(&reads)?)?;
    let outputs = admitted_preprocess(root.path(), path, 101)?;
    assert_eq!(outputs.passed_reads, 5001);
    let execution = read_execution(&outputs)?;
    assert_eq!(execution["options"]["batch_bytes"], 64 * 1024);
    assert_eq!(execution["batch_window"]["limit"], 1);
    assert_eq!(decoded(&outputs.fastqs[0].path)?, reads);
    Ok(())
}

#[test]
fn long_headers_on_short_reads_fit_the_streaming_record_budget() -> Result<()> {
    let root = tempfile::tempdir()?;
    let source = root.path().join("reads.fastq");
    let record = format!(
        "@{}\n{}\n+\n{}\n",
        "r".repeat(1000),
        "ACGT".repeat(25),
        "I".repeat(100)
    );
    std::fs::write(&source, record.repeat(1000))?;
    let outputs = admitted_preprocess(root.path(), source, 160)?;
    assert_eq!(outputs.passed_reads, 1000);
    let execution = read_execution(&outputs)?;
    assert!(
        execution["resource_estimate"]["metadata_bytes"]
            .as_u64()
            .unwrap()
            < 2 * MIB
    );
    assert_eq!(
        execution["resource_estimate"]["memory_bytes"],
        execution["resource_reservation"]["requested"]["memory_bytes"]
    );
    Ok(())
}

#[test]
fn one_compact_batch_streams_when_the_usual_window_exceeds_memory() -> Result<()> {
    let root = tempfile::tempdir()?;
    let record = format!(
        "@{}\n{}\n+\n{}\n",
        "r".repeat(1000),
        "ACGT".repeat(25),
        "I".repeat(100)
    );
    let reads = record.repeat(1000);
    let source = root.path().join("reads.fastq");
    std::fs::write(&source, &reads)?;
    let outputs = admitted_preprocess(root.path(), source, 79)?;
    let execution = read_execution(&outputs)?;
    assert_eq!(execution["options"]["batch_bytes"], 64 * 1024);
    assert_eq!(execution["batch_window"]["limit"], 1);
    assert_eq!(outputs.passed_reads, 1000);
    assert_eq!(decoded(&outputs.fastqs[0].path)?, reads);

    let roomy = tempfile::tempdir()?;
    let source = roomy.path().join("reads.fastq");
    std::fs::write(&source, &reads)?;
    let roomy = admitted_preprocess(roomy.path(), source, 512)?;
    assert_ne!(
        execution["options"]["batch_bytes"],
        read_execution(&roomy)?["options"]["batch_bytes"]
    );
    assert_eq!(
        std::fs::read(&outputs.report.path)?,
        std::fs::read(&roomy.report.path)?
    );
    Ok(())
}

#[test]
fn tiny_gzip_grows_from_a_single_empty_batch_under_tight_memory() -> Result<()> {
    let root = tempfile::tempdir()?;
    let source = root.path().join("reads.fastq.gz");
    let reads = format!("@read\n{}\n+\n{}\n", "ACGT".repeat(20), "I".repeat(80)).repeat(16);
    let mut gzip =
        flate2::write::GzEncoder::new(std::fs::File::create(&source)?, flate2::Compression::fast());
    gzip.write_all(reads.as_bytes())?;
    gzip.finish()?;
    let outputs = admitted_preprocess(root.path(), source, 78)?;
    let execution = read_execution(&outputs)?;
    assert_eq!(execution["batch_window"]["final_limit"], 1);
    assert_eq!(decoded(&outputs.fastqs[0].path)?, reads);
    Ok(())
}

#[test]
fn tight_preprocessing_grows_the_record_buffer_before_trimming() -> Result<()> {
    let root = tempfile::tempdir()?;
    let source = root.path().join("reads.fastq");
    let body = format!("\n{}\n+\n{}\n", "ACGT".repeat(25), "I".repeat(100));
    let mut reads = format!("@{}{body}", "r".repeat(1000)).repeat(1000);
    reads.push_str(&format!("@{}{body}", "h".repeat(48 * 1024)));
    std::fs::write(&source, &reads)?;
    let outputs = admitted_preprocess(root.path(), source, 97)?;
    let execution = read_execution(&outputs)?;
    assert_eq!(
        execution["resource_estimate"]["memory_bytes"],
        execution["resource_reservation"]["requested"]["memory_bytes"]
    );
    assert_eq!(outputs.passed_reads, 1001);
    assert_eq!(decoded(&outputs.fastqs[0].path)?, reads);
    Ok(())
}

#[test]
fn live_batch_bytes_allow_a_late_long_read_to_stream_in_a_tight_pool() -> Result<()> {
    assert_long_record(1500, 2000, 87, 3)
}

#[test]
fn late_long_read_drains_the_window_without_restarting() -> Result<()> {
    assert_long_record(2500, 65_536, 87, 1)
}

#[test]
fn speculative_capacity_can_be_reclaimed_for_late_long_mates() -> Result<()> {
    let shapes: [(u64, &[[usize; 2]]); 2] = [
        (84, &[[65_536, 100]]),
        (86, &[[15_000, 100], [22_000, 100], [100, 65_000]]),
    ];
    let short = "ACGT".repeat(25);
    for (memory_mb, lengths) in shapes {
        let root = tempfile::tempdir()?;
        let run = run_fixture(LibraryLayout::Paired);
        let mut inputs = Vec::new();
        let mut state = 48_u64;
        for (mate, kind) in [(1, ArtifactKind::FastqR1), (2, ArtifactKind::FastqR2)] {
            let path = root.path().join(format!("reads_{mate}.fastq.gz"));
            let mut gzip = flate2::write::GzEncoder::new(
                std::fs::File::create(&path)?,
                flate2::Compression::fast(),
            );
            gzip.write_all(
                format!("@short/{mate}\n{short}\n+\n{}\n", "I".repeat(100))
                    .repeat(40)
                    .as_bytes(),
            )?;
            for (index, pair) in lengths.iter().enumerate() {
                let bases = pair[mate - 1];
                // High-entropy tails keep the encoded-size bound speculative.
                let sequence: String = if bases == short.len() {
                    short.clone()
                } else {
                    (0..bases)
                        .map(|_| {
                            state ^= state << 13;
                            state ^= state >> 7;
                            state ^= state << 17;
                            char::from(b"ACGT"[state as usize % 4])
                        })
                        .collect()
                };
                write!(
                    gzip,
                    "@end{index}/{mate}\n{sequence}\n+\n{}\n",
                    "I".repeat(bases)
                )?;
            }
            gzip.finish()?;
            inputs.push(preprocess_input(kind, path)?);
        }
        let outputs = admitted_preprocess_inputs(root.path(), &run, &inputs, memory_mb)?;
        read_execution(&outputs)?;
        assert_eq!(outputs.passed_reads, 40 + lengths.len());
    }
    Ok(())
}

#[test]
fn asymmetric_mate_buffers_fit_without_a_sizing_pass() -> Result<()> {
    let body = |bases: usize| format!("\n{}\n+\n{}\n", "ACGT".repeat(bases / 4), "I".repeat(bases));
    let short = body(100);
    for (memory_mb, long_header, bases) in
        [(156, true, 100), (228, false, 8000), (484, false, 131_072)]
    {
        let long = body(bases);
        let root = tempfile::tempdir()?;
        let run = run_fixture(LibraryLayout::Paired);
        let mut inputs = Vec::new();
        let mut expected = Vec::new();
        for (mate, kind) in [(1, ArtifactKind::FastqR1), (2, ArtifactKind::FastqR2)] {
            let mut reads = format!("@short/{mate}{short}").repeat(2500);
            reads.push_str(&format!("@end/{mate}"));
            if long_header && mate == 1 {
                reads.push(' ');
                reads.extend(std::iter::repeat_n('H', 3 * MIB as usize));
            }
            reads.push_str(if !long_header && mate == 2 {
                &long
            } else {
                &short
            });
            let path = root.path().join(format!("reads_{mate}.fastq.gz"));
            let mut gzip = flate2::write::GzEncoder::new(
                std::fs::File::create(&path)?,
                flate2::Compression::best(),
            );
            gzip.write_all(reads.as_bytes())?;
            gzip.finish()?;
            inputs.push(preprocess_input(kind, path)?);
            expected.push(reads);
        }
        let outputs = admitted_preprocess_inputs(root.path(), &run, &inputs, memory_mb)?;
        let execution = read_execution(&outputs)?;
        assert!(
            execution["resource_estimate"]["metadata_bytes"]
                .as_u64()
                .unwrap()
                < 2 * MIB
        );
        assert_eq!(outputs.fastqs.len(), expected.len());
        for (file, reads) in outputs.fastqs.iter().zip(expected) {
            assert_eq!(decoded(&file.path)?, reads);
        }
    }
    Ok(())
}

fn assert_long_record(
    short_reads: usize,
    repeats: usize,
    memory_mb: u64,
    final_batches: usize,
) -> Result<()> {
    let root = tempfile::tempdir()?;
    let source = root.path().join("reads.fastq");
    let read = |name: &str, sets: usize| {
        format!(
            "@{name}\n{}\n+\n{}\n",
            "ACGT".repeat(sets),
            "I".repeat(sets * 4)
        )
    };
    let mut reads = read("short", 25).repeat(short_reads);
    reads.push_str(&read("end", repeats));
    reads.pop();
    std::fs::write(&source, &reads)?;
    let outputs = admitted_preprocess(root.path(), source, memory_mb)?;
    assert_eq!(outputs.passed_reads as usize, short_reads + 1);
    let execution = read_execution(&outputs)?;
    assert_eq!(execution["batch_window"]["final_limit"], final_batches);
    assert_eq!(decoded(&outputs.fastqs[0].path)?, format!("{reads}\n"));
    let output_dir = Path::new(&outputs.manifest.path).parent().unwrap();
    assert_eq!(std::fs::read_dir(output_dir)?.count(), 3);
    Ok(())
}

#[test]
fn short_paired_batches_and_sparse_large_descriptions_stream_without_exact_sizing() -> Result<()> {
    for (memory, pairs, bases, final_bases, long, sizes) in [
        (80, 6000, [20; 2], [20; 2], 0..0, [0; 2]),
        (101, 5, [100; 2], [100; 2], 1..2, [1_000_000; 2]),
        (88, 32, [100; 2], [100; 2], 16..32, [775_000, 0]),
        (92, 8, [100; 2], [100; 2], 4..8, [950_000, 0]),
        (80, 5001, [600, 40], [2500, 40], 0..0, [0; 2]),
        (
            94,
            5001,
            [350, 20],
            [350, 20],
            5000..5001,
            [700_000, 600_000],
        ),
    ] {
        let root = tempfile::tempdir()?;
        let run = run_fixture(LibraryLayout::Paired);
        let body = |bases: usize| {
            format!(
                "\n{}\n+\n{}\n",
                &"ACGT".repeat(bases.div_ceil(4))[..bases],
                "I".repeat(bases)
            )
        };
        let mut mates = Vec::new();
        for (mate, kind) in [(1, ArtifactKind::FastqR1), (2, ArtifactKind::FastqR2)] {
            let path = root.path().join(format!("reads_{mate}.fastq.gz"));
            let typical = body(bases[mate - 1]);
            let last = body(final_bases[mate - 1]);
            let size = sizes[mate - 1];
            let description = if size == 0 {
                String::new()
            } else {
                format!(" {}", "H".repeat(size))
            };
            let reads: String = (0..pairs)
                .map(|record| {
                    let header = if long.contains(&record) {
                        &description
                    } else {
                        ""
                    };
                    let bases = if record + 1 == pairs { &last } else { &typical };
                    format!("@id{record:06}/{mate}{header}{bases}")
                })
                .collect();
            let file = std::fs::File::create(&path)?;
            let mut gzip = flate2::write::GzEncoder::new(file, flate2::Compression::best());
            gzip.write_all(reads.as_bytes())?;
            gzip.finish()?;
            mates.push((preprocess_input(kind, path)?, reads));
        }
        let (inputs, expected): (Vec<_>, Vec<_>) = mates.into_iter().unzip();
        let output = admitted_preprocess_inputs(root.path(), &run, &inputs, memory)?;
        read_execution(&output)?;
        assert_eq!(output.fastqs.len(), expected.len());
        for (file, reads) in output.fastqs.iter().zip(expected) {
            assert_eq!(decoded(&file.path)?, reads);
        }
    }
    Ok(())
}

#[test]
fn gzip_expansion_grows_memory_and_reserves_encoded_output_without_preflight() -> Result<()> {
    let root = tempfile::tempdir()?;
    let source = root.path().join("reads.fastq.gz");
    let record = format!("@read\n{}\n+\n{}\n", "ACGT".repeat(25), "I".repeat(100));
    let reads = (20 * MIB / record.len() as u64) + 2;
    let mut gzip =
        flate2::write::GzEncoder::new(std::fs::File::create(&source)?, flate2::Compression::fast());
    for _ in 0..reads {
        gzip.write_all(record.as_bytes())?;
    }
    // The late longer read grows the buffer allowance after the gzip writer
    // has flushed its input buffer.
    write!(
        gzip,
        "@last\n{}\n+\n{}\n",
        "ACGT".repeat(300),
        "I".repeat(1200)
    )?;
    assert!(gzip.finish()?.metadata()?.len() * 32 < 16 * MIB);
    let outputs = admitted_preprocess(root.path(), source, 512)?;
    assert_eq!(outputs.passed_reads as u64, reads + 1);
    let execution = read_execution(&outputs)?;
    let estimate = &execution["resource_estimate"];
    let read_bound = estimate["read_output_bytes"].as_u64().unwrap();
    let metadata_bound = estimate["metadata_bytes"].as_u64().unwrap();
    let reserved = execution["resource_reservation"]["requested"]["disks"][0]["bytes"]
        .as_u64()
        .unwrap();
    assert!(read_bound > 20 * MIB + 128 * 1024);
    assert!(reserved > metadata_bound && reserved <= metadata_bound + MIB);
    assert!(outputs.fastqs[0].bytes < reserved - metadata_bound);
    Ok(())
}

#[test]
fn late_short_record_increases_the_streaming_memory_reservation() -> Result<()> {
    let root = tempfile::tempdir()?;
    let record = format!("@read\n{}\n+\n{}\n", "ACGT".repeat(25), "I".repeat(100));
    let normal = record.repeat(1501);
    let short = format!(
        "@{}\n{}{}@last\n{}\n+\n{}\n",
        "r".repeat(164),
        record.split_once('\n').unwrap().1,
        record.repeat(1499),
        "ACGT".repeat(5),
        "I".repeat(20),
    );
    assert_eq!(normal.len(), short.len());
    let reservation = |project: &str, contents: String| -> Result<u64> {
        let path = root.path().join(project);
        std::fs::create_dir(&path)?;
        let source = path.join("reads.fastq");
        std::fs::write(&source, contents)?;
        let output = admitted_preprocess(&path, source, 512)?;
        assert_eq!(output.passed_reads, 1501);
        let execution = read_execution(&output)?;
        let estimate = &execution["resource_estimate"];
        Ok(estimate["memory_bytes"].as_u64().unwrap())
    };
    assert!(reservation("short", short)? > reservation("normal", normal)?);
    Ok(())
}

fn decoded(path: &Path) -> Result<String> {
    let mut reads = String::new();
    flate2::read::MultiGzDecoder::new(std::fs::File::open(path)?).read_to_string(&mut reads)?;
    Ok(reads)
}

fn read_execution(output: &PreprocessOutput) -> Result<serde_json::Value> {
    let mut manifest: rnaa_storage::StageManifest =
        serde_json::from_reader(std::fs::File::open(&output.manifest.path)?)?;
    let execution = manifest.parameters["resource_execution"].take();
    assert_eq!(
        execution["resource_estimate"]["model"], "fasterp-native-streaming-v1",
        "{}",
        output.manifest.path
    );
    Ok(execution)
}

fn admitted_preprocess(
    root: &Path,
    source: std::path::PathBuf,
    memory_mb: u64,
) -> Result<PreprocessOutput> {
    let input = preprocess_input(ArtifactKind::FastqSingle, source)?;
    admitted_preprocess_inputs(
        root,
        &run_fixture(LibraryLayout::Single),
        &[input],
        memory_mb,
    )
}

fn preprocess_input(kind: ArtifactKind, source: std::path::PathBuf) -> Result<VerifiedFile> {
    let witness = rnaa_storage::ManifestArtifact::snapshot(kind.as_str(), &source)?;
    Ok(VerifiedFile::from_witness(
        kind, source, &witness, "fixture",
    ))
}

fn admitted_preprocess_inputs(
    root: &Path,
    run: &rnaa_storage::RunRecord,
    inputs: &[VerifiedFile],
    memory_mb: u64,
) -> Result<PreprocessOutput> {
    let mut config = rnaa_storage::ProjectConfig::default();
    config.quant.preprocess_threads = 2;
    config.quant.fastq_max_line_mb = 64;
    config.resources.memory_mb = memory_mb;
    config.resources.pool_root = root.join("pool").display().to_string();
    crate::run_attempt::RunAttempt::start(
        root,
        run.clone(),
        &config,
        rnaa_storage::generations::OutputGroup::Preprocess,
    )?
    .preprocess(inputs, &config)
}
