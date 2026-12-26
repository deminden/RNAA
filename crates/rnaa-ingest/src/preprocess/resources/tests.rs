use super::super::PreprocessOutput;
use super::*;
use crate::fastq::FastqInputs;
use rnaa_storage::{ArtifactKind, LibraryLayout, ManifestArtifact};
use std::io::{Read, Write};
fn run_fixture(layout: LibraryLayout) -> rnaa_storage::RunRecord {
    crate::test_support::run_record("test", "RUN1", layout, rnaa_storage::RunState::Verified)
}

#[test]
fn estimates_follow_records_and_capped_metadata_never_writes() -> Result<()> {
    let root = tempfile::tempdir()?;
    let input = crate::fastq::fixture_file(
        root.path().join("reads.fastq"),
        ArtifactKind::FastqSingle,
        fastq(&[("read".into(), 100)]),
    )?;
    let sources = FastqInputs::fixture(LibraryLayout::Single, &[input])?;
    let short = Shape {
        volume: 1 << 30,
        fragments: 1 << 22,
        record: [256; 2],
        sequence: [100; 2],
        ..Default::default()
    };
    let memory = |shape, threads, duplication| -> Result<u64> {
        let settings = Settings::new(threads, duplication);
        Ok(Estimate::new(
            shape,
            sources.paired(),
            sources.witness_json_bytes(),
            settings,
        )?
        .memory_bytes)
    };
    let base = memory(short, 4, false)?;
    // One batch is live at a time, so more input costs nothing.
    let larger = Shape {
        volume: 1 << 40,
        fragments: 1 << 32,
        ..short
    };
    assert_eq!(memory(larger, 4, false)?, base);
    assert!(base < 100 * MIB, "{base}");
    // The duplicate filter has a fixed largest size.
    assert_eq!(memory(larger, 4, true)?, base + 1024 * MIB);
    assert!(memory(short, 16, false)? > base);
    let sampled = Shape {
        sample: 64 * MIB,
        ..short
    };
    assert_eq!(memory(sampled, 4, false)?, base + 80 * MIB);
    let long = Shape {
        record: [2 * MIB; 2],
        sequence: [MIB; 2],
        ..short
    };
    // Statistics and report curves keep several values for each cycle.
    assert!(memory(long, 4, false)? > base + 2 * 1024 * MIB);

    let small = Estimate::new(
        short,
        sources.paired(),
        sources.witness_json_bytes(),
        Settings::new(1, false),
    )?;
    assert!(small.read_output_bytes > short.volume);
    let disk = |pending| small.request(root.path(), pending)?.disk_bytes();
    assert_eq!(disk(0)?, small.metadata_bytes);
    assert_eq!(disk(4096)?, small.metadata_bytes + 4096);
    assert!(small.request(root.path(), u64::MAX).is_err());

    let out = root.path().join("report.json");
    let fence = rnaa_storage::Fence::never();
    let kind = ArtifactKind::PreprocessReport.as_str();
    let long = serde_json::json!({"long":"payload"});
    let error = write_metadata(kind, &out, &long, &mut 1, &fence).unwrap_err();
    assert!(error.downcast_ref::<ResourceAdmissionError>().is_some());
    assert!(!out.exists());
    let mut remaining = 1024;
    let short = serde_json::json!({"ok":true});
    let witness = write_metadata(kind, &out, &short, &mut remaining, &fence)?;
    assert_eq!(1024 - remaining, std::fs::metadata(&out)?.len());
    assert_eq!(witness, ManifestArtifact::snapshot(kind, &out)?);
    Ok(())
}

#[test]
fn shapes_grow_by_doubling_and_stop_sampling_paired_or_long_input() {
    let limit = Shape {
        volume: 1000,
        record: [300; 2],
        ..Default::default()
    };
    let current = Shape {
        volume: 100,
        record: [100, 50],
        ..Default::default()
    };
    let mut needed = current;
    needed.observe(0, 0, 160, None);
    assert!(!current.covers(needed) && needed.covers(current));
    let grown = current.grown(needed, limit);
    assert_eq!((grown.volume, grown.record), (100, [200, 50]));
    needed.observe(1, 0, 290, None);
    assert_eq!(current.grown(needed, limit).record, [200, 290]);

    let mut seen = FastqSummary {
        fragments: 10,
        max_sequence_bytes: 70,
        total_sequence_bytes: 700,
        ..Default::default()
    };
    let mut shape = Shape::default();
    shape.observe(0, 1500, 150, Some(&seen));
    assert_eq!((shape.sample, shape.fragments), (1500, 10));
    seen.total_sequence_bytes = SAMPLE_BASES + 1;
    shape.observe(0, 9000, 150, Some(&seen));
    assert_eq!((shape.volume, shape.sample), (9000, 1500));
    seen.total_sequence_bytes = 0;
    seen.paired = true;
    shape.observe(1, 9500, 150, Some(&seen));
    assert_eq!((shape.volume, shape.sample), (9500, 1500));
}

/// Records of an `ACGT` repeat, with a header and a length each.
fn fastq(records: &[(String, usize)]) -> String {
    records
        .iter()
        .map(|(header, bases)| {
            let sequence = &"ACGT".repeat(bases.div_ceil(4))[..*bases];
            format!("@{header}\n{sequence}\n+\n{}\n", "I".repeat(*bases))
        })
        .collect()
}

fn short_reads(count: usize) -> Vec<(String, usize)> {
    (0..count)
        .map(|index| (format!("r{index:06}"), 100))
        .collect()
}

#[test]
fn unusual_records_stream_unchanged_in_small_pools() -> Result<()> {
    let header = |bytes| "h".repeat(bytes);
    let with = |mut reads: Vec<_>, record| {
        reads.push(record);
        reads
    };
    for (name, reads, memory_mb) in [
        ("one tiny read", vec![("r".into(), 20)], 70),
        ("short reads", short_reads(1500), 80),
        ("long headers", vec![(header(1000), 100); 1000], 96),
        // A 2044-base read with this header takes exactly 4096 wire bytes.
        (
            "wire limit",
            with(short_reads(1500), ("end".into(), 2044)),
            96,
        ),
        (
            "late long read",
            with(short_reads(1500), ("end".into(), 10_000)),
            200,
        ),
        (
            "late long header",
            with(short_reads(5000), (header(2_100_000), 350)),
            128,
        ),
        (
            "first long header",
            with(vec![(header(700_000), 100)], ("r".into(), 90)),
            96,
        ),
    ] {
        let root = tempfile::tempdir()?;
        let mut reads = fastq(&reads);
        for gzip in [true, false] {
            let dir = root.path().join(gzip.to_string());
            std::fs::create_dir(&dir)?;
            let source = dir.join("reads.fastq");
            if gzip {
                std::fs::write(&source, crate::fastq::gzip_fixture(&reads)?)?;
            } else {
                // The last newline is optional in the input.
                std::fs::write(&source, reads.trim_end())?;
            }
            let outputs = admitted_preprocess(&dir, source, memory_mb)
                .with_context(|| format!("{name}, gzip {gzip}"))?;
            read_execution(&outputs)?;
            assert_eq!(outputs.passed_reads, reads.lines().count() / 4, "{name}");
            assert!(decoded(&outputs.fastqs[0].path)? == reads, "{name} changed");
            let output_dir = Path::new(&outputs.manifest.path).parent().unwrap();
            assert_eq!(std::fs::read_dir(output_dir)?.count(), 3);
        }
        reads.clear();
    }
    Ok(())
}

#[test]
fn uneven_mates_stream_unchanged_in_small_pools() -> Result<()> {
    type Special = (usize, usize);
    // Per mate, the header and sequence length of the last pair.
    let cases: [(u64, [Special; 2]); 4] = [
        (100, [(6, 100), (6, 100)]),
        (160, [(3 * MIB as usize, 100), (6, 100)]),
        (130, [(6, 100), (6, 8000)]),
        (190, [(6, 100), (6, 12_000)]),
    ];
    for (memory_mb, last) in cases {
        let root = tempfile::tempdir()?;
        let mut inputs = Vec::new();
        let mut expected = Vec::new();
        for (mate, kind) in [ArtifactKind::FastqR1, ArtifactKind::FastqR2]
            .into_iter()
            .enumerate()
        {
            let (header, bases) = last[mate];
            let mut reads: Vec<_> = short_reads(2500)
                .into_iter()
                .map(|(name, bases)| (format!("{name}/{}", mate + 1), bases))
                .collect();
            reads.push((format!("end/{} {}", mate + 1, "H".repeat(header)), bases));
            let reads = fastq(&reads);
            let path = root.path().join(format!("reads_{mate}.fastq.gz"));
            std::fs::write(&path, crate::fastq::gzip_fixture(&reads)?)?;
            inputs.push(preprocess_input(kind, path)?);
            expected.push(reads);
        }
        let run = run_fixture(LibraryLayout::Paired);
        let outputs = admitted_preprocess_inputs(root.path(), &run, &inputs, memory_mb)
            .with_context(|| format!("{last:?}"))?;
        assert_eq!(outputs.passed_reads, 2 * 2501);
        let estimate = &read_execution(&outputs)?["resource_estimate"];
        assert!(estimate["metadata_bytes"].as_u64().unwrap() < 2 * MIB);
        for (file, reads) in outputs.fastqs.iter().zip(expected) {
            assert!(decoded(&file.path)? == reads, "{last:?} changed");
        }
    }
    Ok(())
}

#[test]
fn gzip_expansion_grows_memory_and_reserves_encoded_output_without_preflight() -> Result<()> {
    let root = tempfile::tempdir()?;
    let source = root.path().join("reads.fastq.gz");
    // Too few reads for adapter detection, which would trim this repeat.
    let record = fastq(&[("r".repeat(2300), 100)]);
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
    // Encoded bytes pass through rolling disk windows, so their total can
    // exceed the last window but stays far below the decoded bound.
    assert!(outputs.fastqs[0].bytes < read_bound / 8);
    Ok(())
}

fn decoded(path: impl AsRef<Path>) -> Result<String> {
    let mut reads = String::new();
    flate2::read::MultiGzDecoder::new(std::fs::File::open(path)?).read_to_string(&mut reads)?;
    Ok(reads)
}

fn read_execution(output: &PreprocessOutput) -> Result<serde_json::Value> {
    let mut manifest: rnaa_storage::StageManifest =
        serde_json::from_reader(std::fs::File::open(&output.manifest.path)?)?;
    let execution = manifest.parameters["resource_execution"].take();
    assert_eq!(
        execution["resource_estimate"]["model"], "fasterp-run-streaming-v1",
        "{}",
        output.manifest.path
    );
    assert_eq!(execution["resource_estimate"]["staging_bytes"], 0);
    assert_eq!(
        execution["resource_estimate"]["memory_bytes"],
        execution["resource_reservation"]["requested"]["memory_bytes"]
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

fn preprocess_input(kind: ArtifactKind, source: std::path::PathBuf) -> Result<ManifestArtifact> {
    ManifestArtifact::snapshot(kind.as_str(), &source)
}

fn admitted_preprocess_inputs(
    root: &Path,
    run: &rnaa_storage::RunRecord,
    inputs: &[ManifestArtifact],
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
