use super::*;
use anyhow::{Context, Result};
use rnaa_storage::{ArtifactKind, Fence, error::condition};
use std::{
    fs,
    io::{Read, Write},
    path::Path,
};

fn input(root: &Path, name: &str, kind: ArtifactKind, text: &[u8]) -> ManifestArtifact {
    fixture_file(root.join(name), kind, text).unwrap()
}
fn reads(name: &str, records: usize, length: usize) -> String {
    let seq = "ACGT".repeat(length.div_ceil(4));
    let seq = &seq[..length];
    (0..records)
        .map(|read| format!("@{name}{read}\n{seq}\n+\n{}\n", "I".repeat(length)))
        .collect()
}

fn inspect(
    layout: LibraryLayout,
    files: &[ManifestArtifact],
    limits: FastqLimits,
    fence: &Fence<'_>,
) -> Result<FastqSummary> {
    FastqInputs::capture(layout, files, limits, fence)?.inspect(fence)
}

#[test]
fn streaming_counts_all_members_and_checks_paired_lane_sizes() -> Result<()> {
    let root = tempfile::tempdir()?;
    let first = "@read0/1\r\nACGT\r\n+\r\nIIII\r\n";
    let second = "@read0/2\nTGCA\n+\nIIII";
    let mut members = gzip_fixture(first)?;
    members.extend(gzip_fixture(first.replace("read0", "read1"))?);
    let files = vec![
        input(
            root.path(),
            "lane0_R1.fq.gz",
            ArtifactKind::FastqR1,
            &members,
        ),
        input(
            root.path(),
            "lane0_R2.fq",
            ArtifactKind::FastqR2,
            second.as_bytes(),
        ),
    ];
    let error = inspect(
        LibraryLayout::Paired,
        &files,
        FastqLimits::default(),
        &rnaa_storage::Fence::never(),
    )
    .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InvalidInput));
    let mut files = files;
    let right = format!("{second}\n{}", second.replace("read0", "read1"));
    fs::write(&files[1].path, &right)?;
    files[1].bytes = right.len() as u64;
    let sources = FastqInputs::fixture(LibraryLayout::Paired, &files)?;
    let summary = sources.inspect(&Fence::never())?;
    assert_eq!(summary.fragments, 2);
    assert_eq!(summary.read_records, 4);
    assert_eq!(
        summary.decoded_bytes,
        (first.len() * 2 + right.len()) as u64
    );
    let normalized = first.replace("\r\n", "\n").len() * 2 + right.len() + 1;
    assert_eq!(summary.normalized_bytes()?, normalized as u64);
    assert_eq!(
        summary.max_mate_record_bytes,
        [first.len() as u64, second.len() as u64 + 1]
    );
    Ok(())
}

#[test]
fn streaming_checks_each_mates_record_allowance_before_copying_a_long_header() -> Result<()> {
    let root = tempfile::tempdir()?;
    let fence = Fence::never();
    let short = reads("read", 512, 100);
    let extended = |bytes| short.replacen("@read0", &format!("@read0 {}", "x".repeat(bytes)), 1);
    let mut files = [
        input(
            root.path(),
            "lane_R1.fq",
            ArtifactKind::FastqR1,
            extended(48 * 1024).as_bytes(),
        ),
        input(
            root.path(),
            "lane_R2.fq",
            ArtifactKind::FastqR2,
            short.as_bytes(),
        ),
    ];
    let sources = FastqInputs::fixture(LibraryLayout::Paired, &files)?;
    let expected = sources.inspect(&fence)?;
    // The new record fits the original group maximum and the second mate's
    // total, but exceeds the scratch allowance for that mate.
    let altered = extended(24 * 1024);
    files[1].bytes = altered.len() as u64;
    fs::write(&files[1].path, altered)?;
    let sources = FastqInputs::fixture(LibraryLayout::Paired, &files)?;
    let budget = DecodeBudget::new(None);
    let mut mate = CheckedFastq::new(
        &sources,
        1,
        StreamingBounds::from_observed(&expected),
        &budget,
        &fence,
    );
    assert!(std::io::BufRead::fill_buf(&mut mate).is_err());
    assert!(mate.outside_envelope());
    Ok(())
}

#[test]
fn decoded_limit_uses_the_whole_group_instead_of_each_compressed_file() -> Result<()> {
    let root = tempfile::tempdir()?;
    let text = reads("read", 4000, 100);
    let files = [
        input(
            root.path(),
            "lane_a.gz",
            ArtifactKind::FastqSingle,
            &gzip_fixture(&text)?,
        ),
        input(
            root.path(),
            "lane_b.gz",
            ArtifactKind::FastqSingle,
            &gzip_fixture(&text)?,
        ),
    ];
    assert!(files.iter().all(|file| file.bytes < 1024 * 1024));
    assert!(text.len() < 1024 * 1024 && text.len() * 2 > 1024 * 1024);
    let error = inspect(
        LibraryLayout::Single,
        &files,
        FastqLimits {
            max_decoded_bytes: Some(1024 * 1024),
            ..Default::default()
        },
        &rnaa_storage::Fence::never(),
    )
    .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    let summary = inspect(
        LibraryLayout::Single,
        &files,
        FastqLimits::default(),
        &rnaa_storage::Fence::never(),
    )?;
    assert_eq!(summary.decoded_bytes, (text.len() * 2) as u64);
    assert_eq!(summary.lanes, 2);
    Ok(())
}

#[test]
fn preflight_refuses_a_line_over_its_limit() -> Result<()> {
    let root = tempfile::tempdir()?;
    let long = input(
        root.path(),
        "long.gz",
        ArtifactKind::FastqSingle,
        &gzip_fixture(reads("read", 1, 5000))?,
    );
    let error = inspect(
        LibraryLayout::Single,
        &[long],
        FastqLimits {
            max_line_bytes: 128,
            ..Default::default()
        },
        &rnaa_storage::Fence::never(),
    )
    .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    Ok(())
}

#[test]
fn changed_fastq_fails_after_capture_even_if_original_bytes_are_restored() -> Result<()> {
    let root = tempfile::tempdir()?;
    let original = reads("read", 1000, 80);
    let replacement = original.replace("ACGT", "TGCA");
    let file = input(
        root.path(),
        "reads.fastq",
        ArtifactKind::FastqSingle,
        original.as_bytes(),
    );
    let fence = Fence::never();
    let sources = FastqInputs::fixture(LibraryLayout::Single, std::slice::from_ref(&file))?;
    fs::write(&file.path, &replacement)?;
    let error = sources.verify_sources(&fence).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    let mode = StreamingBounds::typical(false, 2_000);
    for restore in [false, true] {
        let visible = if restore { &replacement } else { &original };
        fs::write(&file.path, visible)?;
        let budget = DecodeBudget::new(None);
        let mut stream = CheckedFastq::new(&sources, 0, mode, &budget, &fence);
        let mut prefix = [0; 128];
        stream.read_exact(&mut prefix)?;
        assert_eq!(prefix, visible.as_bytes()[..prefix.len()]);
        if restore {
            fs::write(&file.path, &original)?;
        } else {
            fs::OpenOptions::new()
                .append(true)
                .open(&file.path)?
                .write_all(original.as_bytes())?;
        }
        assert!(std::io::copy(&mut stream, &mut std::io::sink()).is_err());
        let error = stream
            .take_input_error()
            .context("missing consumed-byte failure")?;
        assert_eq!(condition(&error), Some(Condition::InputChanged));
    }
    Ok(())
}

#[test]
fn rejects_corrupt_gzip_footer() -> Result<()> {
    let root = tempfile::tempdir()?;
    let mut bytes = gzip_fixture(reads("read", 5000, 40).replace('\n', "\r\n"))?;
    *bytes.last_mut().unwrap() ^= 1;
    let file = input(root.path(), "reads.gz", ArtifactKind::FastqSingle, &bytes);
    let error = inspect(
        LibraryLayout::Single,
        &[file],
        FastqLimits::default(),
        &Fence::never(),
    )
    .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InvalidInput));
    Ok(())
}
