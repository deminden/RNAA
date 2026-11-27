use super::*;
use crate::fastq::{fixture_file, gzip_fixture};
use anyhow::Context;
use kallistors::io::{PackedSeqBatchSource, ReadSource};
use rnaa_storage::{ArtifactKind, LibraryLayout, error::Condition};
use std::{fs, path::Path};
fn text(records: usize, length: usize, header: usize) -> String {
    (0..records)
        .map(|i| {
            format!(
                "@read{i}{}\n{}\n+\n{}\n",
                "x".repeat(header),
                "A".repeat(length),
                "I".repeat(length)
            )
        })
        .collect()
}
fn input(path: &Path, contents: impl AsRef<[u8]>) -> Result<FastqInputs> {
    FastqInputs::fixture(
        LibraryLayout::Single,
        &[fixture_file(
            path.into(),
            ArtifactKind::FastqSingle,
            contents,
        )?],
    )
}
#[test]
fn packed_and_record_paths_refuse_reads_outside_the_admitted_shape() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("reads.fastq");
    let original = text(3, 100, 1000);
    let sources = input(&path, &original)?;
    let summary = sources.inspect(&Fence::never())?;
    let mode = StreamingBounds::from_observed(&summary);
    let fence = Fence::never();
    for (changed, reason) in [
        (text(4, 100, 0), "record count"),
        (text(3, 101, 1000), "sequence length"),
        (text(3, 99, 1000), "minimum sequence length"),
        (text(3, 100, 3000), "line bytes"),
        (
            text(3, 100, 1000).replace("\n+\n", &format!("\n+{}\n", "p".repeat(1000))),
            "record bytes",
        ),
    ] {
        let sources = input(&path, &changed)?;
        let budget = DecodeBudget::new(None);
        let mut checked = CheckedFastq::new(&sources, 0, mode, &budget, &fence);
        let mut packed = kallistors::io::FastqReader::new(&mut checked);
        assert!(packed.next_packed_seq_batch(4096).is_err(), "{reason}");
        assert!(checked.outside_envelope(), "{reason}");
        let budget = DecodeBudget::new(None);
        let mut checked = CheckedFastq::new(&sources, 0, mode, &budget, &fence);
        let mut records = kallistors::io::FastqReader::new(&mut checked);
        assert!(std::iter::from_fn(|| records.next_record()).any(|record| record.is_err()));
        assert!(checked.outside_envelope(), "{reason}");
    }
    fs::write(&path, &original)?;
    let budget = DecodeBudget::new(None);
    let mut checked = CheckedFastq::new(&sources, 0, mode, &budget, &fence);
    let mut reader = kallistors::io::FastqReader::new(&mut checked);
    assert_eq!(reader.next_packed_seq_batch(4096)?.unwrap().len(), 3);
    assert!(reader.next_packed_seq_batch(4096)?.is_none());
    Ok(())
}

#[test]
fn streaming_admission_rejects_a_larger_batch_with_the_same_read_lengths_and_total() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("reads.fastq");
    let batch = crate::fastq::mapper_batch_records(false);
    let short = text(batch as usize - 1, 50, 0);
    let first = text(1, 1200, 0);
    let second = first.replace("@read0", "@read1");
    let original = format!("{first}{short}{second}");
    let changed = format!("{first}{second}{short}");
    let fence = Fence::never();
    let sources = input(&path, &original)?;
    let summary = sources.inspect(&fence)?;
    assert_eq!(summary.max_mate_packed_bytes[0], 1200 + (batch - 1) * 50);
    assert_eq!(original.len(), changed.len());
    let sources = input(&path, &changed)?;

    let budget = DecodeBudget::new(None);
    let mut checked = CheckedFastq::new(
        &sources,
        0,
        StreamingBounds::from_observed(&summary),
        &budget,
        &fence,
    )
    .with_shape_admission(batch, None);
    let mut packed = kallistors::io::FastqReader::new(&mut checked);
    assert!(packed.next_packed_seq_batch(batch as usize).is_err());
    assert!(checked.outside_envelope());
    Ok(())
}

#[test]
fn total_decoded_growth_and_concatenated_gzip_members_are_bounded() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("reads.fastq");
    let original = text(2, 100, 0);
    let mode = StreamingBounds::unlimited(false);
    let fence = Fence::never();
    let mut compressed = gzip_fixture(&original)?;
    let first = compressed.clone();
    let sources = input(&path, &compressed)?;
    let budget = DecodeBudget::new(Some(original.len() as u64));
    let mut checked = CheckedFastq::new(&sources, 0, mode, &budget, &fence);
    let mut reader = kallistors::io::FastqReader::new(&mut checked);
    assert_eq!(reader.next_packed_seq_batch(4096)?.unwrap().len(), 2);
    assert!(reader.next_packed_seq_batch(4096)?.is_none());
    compressed.extend(first);
    let sources = input(&path, &compressed)?;
    let budget = DecodeBudget::new(Some(original.len() as u64));
    let mut checked = CheckedFastq::new(&sources, 0, mode, &budget, &fence);
    let mut reader = kallistors::io::FastqReader::new(&mut checked);
    assert!(reader.next_packed_seq_batch(4096).is_err());
    let error = checked
        .take_input_error()
        .context("missing excess gzip error")?;
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    Ok(())
}

#[test]
fn validation_and_quant_agree_with_a_record_parser_on_generated_inputs() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("reads.fastq");
    for seed in 0..32 {
        let records = 1 + seed % 7;
        let length = 1 + (seed * 13) % 127;
        let plain = text(records, length, seed * 9);
        for (name, input) in [
            ("plain", plain.clone()),
            ("crlf", plain.replace('\n', "\r\n")),
            ("no final newline", plain.trim_end_matches('\n').to_owned()),
            ("bad header", plain.replacen('@', "!", 1)),
            ("bad separator", plain.replacen('+', "-", 1)),
            ("bad quality", plain.replacen('I', " ", 1)),
            ("wrong quality length", plain.replacen('I', "", 1)),
        ] {
            let lines = input.lines().collect::<Vec<_>>();
            let (chunks, remainder) = lines.as_chunks::<4>();
            let valid = remainder.is_empty()
                && chunks.iter().all(|[header, sequence, separator, quality]| {
                    header.starts_with('@')
                        && separator.starts_with('+')
                        && !sequence.is_empty()
                        && sequence.is_ascii()
                        && quality.bytes().all(|byte| byte.is_ascii_graphic())
                        && sequence.len() == quality.len()
                });
            let sources = self::input(&path, &input)?;
            let fence = Fence::never();
            let file = crate::fastq::fixture_file(path.clone(), ArtifactKind::FastqSingle, &input)?;
            let validated = crate::fastq::validate_fastqs(LibraryLayout::Single, &[file], &fence);
            assert_eq!(validated.is_ok(), valid, "{seed}: {name}");
            let budget = DecodeBudget::new(None);
            let mode = StreamingBounds::typical(false, 8);
            let mut checked = CheckedFastq::new(&sources, 0, mode, &budget, &fence)
                .with_shape_admission(crate::fastq::mapper_batch_records(false), None);
            let mut reader = kallistors::io::FastqReader::new(&mut checked);
            if valid {
                let mut consumed = 0;
                while let Some(batch) = reader.next_packed_seq_batch(1 + seed % 5)? {
                    consumed += batch.len();
                }
                assert_eq!(consumed, records, "{seed}: {name}");
                let ((), observed) = checked
                    .finish_engine(None, Ok(()))?
                    .context("fixture should fit its admitted shape")?;
                assert_eq!(observed.fragments, records as u64);
                assert_eq!(observed.decoded_bytes, input.len() as u64);
                let normalized = lines.iter().map(|line| line.len() + 1).sum::<usize>();
                assert_eq!(observed.r1_normalized_bytes, normalized as u64);
            } else {
                assert!(reader.next_packed_seq_batch(8).is_err(), "{seed}: {name}");
                let error = checked
                    .take_input_error()
                    .context("missing malformed input error")?;
                assert_eq!(
                    condition(&error),
                    Some(Condition::InvalidInput),
                    "{seed}: {name}"
                );
            }
        }
    }
    Ok(())
}

#[test]
fn mapping_input_stops_after_cancellation_with_buffered_reads() -> Result<()> {
    use std::{
        sync::atomic::{AtomicBool, Ordering::Relaxed},
        time::Duration,
    };
    let root = tempfile::tempdir()?;
    let path = root.path().join("reads.fastq");
    let sources = input(&path, text(20, 100, 0))?;
    let mode = StreamingBounds::typical(false, 20);
    let cancelled = AtomicBool::new(false);
    let probe = || {
        if cancelled.load(Relaxed) {
            return Err(Condition::Cancelled.into());
        }
        Ok(())
    };
    let fence = Fence::with_interval(&probe, Duration::ZERO);
    let budget = DecodeBudget::new(None);
    let mut checked = CheckedFastq::new(&sources, 0, mode, &budget, &fence);
    let mut reader = kallistors::io::FastqReader::new(&mut checked);
    assert_eq!(
        reader
            .next_packed_seq_batch(1)?
            .context("first batch")?
            .len(),
        1
    );
    cancelled.store(true, Relaxed);
    assert!(reader.next_packed_seq_batch(1).is_err());
    let error = checked
        .take_input_error()
        .context("mapping input ignored cancellation")?;
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    Ok(())
}
