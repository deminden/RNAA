use super::*;
use crate::fastq::{fixture_file, fixture_mates, gzip_fixture};
use rnaa_storage::error::condition;
use rnaa_storage::{ArtifactKind, LibraryLayout};
use std::fs;
use std::sync::{
    Mutex,
    atomic::{AtomicU64, Ordering},
};

#[test]
fn compact_replay_counts_original_normalized_bytes_and_keeps_unsampled_records() -> Result<()> {
    let root = tempfile::tempdir()?;
    let first = "@first\nACGT\n+\nIIII\n";
    let last = "@last\nGTAC\n+\nIIII\n";
    let expanded = format!(
        "@second {}\r\nCGTA\r\n+note\r\nIIII\r\n",
        "H".repeat(70 * 1024)
    );
    let original = format!("{first}{expanded}{last}");
    let whole_prefix = first.len() + expanded.len() - 4;
    let (layout, files) = fixture_mates(root.path(), "fastq", &[&original])?;
    let fence = Fence::never();
    let sources = FastqInputs::fixture(layout, &files)?;
    let bounds = StreamingBounds {
        max_mate_record_bytes: [128 * 1024; 2],
        ..StreamingBounds::typical(false, 3)
    };
    let compact = "@\nCGTA\n+\nIIII\n";
    let expected = format!("{first}{compact}{last}");
    for (limit, sampled) in [
        (whole_prefix - 1, first),
        (whole_prefix, &expected[..first.len() + compact.len()]),
    ] {
        let budget = DecodeBudget::new(None);
        let mut reader =
            CheckedFastq::new(&sources, 0, bounds, &budget, &fence).elide_metadata(true);
        let mut replay = reader.replay_prefix(limit as u64)?;
        assert_eq!(replay, sampled.as_bytes());
        reader.read_to_end(&mut replay)?;
        assert_eq!(replay, expected.as_bytes());
        let (summary, _) = reader.finish_mate()?;
        assert_eq!(summary.fragments, 3);
        assert_eq!(
            summary.r1_normalized_bytes,
            (whole_prefix + last.len()) as u64
        );
    }
    Ok(())
}

#[test]
fn packed_growth_tracks_each_batch_and_includes_the_temporary_newline() -> Result<()> {
    let mut summary = FastqSummary::default();
    let mut batch = PackedBatch::default();
    for (size, growth) in [
        (599, 0),
        (1, 600),
        (599, 600),
        (601, 2402),
        (10, 2402),
        (200, 2402),
    ] {
        summary.note_packed(0, size, 2, &mut batch)?;
        assert_eq!(summary.mate_packed_growth_bytes, [Some(growth), None]);
        summary.fragments += 1;
    }
    assert_eq!(summary.max_mate_packed_bytes[0], 1200);
    Ok(())
}

#[test]
fn only_an_idle_mate_can_lose_unused_allowance_before_its_next_refill() -> Result<()> {
    let root = tempfile::tempdir()?;
    let first = format!(
        "@r1/1 {}\nACGT\n+\nIIII\n@r2/1 {}\nACGT\n+\nIIII\n",
        "H".repeat(144 * 1024),
        "H".repeat(192 * 1024),
    );
    let (layout, files) = fixture_mates(root.path(), "fastq", &[&first, "@r1/2\nACGT\n+\nIIII\n"])?;
    let fence = Fence::never();
    let sources = FastqInputs::fixture(layout, &files)?;
    let bounds = StreamingBounds {
        min_mate_sequence_bytes: [1; 2],
        max_mate_record_bytes: [256 * 1024, 7],
        ..StreamingBounds::typical(true, 2)
    };
    for peer_active in [false, true] {
        let admit = |mate,
                     seen: &FastqSummary,
                     _,
                     other: Option<&MateObservation>,
                     reclaim,
                     current: &mut StreamingBounds| {
            if mate == 1 {
                let peer = other.context("first mate has already forwarded a record")?;
                assert_eq!(peer.summary.fragments, 1);
                assert_eq!(reclaim, !peer_active);
                let first_limit = if reclaim {
                    peer.summary.max_record_bytes
                } else {
                    bounds.max_mate_record_bytes[0]
                };
                *current = StreamingBounds {
                    max_mate_record_bytes: [first_limit, 4096],
                    ..bounds
                };
                return Ok(true);
            }
            assert_eq!(seen.fragments, 1);
            assert!(seen.max_record_bytes > 0);
            Ok(false)
        };
        let budget = DecodeBudget::new(None).with_paired_shape(bounds);
        let stream = |mate| {
            CheckedFastq::new(&sources, mate, bounds, &budget, &fence)
                .with_shape_admission(super::super::mapper_batch_records(true), Some(&admit))
        };
        let mut first = stream(0);
        let bytes = first.fill_buf()?.len();
        assert!(bytes > 144 * 1024);
        let paired = budget.paired.as_ref().unwrap();
        let record_bound = || {
            paired.shape.lock().unwrap().observed[0]
                .as_ref()
                .unwrap()
                .summary
                .max_record_bytes
        };
        first.consume(bytes - 1);
        assert_eq!(record_bound(), bytes as u64);
        first.consume(1);
        assert_eq!(record_bound(), 0);
        assert_eq!(first.progress.observed.max_record_bytes, bytes as u64);
        let peer = peer_active.then(|| paired.begin_refill(0).1);
        let mut second = stream(1);
        assert!(!second.fill_buf()?.is_empty());
        drop(peer);
        assert_eq!(first.fill_buf().is_err(), !peer_active);
        assert_eq!(first.outside_envelope(), !peer_active);
    }
    Ok(())
}

#[test]
fn paired_growth_retries_after_a_refill_and_accounts_for_a_paused_peer() -> Result<()> {
    use std::{sync::mpsc, thread, time::Duration};

    let bounds = StreamingBounds::typical(true, 1);
    let expanded = StreamingBounds {
        max_fragments: 2,
        ..bounds
    };
    let released = StreamingBounds {
        max_mate_record_bytes: [1024; 2],
        ..bounds
    };
    let seen = FastqSummary {
        max_record_bytes: 8192,
        ..Default::default()
    };
    for (peer_grows, fits) in [(false, true), (true, true), (true, false)] {
        let budget = DecodeBudget::new(None).with_paired_shape(bounds);
        let paired = budget.paired.as_ref().unwrap();
        let (_, _first) = paired.begin_refill(0);
        let (_, mut peer) = paired.begin_refill(1);
        let (waiting, notified) = mpsc::channel();
        let seen = &seen;
        thread::scope(|scope| -> Result<()> {
            let first = scope.spawn(move || {
                paired.resize(0, seen, |observation, reclaim, bounds| {
                    if reclaim {
                        assert!(observation.is_some());
                        *bounds = expanded;
                        Ok(true)
                    } else {
                        waiting.send(())?;
                        Ok(false)
                    }
                })
            });
            notified.recv_timeout(Duration::from_secs(5))?;
            if peer_grows {
                let resized = paired.resize(1, seen, |observation, reclaim, bounds| {
                    assert!(reclaim);
                    assert_eq!(observation.unwrap().summary.max_record_bytes, 8192);
                    *bounds = if fits { expanded } else { released };
                    Ok(fits)
                })?;
                assert!(resized == fits.then_some(expanded));
            }
            if fits {
                peer.observed = Some(MateObservation {
                    summary: FastqSummary::default(),
                    finished: false,
                });
            }
            drop(peer);
            assert!(first.join().unwrap()? == fits.then_some(expanded));
            assert!(paired.begin_refill(1).0 == if fits { expanded } else { released });
            Ok(())
        })?;
    }
    Ok(())
}

#[test]
fn quantification_streams_long_identifiers_and_descriptions() -> Result<()> {
    let root = tempfile::tempdir()?;
    let name = "long".repeat(18 * 1024);
    let left = format!(
        "@{name}/1 {}🧬\r\nA\r\n+{}\r\nI",
        "x".repeat(8182),
        "p".repeat(96 * 1024)
    );
    let right = format!("@{name}/2\nT\n+\nI\n");
    let (layout, files) = fixture_mates(root.path(), "fastq", &[left.as_str(), &right])?;
    let sources = FastqInputs::fixture(layout, &files)?;
    let fence = Fence::never();
    let budget = DecodeBudget::new(None);
    let read = |elide, bounds| -> Result<_> {
        let mut first =
            CheckedFastq::new(&sources, 0, bounds, &budget, &fence).elide_metadata(elide);
        let mut second =
            CheckedFastq::new(&sources, 1, bounds, &budget, &fence).elide_metadata(elide);
        let mut bytes = Vec::new();
        first.read_to_end(&mut bytes)?;
        io::copy(&mut second, &mut io::sink())?;
        Ok((first.finish(Some(second))?, bytes))
    };
    let (expected, _) = read(false, StreamingBounds::unlimited(true))?;
    let (actual, bytes) = read(
        true,
        StreamingBounds {
            max_mate_record_bytes: [32; 2],
            ..StreamingBounds::unlimited(true)
        },
    )?;
    assert_eq!(bytes, b"@\nA\n+\nI\n");
    assert_eq!(actual, expected);
    Ok(())
}

#[test]
fn oversized_metadata_has_bounded_scratch_before_and_after_handoff() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("reads.fastq");
    let read = format!(
        "@{}\nA\n+{}\nI\n",
        "H".repeat(BUFFER_BYTES),
        "P".repeat(BUFFER_BYTES)
    );
    let files = [fixture_file(path, ArtifactKind::FastqSingle, &read)?];
    let fence = Fence::never();
    let sources = FastqInputs::fixture(LibraryLayout::Single, &files)?;
    let bounds = StreamingBounds {
        max_mate_record_bytes: [4096; 2],
        ..StreamingBounds::typical(false, 1)
    };
    let deny = |mate,
                shape: &FastqSummary,
                packed_bytes,
                _: Option<&MateObservation>,
                _,
                _: &mut StreamingBounds| {
        assert_eq!(mate, 0);
        assert_eq!(shape.fragments, 0);
        assert_eq!(packed_bytes, 0);
        assert!(shape.max_record_bytes > bounds.max_mate_record_bytes[0]);
        Ok(false)
    };
    let budget = DecodeBudget::new(None);
    let mut mate = CheckedFastq::new(&sources, 0, bounds, &budget, &fence)
        .with_shape_admission(4096, Some(&deny));
    assert!(mate.fill_buf().is_err());
    assert!(mate.outside_envelope());
    assert_eq!(mate.record.lines[0].capacity(), 0);
    let admit = |_, _, _, _, _: Option<&FastqSummary>| Ok(());
    let budget = DecodeBudget::new(None).with_admission(&admit);
    let mut mate = CheckedFastq::new(
        &sources,
        0,
        StreamingBounds::typical(false, 1),
        &budget,
        &fence,
    );
    assert_eq!(mate.fill_buf()?, read.as_bytes());
    assert!(mate.record.lines[0].capacity() <= RETAINED_METADATA_BYTES);
    assert!(mate.record.lines[2].capacity() <= RETAINED_METADATA_BYTES);
    mate.consume(read.len() - 1);
    assert_eq!(budget.scratch[0].load(Ordering::Relaxed), read.len() as u64);
    mate.consume(1);
    assert_eq!(budget.scratch[0].load(Ordering::Relaxed), 0);
    assert!(mate.fill_buf()?.is_empty());
    assert!(mate.output.capacity() <= 2 * BUFFER_BYTES);
    assert_eq!(mate.finish(None)?.fragments, 1);
    Ok(())
}

#[test]
fn streaming_bounds_stop_records_before_handoff() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("reads.fastq");
    let reads = b"@first\nA\n+\nI\n@outside_budget\nT\n+\nI\n";
    let files = [fixture_file(path, ArtifactKind::FastqSingle, reads)?];
    let fence = Fence::never();
    let sources = FastqInputs::fixture(LibraryLayout::Single, &files)?;
    let first = b"@first\nA\n+\nI\n";
    for (bounds, expected_condition) in [
        (StreamingBounds::typical(false, 1), None),
        (
            StreamingBounds {
                decoded_bytes: [Some(first.len() as u64); 2],
                ..StreamingBounds::typical(false, 2)
            },
            Some(Condition::ResourceRefused),
        ),
    ] {
        let budget = DecodeBudget::new(None);
        let mut mate = CheckedFastq::new(&sources, 0, bounds, &budget, &fence);
        let mut forwarded = Vec::new();
        assert!(mate.read_to_end(&mut forwarded).is_err());
        assert!(first.starts_with(&forwarded));
        assert_eq!(mate.outside_envelope(), expected_condition.is_none());
        assert_eq!(
            mate.take_input_error().as_ref().and_then(condition),
            expected_condition
        );
    }
    Ok(())
}

#[test]
fn packed_sequence_admission_tracks_batches_across_lanes() -> Result<()> {
    let root = tempfile::tempdir()?;
    let files = [
        ("a.fastq", "@one\nAAA\n+\nIII\n"),
        (
            "b.fastq",
            "@two\r\nTT\r\n+\r\nII\r\n@three\nCCCC\n+\nIIII\n@four\nGG\n+\nII",
        ),
    ]
    .map(|(name, text)| fixture_file(root.path().join(name), ArtifactKind::FastqSingle, text));
    let [first, second] = files;
    let fence = Fence::never();
    let sources = FastqInputs::fixture(LibraryLayout::Single, &[first?, second?])?;
    let bounds = StreamingBounds {
        max_mate_packed_bytes: [5; 2],
        ..StreamingBounds::typical(false, 4)
    };
    let calls = AtomicU64::new(0);
    let grow = |mate,
                seen: &FastqSummary,
                bytes,
                _: Option<&MateObservation>,
                _,
                current: &mut StreamingBounds| {
        assert_eq!(mate, 0);
        assert_eq!((seen.fragments, bytes), (4, 6));
        calls.fetch_add(1, Ordering::Relaxed);
        *current = StreamingBounds {
            max_mate_packed_bytes: [bytes; 2],
            ..bounds
        };
        Ok(true)
    };
    let budget = DecodeBudget::new(None);
    let mut reader = CheckedFastq::new(&sources, 0, bounds, &budget, &fence)
        .with_shape_admission(2, Some(&grow));
    let mut forwarded = String::new();
    reader.read_to_string(&mut forwarded)?;
    assert_eq!(
        forwarded,
        "@one\nAAA\n+\nIII\n@two\nTT\n+\nII\n@three\nCCCC\n+\nIIII\n@four\nGG\n+\nII\n"
    );
    assert_eq!(reader.finish(None)?.fragments, 4);
    assert_eq!(calls.load(Ordering::Relaxed), 1);
    Ok(())
}

#[test]
fn streaming_limits_wire_bytes_and_admits_normalized_records_across_both_mates() -> Result<()> {
    let root = tempfile::tempdir()?;
    let fence = Fence::never();
    let mut files = Vec::new();
    for (mate, kind) in [(1, ArtifactKind::FastqR1), (2, ArtifactKind::FastqR2)] {
        let path = root.path().join(format!("reads_R{mate}.fastq"));
        let record = format!("@read/{mate}\n{}\n+\n{}", "A".repeat(100), "I".repeat(100));
        let record = if mate == 1 {
            format!("{record}\n").replace('\n', "\r\n")
        } else {
            record
        };
        files.push(fixture_file(path, kind, &record)?);
    }
    let wire_bytes = files[0].bytes + files[1].bytes;
    let first_normalized = files[0].bytes - 4;
    let second_normalized = files[1].bytes + 1;
    for accepted in [true, false] {
        let limits = FastqLimits {
            max_decoded_bytes: Some(wire_bytes - u64::from(!accepted)),
            ..Default::default()
        };
        let sources = FastqInputs::capture(LibraryLayout::Paired, &files, limits, &fence)?;
        let observations = Mutex::new(Vec::new());
        let admit = |mate, normalized, wire, _scratch, progress: Option<&FastqSummary>| {
            if let Some(progress) = progress {
                observations
                    .lock()
                    .unwrap()
                    .push((mate, normalized, wire, progress.fragments));
            }
            Ok(())
        };
        let budget = DecodeBudget::new(limits.max_decoded_bytes).with_admission(&admit);
        let mode = StreamingBounds::typical(true, 1);
        let mut first = CheckedFastq::new(&sources, 0, mode, &budget, &fence);
        let mut second = CheckedFastq::new(&sources, 1, mode, &budget, &fence);
        assert_eq!(io::copy(&mut first, &mut io::sink())?, first_normalized);
        let mut expected = vec![(0, first_normalized, files[0].bytes, 1)];
        let result = io::copy(&mut second, &mut io::sink());
        if accepted {
            assert_eq!(result?, second_normalized);
            assert_eq!(first.finish(Some(second))?.decoded_bytes, wire_bytes);
            expected.push((1, first_normalized + second_normalized, files[1].bytes, 1));
        } else {
            assert!(result.is_err());
            let error = second.take_input_error().context("missing stream error")?;
            assert_eq!(condition(&error), Some(Condition::ResourceRefused));
            assert!(!second.outside_envelope());
        }
        assert_eq!(*observations.lock().unwrap(), expected);
    }
    Ok(())
}

#[test]
fn streams_mixed_paired_lanes_and_rechecks_ordered_ids() -> Result<()> {
    let root = tempfile::tempdir()?;
    let fence = Fence::never();
    let mut files = Vec::new();
    let record = |id, mate| format!("@lane{id}/{mate}\r\nACGT\r\n+\r\nIIII");
    for lane in [1, 2] {
        for (mate, kind) in [(1, ArtifactKind::FastqR1), (2, ArtifactKind::FastqR2)] {
            let suffix = if lane == 1 { "fastq.gz" } else { "fastq" };
            let path = root.path().join(format!("L{lane}_R{mate}.{suffix}"));
            let bytes = if lane == 1 {
                gzip_fixture(record(1, mate))?
            } else {
                [record(2, mate), record(3, mate)].join("\r\n").into_bytes()
            };
            files.push(fixture_file(path, kind, bytes)?);
        }
    }
    let sources = FastqInputs::fixture(LibraryLayout::Paired, &files)?;
    let mode = StreamingBounds::typical(true, 3);
    let mode = StreamingBounds {
        min_mate_sequence_bytes: [1; 2],
        ..mode
    };
    let budget = DecodeBudget::new(None);
    let mut first = CheckedFastq::new(&sources, 0, mode, &budget, &fence);
    let mut second = CheckedFastq::new(&sources, 1, mode, &budget, &fence);
    let mut a = String::new();
    let mut b = String::new();
    first.read_to_string(&mut a)?;
    second.read_to_string(&mut b)?;
    for (mate, reads) in [(1, a), (2, b)] {
        let expected: String = (1..=3)
            .map(|id| format!("@lane{id}/{mate}\nACGT\n+\nIIII\n"))
            .collect();
        assert_eq!(reads, expected);
    }
    first.finish(Some(second))?;

    // Keep the same shape and change an ID, then restore the ID order
    // while moving one record to a different lane. Both must fail pairing.
    for (first_ids, second_ids) in [(vec![1], vec![9, 3]), (vec![1, 2], vec![3])] {
        let lane = |ids: Vec<i32>| {
            ids.into_iter()
                .map(|id| record(id, 2))
                .collect::<Vec<_>>()
                .join("\r\n")
        };
        fs::write(&files[1].path, gzip_fixture(lane(first_ids))?)?;
        fs::write(&files[3].path, lane(second_ids))?;
        let sources = FastqInputs::fixture(LibraryLayout::Paired, &files)?;
        let mut first = CheckedFastq::new(&sources, 0, mode, &budget, &fence);
        let mut second = CheckedFastq::new(&sources, 1, mode, &budget, &fence);
        io::copy(&mut first, &mut io::sink())?;
        io::copy(&mut second, &mut io::sink())?;
        let error = first.finish(Some(second)).unwrap_err();
        assert_eq!(condition(&error), Some(Condition::InvalidInput));
    }
    Ok(())
}
