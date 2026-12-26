use super::*;
use crate::fastq::{fixture_file, fixture_mates};
use rnaa_storage::{ArtifactKind, Fence, LibraryLayout};
use std::fs;

#[test]
fn a_tight_pool_leaves_room_for_packed_read_growth() -> Result<()> {
    let root = tempfile::tempdir()?;
    let records = format!("@read\n{}\n+\n{}\n", "ACGT".repeat(25), "I".repeat(100)).repeat(24_000);
    let (layout, files) = fixture_mates(root.path(), "fastq", &[&records; 2])?;
    let inputs = FastqInputs::fixture(layout, &files)?;
    let index = QuantIndexPlan::default();
    let batch = mapper_batch_records(true);
    let (usual, ceiling) = input_bounds(&inputs, batch);
    let widened = allow_packed_growth(usual, ceiling, batch);
    let cache_bytes = u64::try_from(64 * MIB)?;
    let estimate = QuantResources::streaming_estimate(&index, &inputs, 2, cache_bytes, usual)?;
    let limits = PoolLimits {
        cpu_threads: 2,
        memory_bytes: estimate.index_resident_bytes + estimate.run_memory_bytes,
        disk_headroom_bytes: 0,
    };
    let configured = MatchCacheSize::from_bytes(512 * MIB as u64)?.allocation(2)?;
    let (_, _, admitted) = QuantResources::for_stream(&index, &inputs, configured, limits, None)?;
    assert!(admitted.total_bytes() < cache_bytes as usize);
    assert!(
        QuantResources::streaming_estimate(
            &index,
            &inputs,
            2,
            admitted.total_bytes() as u64,
            widened
        )?
        .resident_fits(limits.memory_bytes)
    );

    let explicit = MatchCacheSize::from_bytes(cache_bytes)?.allocation(2)?;
    let (_, _, single_slot) = QuantResources::for_stream(&index, &inputs, explicit, limits, None)?;
    assert_eq!(single_slot, admitted);
    let parallel = PoolLimits {
        cpu_threads: 4,
        ..limits
    };
    let (_, _, retained) = QuantResources::for_stream(&index, &inputs, explicit, parallel, None)?;
    assert_eq!(retained, explicit);
    let roomy = PoolLimits {
        memory_bytes: u64::MAX,
        ..limits
    };
    let (_, _, retained) = QuantResources::for_stream(&index, &inputs, explicit, roomy, None)?;
    assert_eq!(retained, explicit);
    let (_, _, live) =
        QuantResources::for_stream(&index, &inputs, explicit, roomy, Some(limits.memory_bytes))?;
    assert_eq!(live, single_slot);
    let roomy = PoolLimits {
        cpu_threads: parallel.cpu_threads,
        ..roomy
    };
    let (_, _, live) =
        QuantResources::for_stream(&index, &inputs, explicit, roomy, Some(limits.memory_bytes))?;
    assert_eq!(live, single_slot);
    let (_, _, waiting) = QuantResources::for_stream(&index, &inputs, explicit, roomy, Some(1))?;
    assert_eq!(waiting, explicit);
    Ok(())
}

#[test]
fn packed_reads_charge_buffer_growth_only_above_the_initial_capacity() -> Result<()> {
    let mut shape = StreamingBounds {
        max_fragments: 6000,
        max_mate_sequence_bytes: [299; 2],
        max_mate_packed_bytes: [6000 * 299; 2],
        ..StreamingBounds::typical(true, 1)
    };
    let check = |shape: &StreamingBounds, capacity: u128, old_arena: u128| -> Result<()> {
        assert_eq!(
            packed_memory(true, *shape, 1, [u64::MAX; 2])?,
            2 * (capacity + 6000 * 32) + old_arena
        );
        Ok(())
    };
    check(&shape, 6000 * 300, 0)?;
    shape.max_mate_sequence_bytes = [300; 2];
    shape.max_mate_packed_bytes = [6000 * 300 - 1; 2];
    check(&shape, 6000 * 300, 0)?;
    shape.max_mate_packed_bytes = [6000 * 300; 2];
    check(&shape, 6000 * 600, 6000 * 300)?;
    shape.max_mate_sequence_bytes = [600; 2];
    shape.max_mate_packed_bytes = [6000 * 600 - 1; 2];
    check(&shape, 6000 * 600, 6000 * 300)?;
    shape.max_mate_packed_bytes = [6000 * 600; 2];
    check(&shape, 6000 * 1200, 6000 * 600)?;
    shape.max_mate_sequence_bytes = [900; 2];
    shape.max_mate_packed_bytes = [6000 * 900; 2];
    check(&shape, 6000 * 1200, 6000 * 600)?;

    // A sequence larger than the initial arena may skip a doubling.
    shape.max_mate_sequence_bytes = [6000 * 300; 2];
    check(&shape, 2 * (6000 * 900 + 1), 6000 * 900 + 1)?;
    Ok(())
}

#[test]
fn packed_memory_for_one_batch_is_independent_of_parallel_worker_count() -> Result<()> {
    for paired in [false, true] {
        let batch = mapper_batch_records(paired);
        let shape = StreamingBounds {
            max_fragments: batch,
            min_mate_sequence_bytes: [100; 2],
            max_mate_sequence_bytes: [100; 2],
            max_mate_packed_bytes: [batch * 100; 2],
            ..StreamingBounds::typical(true, 1)
        };
        let packed = |shape: &StreamingBounds, threads| {
            packed_memory(paired, *shape, threads, [u64::MAX; 2])
        };
        let one_batch = packed(&shape, 2)?;
        assert_eq!(packed(&shape, 8)?, one_batch);
        assert!(one_batch >= packed(&shape, 1)?);
        let five_batches = StreamingBounds {
            max_fragments: 5 * batch,
            ..shape
        };
        assert!(packed(&five_batches, 8)? > one_batch);
    }
    Ok(())
}

#[test]
fn decoded_volume_bounds_the_number_of_enlarged_packed_arenas_per_mate() -> Result<()> {
    let batch = mapper_batch_records(true);
    let initial = batch * PACKED_SEQUENCE_PREALLOCATION;
    let shape = StreamingBounds {
        max_fragments: 4 * batch,
        min_mate_sequence_bytes: [100; 2],
        max_mate_sequence_bytes: [700; 2],
        max_mate_packed_bytes: [initial; 2],
        ..StreamingBounds::typical(true, 1)
    };
    let all_enlarged = packed_memory(true, shape, 2, [u64::MAX; 2])?;
    let bounded = packed_memory(true, shape, 2, [3 * initial, 5 * initial])?;
    assert_eq!(all_enlarged - bounded, u128::from(5 * initial));
    assert_eq!(
        packed_memory(true, shape, 1, [3 * initial, 5 * initial])?,
        packed_memory(true, shape, 1, [u64::MAX; 2])?
    );
    let observed = StreamingBounds {
        max_mate_packed_growth_bytes: [Some(initial), Some(0)],
        ..shape
    };
    assert_eq!(
        all_enlarged - packed_memory(true, observed, 2, [u64::MAX; 2])?,
        u128::from(7 * initial)
    );
    Ok(())
}

#[test]
fn parallel_packed_memory_covers_eof_and_large_arena_reallocation() -> Result<()> {
    let batch = mapper_batch_records(true);
    let initial = batch * PACKED_SEQUENCE_PREALLOCATION;
    let metadata = batch * 32;
    let shape = StreamingBounds {
        max_fragments: batch,
        min_mate_sequence_bytes: [100, 100],
        max_mate_sequence_bytes: [100, 1000],
        max_mate_packed_bytes: [100 * batch, 1000 * batch],
        max_mate_packed_growth_bytes: [Some(0), Some(3 * initial)],
        ..StreamingBounds::typical(true, 1)
    };
    // One nonempty batch per mate. R1's EOF probe is larger than its
    // reallocations. R2 can briefly retain half its final sequence capacity.
    let expected = 8 * initial + 3 * metadata;
    for threads in [2, 8] {
        assert_eq!(
            packed_memory(true, shape, threads, [u64::MAX; 2])?,
            u128::from(expected)
        );
    }
    // Serial loading holds a batch per mate and at most one old arena.
    assert_eq!(
        packed_memory(true, shape, 1, [u64::MAX; 2])?,
        u128::from(7 * initial + 2 * metadata)
    );
    Ok(())
}

#[test]
fn decoded_request_accounts_for_short_read_jobs_tls_and_sequential_loading() -> Result<()> {
    let root = tempfile::tempdir()?;
    let seq = "ACGT".repeat(150);
    let fasta = root.path().join("transcripts.fa");
    fs::write(&fasta, format!(">base\n{seq}\n>other\n{seq}\n"))?;
    let path = root.path().join("reference.index");
    crate::quant::build_fixture_index(&path, &[fasta], 21)?;
    let index = QuantIndexPlan::inspect(&path, false, &Fence::never())?;
    assert_eq!(index.max_ec_cardinality, 2);
    assert!(!index.has_shade_names);
    let mut files = Vec::new();
    let mut decoded = [0; 2];
    for (mate, kind, length) in [
        (1, ArtifactKind::FastqR1, 80),
        (2, ArtifactKind::FastqR2, 4000),
    ] {
        let raw = root.path().join(format!("reads_R{mate}.fastq"));
        let record = format!(
            "@read/{mate}\n{}\n+\n{}\n",
            "ACGT".repeat(length / 4),
            "I".repeat(length)
        );
        let records = record.repeat(100);
        decoded[mate - 1] = records.len() as u64;
        files.push(fixture_file(raw, kind, records)?);
    }
    let sources = FastqInputs::fixture(LibraryLayout::Paired, &files)?;
    let limits = PoolLimits {
        cpu_threads: 8,
        memory_bytes: u64::MAX,
        disk_headroom_bytes: 0,
    };
    let configured = MatchCacheSize::from_bytes(64 * 1024 * 1024)?.allocation(4)?;
    let (_, bounds, chosen) =
        QuantResources::for_stream(&index, &sources, configured, limits, None)?;
    assert_eq!(chosen, configured);
    assert_eq!(bounds.decoded_bytes, decoded.map(Some));
    assert_eq!(bounds.max_fragments, decoded[0] / 7);
    let summary = sources.inspect(&Fence::never())?;
    assert_eq!(summary.min_sequence_bytes, 80);
    let bounds = StreamingBounds::from_observed(&summary);
    let serial = QuantResources::streaming_estimate(&index, &sources, 1, 1024 * 1024, bounds)?;
    let parallel = QuantResources::streaming_estimate(&index, &sources, 4, 1024 * 1024, bounds)?;
    assert_eq!(serial.ec_classes_upper, 1); // The one shared annotation covers both targets.
    assert_eq!(serial.ec_members_upper, 2);
    assert_eq!(parallel.runtime_cache_bytes, 4 * 8 * 1024 * 1024);
    let preferred = QuantResources::streaming_estimate(
        &index,
        &sources,
        4,
        configured.total_bytes() as u64,
        bounds,
    )?;
    let capacity = preferred.index_resident_bytes + preferred.run_memory_bytes - 8 * 1024 * 1024;
    let fitted = preferred.fit_cache(configured, capacity)?;
    assert_eq!(fitted.total_bytes(), 32 * 1024 * 1024);
    assert_eq!(
        preferred.fit_cache(
            configured,
            preferred.index_resident_bytes + preferred.run_memory_bytes
        )?,
        configured
    );
    assert!(parallel.run_memory_bytes > serial.run_memory_bytes);
    assert_eq!(
        serial.index_loading_bytes,
        index.load_memory_bytes(1)? + sources.witness_json_bytes() * 8
    );
    assert_eq!(
        serial.index_loading_reservation_bytes + serial.run_memory_bytes,
        serial
            .index_loading_bytes
            .max(serial.index_resident_bytes + serial.run_memory_bytes)
    );
    assert!(serial.index_loading_reservation_bytes >= serial.index_resident_bytes);
    assert!(serial.output_bytes > index.transcript_name_bytes);
    Ok(())
}

#[test]
fn shade_name_detection_survives_buffer_boundaries_and_uses_union_bounds() -> Result<()> {
    let root = tempfile::tempdir()?;
    let fasta = root.path().join("shade.fa");
    let name = format!("{}_shade_1", "b".repeat(65534));
    fs::write(
        &fasta,
        format!(
            ">base\n{}\n>{name}\n{}\n",
            "ACGT".repeat(150),
            "TGCA".repeat(150)
        ),
    )?;
    let index = root.path().join("shade.index");
    crate::quant::build_fixture_index(&index, &[fasta], 21)?;
    let layout = QuantIndexPlan::inspect(&index, false, &Fence::never())?;
    assert!(layout.has_shade_names);
    assert!(layout.max_transcript_name_bytes > 65536);
    let raw = fixture_file(
        root.path().join("reads.fastq"),
        ArtifactKind::FastqSingle,
        format!("@r\n{}\n+\n{}\n", "ACGT".repeat(20), "I".repeat(80)),
    )?;
    let sources = FastqInputs::fixture(LibraryLayout::Single, &[raw])?;
    let summary = sources.inspect(&Fence::never())?;
    let estimate = QuantResources::streaming_estimate(
        &layout,
        &sources,
        1,
        1024 * 1024,
        StreamingBounds::from_observed(&summary),
    )?;
    assert_eq!(estimate.ec_members_upper, 2);
    Ok(())
}

#[test]
fn deep_human_libraries_fit_ordinary_memory_and_keep_their_bound_visible() -> Result<()> {
    const GIB: u64 = 1024 * 1024 * 1024;
    let root = tempfile::tempdir()?;
    let record = format!("@read\n{}\n+\n{}\n", "ACGT".repeat(25), "I".repeat(100));
    let (layout, files) = fixture_mates(root.path(), "fastq", &[&record; 2])?;
    let inputs = FastqInputs::fixture(layout, &files)?;
    // Shape of the GENCODE v50 index.
    let index = QuantIndexPlan {
        transcripts: 670_670,
        max_ec_cardinality: 6783,
        ec_blocks: 5_000_000,
        non_single_subset_classes_upper: u64::MAX,
        non_single_subset_members_upper: u64::MAX,
        transcript_name_bytes: 670_670 * 100,
        resident_estimate_bytes: 4 * GIB,
        ..QuantIndexPlan::default()
    };
    let estimate = |fragments| {
        QuantResources::streaming_estimate(
            &index,
            &inputs,
            8,
            512 * 1024 * 1024,
            StreamingBounds::typical(true, fragments),
        )
    };
    // Measured classes and their memory: 36 million pairs reached 803,285.
    let measured = estimate(36_010_036)?;
    assert!(measured.ec_classes_expected > 2 * 803_285);
    let deep = estimate(150_000_000)?;
    assert!(deep.resident_fits(32 * GIB), "{deep:?}");
    assert!(deep.exceeds_in_worst_case(32 * GIB));
    // Hardly any class is new beyond the depth that was measured.
    assert_eq!(deep.ec_classes_expected, measured.ec_classes_expected);
    // A small library keeps its strict bound, which needs no watching.
    let small = estimate(100)?;
    assert_eq!(small.ec_classes_expected, 100);
    let error = deep.check_resident_memory(4 * GIB).unwrap_err().to_string();
    for part in ["resources.memory_mb", "4096 MB", "equivalence classes"] {
        assert!(error.contains(part), "{error}");
    }
    Ok(())
}
