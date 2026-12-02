use super::*;
use rnaa_storage::error::{Condition, condition};
use std::{
    fs,
    sync::atomic::{AtomicUsize, Ordering},
};

fn index(root: &Path, targets: usize) -> Result<std::path::PathBuf> {
    let fasta = root.join("transcripts.fa");
    let mut random = 91_u64;
    let sequence = (0..1200)
        .map(|_| {
            random = random.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[((random >> 32) & 3) as usize] as char
        })
        .collect::<String>();
    let mut text = String::new();
    for target in 0..targets {
        text.push_str(&format!(">tx{target}\n{sequence}\n"));
    }
    fs::write(&fasta, text)?;
    let path = root.join("reference.index");
    crate::quant::build_fixture_index(&path, &[fasta], 21)?;
    Ok(path)
}

#[test]
fn layouts_match_independent_public_engine_metadata_and_loaded_graphs() -> Result<()> {
    for targets in [1, 2, 8, 127, 128, 256] {
        let root = tempfile::tempdir()?;
        let path = index(root.path(), targets)?;
        let plan = QuantIndexPlan::inspect(&path, false, &Fence::never())?;
        let metadata = kallistors::index::Index::load(&path).map_err(|e| anyhow::anyhow!("{e}"))?;
        let loaded = kallistors::pseudoalign::build_bifrost_index_quant_threaded(&path, false, 2)
            .map_err(|e| anyhow::anyhow!("{e}"))?;
        assert_eq!(plan.k, metadata.k);
        assert_eq!(plan.transcripts, metadata.transcripts.len() as u64);
        let mut names = Vec::new();
        QuantIndexPlan::visit_transcript_names(
            &path,
            plan.transcript_name_bytes,
            &Fence::never(),
            |name| {
                names.push(name.to_owned());
                Ok(())
            },
        )?;
        assert!(
            names
                .iter()
                .eq(metadata.transcripts.iter().map(|t| &t.name))
        );
        assert_eq!(
            plan.transcript_name_bytes,
            metadata
                .transcripts
                .iter()
                .map(|t| t.name.len() as u64)
                .sum::<u64>()
        );
        assert_eq!(plan.unitigs, loaded.unitigs.len() as u64);
        assert_eq!(plan.kmer_nodes, loaded.km_unitigs.len() as u64);
        assert_eq!(plan.abundant_nodes, loaded.h_kmers.len() as u64);
        assert_eq!(
            plan.decoded_graph_bases,
            loaded
                .unitigs
                .iter()
                .chain(&loaded.km_unitigs)
                .chain(&loaded.h_kmers)
                .map(|s| s.len() as u64)
                .sum::<u64>()
        );
        assert_eq!(plan.max_ec_cardinality, targets as u64);
        assert_eq!(plan.pair_cache_candidate_blocks, u64::from(targets >= 128));
        assert_eq!(plan.annotation_pair_cache_bytes(8), 0);
        assert_eq!(plan.intersection_classes_upper(), 1);
        if targets <= intersections::MAX_CLASS_MEMBERS {
            assert_eq!(plan.non_single_subset_classes_upper, u64::from(targets > 1));
            assert_eq!(
                plan.non_single_subset_members_upper,
                u64::from(targets > 1) * targets as u64
            );
        } else {
            assert_eq!(plan.non_single_subset_classes_upper, u64::MAX);
        }
        assert_eq!(plan.max_ec_target, Some(targets as u32 - 1));
        assert_eq!(plan.onlist_values, targets as u64);
        assert!(plan.load_peak_estimate_bytes > plan.resident_estimate_bytes);
    }
    Ok(())
}

#[test]
fn class_bound_includes_higher_order_intersections_and_deduplicates_blocks() -> Result<()> {
    let mut counted = Intersections::default();
    for (members, expected) in [
        (&[3, 1, 2, 4, 4][..], (1, 4)),
        (&[1, 2, 3, 5][..], (3, 11)),
        (&[1, 2, 4, 5][..], (7, 23)),
        (&[1, 2][..], (7, 23)),
        (&[2][..], (7, 23)),
    ] {
        counted.next_block().extend_from_slice(members);
        assert!(counted.observe(members.len() as u64, &Fence::never())?);
        assert_eq!(counted.bounds(), expected);
    }
    counted
        .next_block()
        .extend(0..intersections::MAX_CLASS_MEMBERS as u32);
    assert!(!counted.observe(intersections::MAX_CLASS_MEMBERS as u64 + 1, &Fence::never())?);
    Ok(())
}

#[test]
fn annotation_pair_cache_caps_owned_intersections_and_accounts_for_each_worker() {
    let mut plan = QuantIndexPlan {
        pair_cache_candidate_blocks: 3,
        max_ec_cardinality: 256,
        ..QuantIndexPlan::default()
    };
    let mib = 1024 * 1024;
    assert_eq!(plan.annotation_pair_cache_bytes(4), 8 * mib + 3 * 1024 * 4);
    plan.pair_cache_candidate_blocks = 500;
    assert_eq!(plan.annotation_pair_cache_bytes(64), 72 * mib);
}

#[test]
fn intersection_bound_excludes_read_specific_filters_and_saturates_at_the_fragment_limit() {
    let mut plan = QuantIndexPlan {
        ec_blocks: 4,
        ..Default::default()
    };
    assert_eq!(plan.intersection_classes_upper(), 15);
    plan.ec_blocks = 100;
    assert_eq!(plan.intersection_classes_upper(), u64::from(u32::MAX));
    for filter in [
        QuantIndexPlan {
            positional: true,
            ..plan.clone()
        },
        QuantIndexPlan {
            has_shade_names: true,
            ..plan.clone()
        },
        QuantIndexPlan {
            dlist_entries: 1,
            ..plan
        },
    ] {
        assert_eq!(filter.intersection_classes_upper(), u64::MAX);
    }
}

#[test]
fn impossible_counts_and_truncation_fail_without_engine_allocations() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = index(root.path(), 2)?;
    let original = fs::read(&path)?;
    let graph_end = 16 + u64::from_le_bytes(original[8..16].try_into()?) as usize;
    for at in [0, 8, 32, 40, graph_end, graph_end + 8 + 36] {
        let mut bytes = original.clone();
        bytes[at..at + 8].copy_from_slice(&u64::MAX.to_le_bytes());
        fs::write(&path, bytes)?;
        assert!(
            QuantIndexPlan::inspect(&path, false, &Fence::never()).is_err(),
            "field {at}"
        );
    }
    for end in [0, 7, 16, original.len() / 2, original.len() - 1] {
        fs::write(&path, &original[..end])?;
        assert!(
            QuantIndexPlan::inspect(&path, false, &Fence::never()).is_err(),
            "length {end}"
        );
    }
    fs::write(&path, &original)?;
    let calls = AtomicUsize::new(0);
    let probe = || {
        if calls.fetch_add(1, Ordering::SeqCst) > 0 {
            return Err(Condition::Cancelled.with_message("cancelled index preflight"));
        }
        Ok(())
    };
    let fence = Fence::with_interval(&probe, std::time::Duration::ZERO);
    let result = QuantIndexPlan::inspect(&path, false, &fence);
    assert_eq!(
        condition(&result.err().unwrap()),
        Some(Condition::Cancelled)
    );
    Ok(())
}

fn full_run_containers(containers: u32) -> Vec<u8> {
    let mut encoded = (12347_u32 | ((containers - 1) << 16))
        .to_le_bytes()
        .to_vec();
    let flag_bytes = containers.div_ceil(8);
    encoded.resize(4 + flag_bytes as usize, 255);
    for key in 0..containers {
        encoded.extend_from_slice(&(key as u16).to_le_bytes());
        encoded.extend_from_slice(&65535_u16.to_le_bytes());
    }
    let first = 4 + flag_bytes + containers * 8;
    for key in 0..containers {
        encoded.extend_from_slice(&(first + key * 6).to_le_bytes());
    }
    for _ in 0..containers {
        encoded.extend_from_slice(&1_u16.to_le_bytes());
        encoded.extend_from_slice(&0_u16.to_le_bytes());
        encoded.extend_from_slice(&65535_u16.to_le_bytes());
    }
    encoded
}

#[test]
fn compressed_full_u32_onlist_is_budgeted_without_materializing_its_values() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = index(root.path(), 1)?;
    let mut original = fs::read(&path)?;
    // One full run in each 16-bit key container represents 2^32 values in less than 1 MiB.
    let encoded = full_run_containers(65536);
    assert!(encoded.len() < 1024 * 1024);
    // The independent writer emits an 18-byte portable singleton onlist.
    let at = original.len() - 26;
    assert_eq!(u64::from_le_bytes(original[at..at + 8].try_into()?), 18);
    original.truncate(at);
    original.extend_from_slice(&(encoded.len() as u64).to_le_bytes());
    original.extend_from_slice(&encoded);
    fs::write(&path, original)?;
    let plan = QuantIndexPlan::inspect(&path, false, &Fence::never())?;
    assert_eq!(plan.onlist_values, 1_u64 << 32);
    assert!(plan.file_bytes < 2 * 1024 * 1024);
    assert!(plan.load_memory_bytes(1)? > 64 * 1024 * 1024 * 1024);
    assert!(plan.check_memory_limit(512 * 1024 * 1024, 1).is_err());
    Ok(())
}

#[test]
fn compressed_positions_are_charged_only_when_the_loader_materializes_them() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = index(root.path(), 1)?;
    let fence = Fence::never();
    let original = QuantIndexPlan::inspect(&path, true, &fence)?;
    let mut reader = Reader::open(&path, &fence)?;
    reader.seek(8)?;
    let graph = reader.u64()?;
    reader.skip(graph)?;
    let mphf = reader.u64()?;
    reader.skip(mphf)?;
    assert_eq!(reader.u64()?, 0); // D-list entries
    reader.skip(16 + u64::from(original.k))?; // D-list overhang, node count and first k-mer
    let node_size_at = reader.pos as usize;
    let node_size = reader.u32()?;
    reader.skip(4)?; // node ID
    assert_eq!(reader.u8()?, 1); // one EC block
    reader.skip(8)?; // EC block bounds
    let ec = reader.u64()?;
    reader.skip(ec)?;
    assert_eq!(reader.u64()?, 1); // one position bitmap
    let bitmap_size_at = reader.pos as usize;
    let bitmap_size = reader.u64()?;
    let replaced = bitmap::native(&mut reader, bitmap_size)?.values;
    drop(reader);

    // CRoaring's native tag 2 carries a portable bitmap. The compressed
    // position set takes 113 KiB and expands to 2 GiB of u32 words.
    let mut encoded = vec![2];
    encoded.extend(full_run_containers(8192));
    let new_size = node_size - u32::try_from(bitmap_size)? + u32::try_from(encoded.len())?;
    let mut index = fs::read(&path)?;
    let payload = bitmap_size_at + 8;
    index.splice(
        payload..payload + bitmap_size as usize,
        encoded.iter().copied(),
    );
    index[bitmap_size_at..payload].copy_from_slice(&(encoded.len() as u64).to_le_bytes());
    index[node_size_at..node_size_at + 4].copy_from_slice(&new_size.to_le_bytes());
    fs::write(&path, index)?;

    let counting = QuantIndexPlan::inspect(&path, false, &fence)?;
    counting.check_memory_limit(512 * 1024 * 1024, 1)?;
    assert_eq!(counting.orientation_bitmap_values, 0);
    let positional = QuantIndexPlan::inspect(&path, true, &fence)?;
    let values = 8192 * 65536;
    assert_eq!(
        positional.orientation_bitmap_values,
        original.orientation_bitmap_values - replaced + values
    );
    assert!(positional.resident_estimate_bytes >= 4 * values);
    assert!(positional.load_memory_bytes(1)? >= 8 * values);
    let error = positional
        .check_memory_limit(512 * 1024 * 1024, 1)
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    Ok(())
}

fn bitmap(bytes: &[u8], native: bool) -> Result<bitmap::Bitmap> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("bitmap");
    fs::write(&path, bytes)?;
    let fence = Fence::never();
    let mut reader = Reader::open(&path, &fence)?;
    if native {
        bitmap::native(&mut reader, bytes.len() as u64)
    } else {
        bitmap::compatible(&mut reader, bytes.len() as u64)
    }
}

#[test]
fn shade_marker_spans_buffers_within_its_transcript_name() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("names");
    let mut names = vec![b'x'; 64 * 1024 - 3];
    names.extend_from_slice(b"_shade_trailing_next");
    fs::write(&path, &names)?;
    let fence = Fence::never();
    let mut reader = Reader::open(&path, &fence)?;
    let end = names.len() as u64 - 4;
    assert!(reader.contains(end, b"_shade_")?);
    assert_eq!(reader.pos, end);
    assert_eq!(reader.bytes::<4>()?, *b"next");
    reader.seek(0)?;
    assert!(!reader.contains(64 * 1024, b"_shade_")?);
    assert_eq!(reader.bytes::<4>()?, *b"ade_");
    Ok(())
}

#[test]
fn bitmap_arrays_runs_and_bitsets_are_counted_and_malformed_cards_are_rejected() -> Result<()> {
    let mut array = vec![1];
    array.extend_from_slice(&3_u32.to_le_bytes());
    for value in [9_u32, 2, 9] {
        array.extend_from_slice(&value.to_le_bytes());
    }
    let plan = bitmap(&array, true)?;
    assert_eq!(plan.values, 3); // conservative bound before engine deduplication
    assert_eq!(plan.maximum, Some(9));
    let mut runs = 12347_u32.to_le_bytes().to_vec();
    runs.push(1); // one run container, no offsets below four containers
    runs.extend_from_slice(&0_u16.to_le_bytes());
    runs.extend_from_slice(&65535_u16.to_le_bytes());
    runs.extend_from_slice(&1_u16.to_le_bytes());
    runs.extend_from_slice(&0_u16.to_le_bytes());
    runs.extend_from_slice(&65535_u16.to_le_bytes());
    assert_eq!(bitmap(&runs, false)?.values, 65536);
    let mut bitset = 12346_u32.to_le_bytes().to_vec();
    bitset.extend_from_slice(&1_u32.to_le_bytes());
    bitset.extend_from_slice(&0_u16.to_le_bytes());
    bitset.extend_from_slice(&8191_u16.to_le_bytes());
    bitset.extend_from_slice(&16_u32.to_le_bytes());
    for _ in 0..128 {
        bitset.extend_from_slice(&u64::MAX.to_le_bytes());
    }
    bitset.resize(16 + 8192, 0);
    assert_eq!(bitmap(&bitset, false)?.values, 8192);
    bitset[12..16].copy_from_slice(&17_u32.to_le_bytes());
    assert!(bitmap(&bitset, false).is_err());
    bitset[12..16].copy_from_slice(&16_u32.to_le_bytes());
    bitset[10..12].copy_from_slice(&8190_u16.to_le_bytes());
    assert!(bitmap(&bitset, false).is_err());
    runs.pop();
    assert!(bitmap(&runs, false).is_err());
    Ok(())
}

#[test]
fn local_bitcontainers_and_special_entries_keep_counting_loader_compatibility() -> Result<()> {
    let root = tempfile::tempdir()?;
    for (tag, payload, card) in [
        (1_u64 | (1 << 3) | (1 << 63), Vec::new(), 2_u64),
        ((123_u64 << 3) | 2, Vec::new(), 1),
        (0, vec![((6_u16 << 3) | 2), 3, 0, 7, 11, 20], 3),
        (0, vec![((7_u16 << 3) | 4), 5, 0, 5, 9, 0, 0], 5),
        (0, vec![(4_u16 << 3), 3, 0, 0b101010], 3),
    ] {
        let mut bytes = tag.to_le_bytes().to_vec();
        for value in payload {
            bytes.extend_from_slice(&value.to_le_bytes());
        }
        let path = root.path().join("bitmap");
        fs::write(&path, bytes)?;
        let fence = Fence::never();
        let mut reader = Reader::open(&path, &fence)?;
        let actual = bitmap::bitcontainer(&mut reader)?;
        assert_eq!(actual.values, card);
        let expected =
            kallistors::index::bifrost::read_bitcontainer_values(&mut std::fs::File::open(&path)?)
                .map_err(|e| anyhow::anyhow!("{e}"))?;
        assert_eq!(expected.len() as u64, card);
    }
    let mut malformed = 0_u64.to_le_bytes().to_vec();
    for value in [(5_u16 << 3) | 4, 5, 0, 5, 9] {
        malformed.extend_from_slice(&value.to_le_bytes());
    }
    let invalid = root.path().join("bad-tiny");
    fs::write(&invalid, malformed)?;
    let fence = Fence::never();
    let mut reader = Reader::open(&invalid, &fence)?;
    assert!(bitmap::bitcontainer(&mut reader).is_err());
    let path = index(root.path(), 2)?;
    let mut bytes = fs::read(&path)?;
    let graph = u64::from_le_bytes(bytes[8..16].try_into()?);
    let end = 16 + graph as usize;
    // The current writer ends graph metadata with the special count and two
    // empty 16-byte pointer bitmaps. Add one normal special minimizer entry.
    assert_eq!(&bytes[end - 40..end - 32], &0_u64.to_le_bytes());
    bytes[end - 40..end - 32].copy_from_slice(&1_u64.to_le_bytes());
    bytes.splice(end..end, [0_u8; 16]);
    bytes[8..16].copy_from_slice(&(graph + 16).to_le_bytes());
    fs::write(&path, bytes)?;
    let plan = QuantIndexPlan::inspect(&path, false, &Fence::never())?;
    assert_eq!(plan.special_minimizers, 1);
    assert!(kallistors::pseudoalign::build_bifrost_index_quant_threaded(&path, false, 1).is_ok());
    Ok(())
}
