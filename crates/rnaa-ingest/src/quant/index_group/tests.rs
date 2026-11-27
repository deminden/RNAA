use super::*;
use crate::quant::{QuantDestination, RunReads, quant_request_value};
use rnaa_storage::{
    LibraryLayout, ProjectConfig,
    config::QuantStrand,
    error::condition,
    model::{ArtifactKind, VerifiedFile},
};
use std::{fs, sync::Barrier};
pub(super) mod admission;
#[path = "../../../tests/support/quant_attempt.rs"]
mod quant_attempt;
use quant_attempt::QuantAttempt;

fn test_config(root: &Path) -> ProjectConfig {
    let mut config = ProjectConfig::default();
    config.resources.pool_root = root.join("pool").display().to_string();
    config.resources.cpu_threads = 12;
    config.resources.memory_mb = 3072;
    config.resources.disk_headroom_mb = 0;
    config.resources.wait_seconds = 10;
    config.quant.match_cache_mb = 1;
    config
}

pub(in crate::quant) fn reference(root: &Path) -> Result<(ReferenceBundle, String)> {
    let mut state = 71_u64;
    let sequence = (0..1200)
        .map(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[((state >> 32) & 3) as usize] as char
        })
        .collect::<String>();
    let fasta = root.join("transcripts.fa");
    fs::write(
        &fasta,
        format!(">tx1\n{sequence}\n>tx2\n{}\n", "ACGT".repeat(300)),
    )?;
    let index = root.join("reference.index");
    crate::quant::build_fixture_index(&index, std::slice::from_ref(&fasta), 21)?;
    Ok((
        ReferenceBundle {
            id: "fixture".into(),
            organism: "synthetic".into(),
            ensembl_release: "none".into(),
            cdna_path: fasta,
            gtf_path: root.join("unused.gtf"),
            kallisto_index_path: index,
            tx2gene_path: root.join("unused-mapping.tsv"),
            gene_annotation_path: None,
            manifest_path: root.join("unused-manifest.json"),
        },
        sequence,
    ))
}
fn group(reference: &ReferenceBundle) -> Result<QuantIndexGroup> {
    QuantIndexGroup::new(
        ManifestArtifact::snapshot("REFERENCE_INDEX", &reference.kallisto_index_path)?,
        QuantStrand::Unstranded,
    )
}

#[test]
fn cached_index_cannot_hide_same_size_corruption_or_a_different_reference() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (reference, sequence) = reference(root.path())?;
    let group = group(&reference)?;
    let estimate = admission::estimate(root.path(), &reference, &group, &sequence)?;
    let context = admission::context(root.path(), "owner", 512)?;
    let load = |bundle: &ReferenceBundle| -> Result<_> {
        Ok(group
            .acquire(
                bundle,
                &estimate,
                estimate.run_request(root.path()),
                &context,
                &Fence::never(),
            )?
            .index)
    };
    let original = fs::read(&reference.kallisto_index_path)?;
    let loaded = load(&reference)?;
    let mut corrupt = original.clone();
    *corrupt.last_mut().unwrap() ^= 1;
    fs::write(&reference.kallisto_index_path, corrupt)?;
    let error = load(&reference).err().unwrap();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    fs::write(&reference.kallisto_index_path, original)?;
    assert!(Arc::ptr_eq(&loaded, &load(&reference)?));
    let mut moved = reference.clone();
    moved.kallisto_index_path = root.path().join("another.index");
    fs::copy(&reference.kallisto_index_path, &moved.kallisto_index_path)?;
    let error = load(&moved).err().unwrap();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    assert_eq!(group.stats().successful_loads, 1);
    Ok(())
}

#[test]
fn failed_loading_does_not_install_an_index_or_poison_later_requests() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (reference, sequence) = reference(root.path())?;
    let working = group(&reference)?;
    let estimate = admission::estimate(root.path(), &reference, &working, &sequence)?;
    let context = admission::context(root.path(), "owner", 512)?;
    let load = |group: &QuantIndexGroup| {
        group.acquire(
            &reference,
            &estimate,
            estimate.run_request(root.path()),
            &context,
            &Fence::never(),
        )
    };
    let good = fs::read(&reference.kallisto_index_path)?;
    fs::write(&reference.kallisto_index_path, b"invalid index")?;
    let failed = group(&reference)?;
    for attempt in 1..=2 {
        assert!(load(&failed).is_err());
        assert_eq!(failed.stats().load_attempts, attempt);
        assert_eq!(failed.stats().successful_loads, 0);
        assert!(context.pool().snapshot()?.reservations.is_empty());
    }
    fs::write(&reference.kallisto_index_path, good)?;
    assert!(load(&failed).is_err());
    let replacement = group(&reference)?;
    assert!(load(&replacement).is_ok());
    assert_eq!(replacement.stats().successful_loads, 1);
    Ok(())
}

#[test]
fn group_construction_requires_a_valid_frozen_descriptor_but_does_not_load() -> Result<()> {
    let root = tempfile::tempdir()?;
    let path = root.path().join("not-an-index");
    fs::write(&path, b"not an index")?;
    let input = ManifestArtifact::snapshot("REFERENCE_INDEX", &path)?;
    let mut bad = input.clone();
    bad.kind = "OTHER".into();
    assert!(QuantIndexGroup::new(bad, QuantStrand::Unstranded).is_err());
    let mut bad = input.clone();
    bad.checksum_type = "md5".into();
    assert!(QuantIndexGroup::new(bad, QuantStrand::Unstranded).is_err());
    let mut bad = input.clone();
    bad.checksum = "x".repeat(64);
    assert!(QuantIndexGroup::new(bad, QuantStrand::Unstranded).is_err());
    let mut bad = input.clone();
    bad.bytes = 0;
    assert!(QuantIndexGroup::new(bad, QuantStrand::Unstranded).is_err());
    let group = QuantIndexGroup::new(input, QuantStrand::Unstranded)?;
    assert_eq!(group.stats().load_attempts, 0);
    assert!(group.index.lock().unwrap().is_none());
    Ok(())
}

fn inputs(root: &Path, sequence: &str, paired: bool) -> Result<Vec<VerifiedFile>> {
    let mut first = String::new();
    let mut second = String::new();
    for read in 0..24 {
        let start = read * 11;
        let a = &sequence[start..start + 80];
        let b = sequence[start + 120..start + 200]
            .bytes()
            .rev()
            .map(|byte| match byte {
                b'A' => 'T',
                b'C' => 'G',
                b'G' => 'C',
                b'T' => 'A',
                _ => unreachable!(),
            })
            .collect::<String>();
        first.push_str(&format!("@read{read}/1\n{a}\n+\n{}\n", "I".repeat(80)));
        second.push_str(&format!("@read{read}/2\n{b}\n+\n{}\n", "I".repeat(80)));
    }
    let files = if paired {
        vec![
            ("reads_R1.fastq", ArtifactKind::FastqR1, first),
            ("reads_R2.fastq", ArtifactKind::FastqR2, second),
        ]
    } else {
        vec![("reads.fastq", ArtifactKind::FastqSingle, first)]
    };
    files
        .into_iter()
        .map(|(name, artifact_kind, text)| {
            let path = root.join(name);
            fs::write(&path, text)?;
            let input = ManifestArtifact::snapshot(artifact_kind.as_str(), &path)?;
            Ok(VerifiedFile::from_witness(
                artifact_kind,
                path,
                &input,
                "fixture",
            ))
        })
        .collect()
}

#[test]
fn memory_rejection_and_owned_cancellation_precede_index_loading() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (reference, sequence) = reference(root.path())?;
    let group = group(&reference)?;
    let files = inputs(root.path(), &sequence, false)?;
    let mut config = test_config(root.path());
    config.resources.memory_mb = 1;
    let blocked = QuantAttempt::prepare(
        &root.path().join("blocked"),
        "RUN",
        LibraryLayout::Single,
        &config,
    )?;
    let error = blocked
        .quantify(&group, &reference, &files, &config, &Fence::never())
        .unwrap_err();
    use rnaa_storage::error::Condition;
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    assert_eq!(group.stats().load_attempts, 0);
    assert_eq!(group.stats().successful_loads, 0);
    assert!(blocked.resources.pool().snapshot()?.reservations.is_empty());
    config.resources.memory_mb = 512;
    let attempt = QuantAttempt::prepare(
        &root.path().join("ready"),
        "RUN",
        LibraryLayout::Single,
        &config,
    )?;
    let cancel = || Err(Condition::Cancelled.into());
    let fence = Fence::new(&cancel);
    assert_eq!(
        condition(
            &crate::fastq::validate_fastqs(attempt.run.library_layout, &files, &fence).unwrap_err()
        ),
        Some(Condition::Cancelled)
    );
    let error = attempt
        .quantify(&group, &reference, &files, &config, &fence)
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    assert_eq!(group.stats().load_attempts, 0);
    assert!(!attempt.paths.quant_run_dir("RUN").exists());
    attempt.quantify(&group, &reference, &files, &config, &Fence::never())?;
    assert_eq!(group.stats().successful_loads, 1);
    assert_eq!(group.stats().layout_plan.unwrap().transcripts, 2);
    Ok(())
}

#[test]
fn shared_mapping_matches_independent_loads_for_layout_strand_and_thread_options() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (reference, sequence) = reference(root.path())?;
    let group = QuantIndexGroup::new(
        ManifestArtifact::snapshot("REFERENCE_INDEX", &reference.kallisto_index_path)?,
        QuantStrand::Auto,
    )?;
    let single = inputs(root.path(), &sequence, false)?;
    let paired = inputs(root.path(), &sequence, true)?;
    let barrier = Barrier::new(6);
    std::thread::scope(|scope| -> Result<()> {
        let workers = (0..6)
            .map(|worker| {
                let group = &group;
                let reference = &reference;
                let barrier = &barrier;
                let paired_layout = worker >= 3;
                let inputs = if paired_layout { &paired } else { &single };
                let root = root.path();
                scope.spawn(move || -> Result<()> {
                    let mut config = test_config(root);
                    config.quant.threads = worker % 2 + 1;
                    config.quant.strand = [
                        rnaa_storage::config::QuantStrand::Unstranded,
                        rnaa_storage::config::QuantStrand::Forward,
                        rnaa_storage::config::QuantStrand::Reverse,
                    ][worker % 3];
                    let layout = if paired_layout {
                        LibraryLayout::Paired
                    } else {
                        LibraryLayout::Single
                    };
                    let accession = format!("RUN{worker}");
                    barrier.wait();
                    let shared_attempt = QuantAttempt::prepare(
                        &root.join(format!("shared-{worker}")),
                        &accession,
                        layout,
                        &config,
                    )?;
                    let shared = shared_attempt.quantify(
                        group,
                        reference,
                        inputs,
                        &config,
                        &Fence::never(),
                    )?;
                    let mut baseline = config.clone();
                    baseline.quant.match_cache_mb = if worker == 0 { 512 } else { 8 };
                    let separate_attempt = QuantAttempt::prepare(
                        &root.join(format!("separate-{worker}")),
                        &accession,
                        layout,
                        &baseline,
                    )?;
                    let separate = separate_attempt.quantify(
                        &self::group(reference)?,
                        reference,
                        inputs,
                        &baseline,
                        &Fence::never(),
                    )?;
                    let run = &shared_attempt.run;
                    assert_eq!(
                        fs::read(shared.out_dir.join("abundance.h5"))?,
                        fs::read(separate.out_dir.join("abundance.h5"))?
                    );
                    let mut a: serde_json::Value =
                        serde_json::from_slice(&fs::read(&shared.run_info_json)?)?;
                    let mut b: serde_json::Value =
                        serde_json::from_slice(&fs::read(&separate.run_info_json)?)?;
                    a.as_object_mut().unwrap().remove("start_time");
                    b.as_object_mut().unwrap().remove("start_time");
                    assert_eq!(a, b);
                    if worker == 0 {
                        assert_eq!(a["n_pseudoaligned"], 24);
                    }
                    let shared_manifest: serde_json::Value =
                        serde_json::from_slice(&fs::read(shared.manifest_path)?)?;
                    assert_eq!(
                        shared_manifest["parameters"]["index_execution"]["group_id"],
                        group.stats().group_id
                    );
                    assert!(
                        shared_manifest["parameters"]["match_cache"]["allocated_bytes"]
                            .as_u64()
                            .unwrap()
                            <= 1024 * 1024
                    );
                    let frozen = inputs
                        .iter()
                        .map(ManifestArtifact::from)
                        .collect::<Vec<_>>();
                    let index_sha256 = &group.index_input().checksum;
                    let request_key = |config: &rnaa_storage::ProjectConfig| {
                        quant_request_value(run, index_sha256, config, &frozen)?.digest()
                    };
                    let key = request_key(&config)?;
                    config.quant.match_cache_mb = 32;
                    assert_eq!(request_key(&config)?, key);
                    config.quant.threads += 1;
                    assert_eq!(request_key(&config)? == key, !paired_layout);
                    Ok(())
                })
            })
            .collect::<Vec<_>>();
        for worker in workers {
            worker.join().unwrap()?;
        }
        Ok(())
    })?;
    assert_eq!(group.stats().load_attempts, 1);
    assert_eq!(group.stats().successful_loads, 1);
    Ok(())
}
