//! Genuine native Fasterp/Kallistors from deterministic HTTP FASTQ. This is
//! separate from historical-executable, real-SRA and production-scale evidence.
#![cfg(unix)]
#[path = "support/commands.rs"]
mod commands;
#[path = "support/recovery_fixture.rs"]
mod fixture;
use commands::success;
use fixture::{Source, head, setup_with_config};
use rnaa_core::{
    ArtifactKind, Database,
    generations::OutputGroup,
    resources::ResourcePool,
    shared_store::{GcOptions, SharedStore},
    util::compute_sha256,
};
use std::{
    collections::BTreeMap,
    fs,
    os::unix::fs::MetadataExt,
    path::{Path, PathBuf},
};

fn hashes(db: &Database, group: OutputGroup) -> BTreeMap<String, String> {
    db.generation_output_artifacts(&head(db, group))
        .unwrap()
        .into_iter()
        .filter(|file| {
            matches!(
                file.kind.as_str(),
                "FASTQ_SINGLE" | "FASTQ_TRIMMED_SINGLE" | "ABUNDANCE_H5"
            )
        })
        .map(|file| (file.kind, file.checksum))
        .collect()
}
fn inputs(db: &Database) -> Vec<rnaa_core::ArtifactRecord> {
    db.list_artifacts_for_run(Some("RUN1"))
        .unwrap()
        .into_iter()
        .filter(|r| {
            matches!(
                r.kind,
                ArtifactKind::FastqSingle | ArtifactKind::FastqTrimmedSingle
            )
        })
        .collect()
}
fn frozen(db: &Database) -> Vec<(PathBuf, String, u64)> {
    db.generation_heads()
        .unwrap()
        .iter()
        .flat_map(|head| {
            let mut files = db
                .generation_output_artifacts(head)
                .unwrap()
                .into_iter()
                .map(|f| (PathBuf::from(f.path), f.checksum, 0))
                .collect::<Vec<_>>();
            let seal = head.payload_path.parent().unwrap().join("seal.json");
            files.push((seal.clone(), compute_sha256(&seal).unwrap(), 0));
            files
        })
        .map(|(path, hash, _)| {
            let inode = path.metadata().unwrap().ino();
            (path, hash, inode)
        })
        .collect()
}

#[test]
fn fresh_download_and_trimmed_views_match_private_native_results_and_isolate_corruption() {
    let source = Source::new();
    let root = tempfile::tempdir().unwrap();
    let store_root = root.path().join("store");
    let pool = root.path().join("pool");
    let private_root = root.path().join("private");
    let (_, private) = setup_with_config(&private_root, Some(&source), "both", |config| {
        config.resources.cpu_threads = 1;
        config.resources.memory_mb = 512;
        config.resources.disk_headroom_mb = 0;
        config.resources.pool_root = private_root.join("pool").display().to_string();
    });
    let a_root = root.path().join("a");
    let b_root = root.path().join("b");
    let mut projects = Vec::new();
    for project in [&a_root, &b_root] {
        let (_, db) = setup_with_config(project, Some(&source), "both", |config| {
            config.storage.shared_root = store_root.display().to_string();
            config.resources.pool_root = pool.display().to_string();
            config.resources.cpu_threads = 1;
            config.resources.memory_mb = 512;
            config.resources.disk_headroom_mb = 0;
        });
        for group in [
            OutputGroup::Download,
            OutputGroup::Preprocess,
            OutputGroup::Quant,
        ] {
            assert_eq!(hashes(&db, group).len(), 1);
            assert_eq!(hashes(&db, group), hashes(&private, group));
            assert_eq!(
                head(&db, group).request_sha256,
                head(&private, group).request_sha256
            );
            assert!(db.verify_generation_head(&head(&db, group)).unwrap());
        }
        let reads = inputs(&db);
        assert_eq!(reads.len(), 2);
        for read in &reads {
            let shared = Path::new(
                read.shared_path
                    .as_deref()
                    .expect("fresh input must be shared"),
            );
            assert_eq!(
                read.blob_id.as_deref(),
                Some(format!("sha256:{}", read.checksum).as_str())
            );
            let local = Path::new(&read.path).metadata().unwrap();
            let global = shared.metadata().unwrap();
            assert!(local.permissions().readonly() && global.permissions().readonly());
            assert_eq!((local.nlink(), global.nlink()), (1, 1));
            assert_ne!((local.dev(), local.ino()), (global.dev(), global.ino()));
            assert_eq!(compute_sha256(shared).unwrap(), read.checksum);
        }
        for metadata in db
            .list_artifacts_for_run(Some("RUN1"))
            .unwrap()
            .into_iter()
            .filter(|r| {
                matches!(
                    r.kind,
                    ArtifactKind::Manifest | ArtifactKind::PreprocessReport
                )
            })
        {
            assert!(metadata.blob_id.is_none() && metadata.shared_path.is_none());
        }
        assert_eq!(
            db.list_events(1000)
                .unwrap()
                .iter()
                .filter(|e| e.message == "input shared views prepared")
                .count(),
            2
        );
        let before = frozen(&db);
        let heads = db.generation_heads().unwrap();
        let gets = source.requests.load(std::sync::atomic::Ordering::SeqCst);
        success(project, &["download"]);
        success(project, &["quant", "--fastq-retention", "both"]);
        assert_eq!(db.generation_heads().unwrap(), heads);
        assert_eq!(frozen(&db), before);
        assert_eq!(
            source.requests.load(std::sync::atomic::Ordering::SeqCst),
            gets
        );
        assert!(
            ResourcePool::open(&pool)
                .unwrap()
                .snapshot()
                .unwrap()
                .reservations
                .is_empty()
        );
        projects.push(db);
    }
    let store = SharedStore::open(&store_root).unwrap();
    let gc = store
        .gc(GcOptions {
            apply: true,
            purge_expired: true,
            trash_days: 0,
        })
        .unwrap();
    assert!(gc.errors.is_empty() && gc.entries.iter().all(|entry| entry.action == "held_owned"));
    let a = inputs(&projects[0]);
    let b = inputs(&projects[1]);
    for first in &a {
        let peer = b.iter().find(|peer| peer.kind == first.kind).unwrap();
        assert_eq!(first.shared_path, peer.shared_path);
        let local = Path::new(&first.path).metadata().unwrap();
        let other = Path::new(&peer.path).metadata().unwrap();
        assert_ne!((local.dev(), local.ino()), (other.dev(), other.ino()));
        let mut permissions = local.permissions();
        use std::os::unix::fs::PermissionsExt;
        permissions.set_mode(0o600);
        fs::set_permissions(&first.path, permissions).unwrap();
        fs::write(&first.path, b"isolated local damage").unwrap();
        assert_eq!(
            compute_sha256(Path::new(&peer.path)).unwrap(),
            peer.checksum
        );
        assert_eq!(
            compute_sha256(Path::new(first.shared_path.as_deref().unwrap())).unwrap(),
            peer.checksum
        );
    }
    for group in [OutputGroup::Download, OutputGroup::Preprocess] {
        assert!(
            !projects[0]
                .verify_generation_head(&head(&projects[0], group))
                .unwrap()
        );
        assert!(
            projects[1]
                .verify_generation_head(&head(&projects[1], group))
                .unwrap()
        );
    }
}
