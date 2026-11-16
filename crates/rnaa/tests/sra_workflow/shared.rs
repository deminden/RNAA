//! Shared count adoption must compose with the extraction source's final check.
use super::*;
use rnaa_core::{ArtifactKind, StageManifest, resources::ResourcePool};

fn manifest(f: &Fixture) -> StageManifest {
    let file = f
        .db
        .list_artifacts_for_run(Some("RUN1"))
        .unwrap()
        .into_iter()
        .find(|file| {
            file.kind == ArtifactKind::Manifest && file.path.ends_with("rnaa_quant_manifest.json")
        })
        .unwrap();
    serde_json::from_slice(&fs::read(file.path).unwrap()).unwrap()
}

#[test]
fn sra_shared_count_publication_composes_with_current_source_recheck_on_one_cpu() {
    for paired in [false, true] {
        let shared = tempfile::tempdir().unwrap();
        let producer = Fixture::new(paired);
        let consumer = Fixture::new(paired);
        for f in [&producer, &consumer] {
            f.configure(|config| {
                config.storage.shared_root = shared.path().display().to_string();
                config.resources.pool_root = shared.path().join("pool").display().to_string();
                config.quant.preprocess = false;
            });
        }
        success(producer.root(), &["quant", "--strand", "forward"]);
        let original = producer.head(OutputGroup::Quant);
        consumer.quant();
        let previous = consumer.head(OutputGroup::Quant);
        let extraction = consumer.head(OutputGroup::Extract);
        assert_ne!(previous.request_sha256, original.request_sha256);
        consumer.configure(|config| {
            config.resources.cpu_threads = 1;
            config.quant.worker_budget = 1;
        });
        success(consumer.root(), &["quant", "--strand", "forward"]);
        let reused = consumer.head(OutputGroup::Quant);
        let m = manifest(&consumer);
        assert_eq!(m.parameters["execution"], "shared_result_reuse");
        assert_eq!(
            m.parameters["shared_result"]["generation"]["generation_id"],
            original.generation_id
        );
        assert_eq!(consumer.head(OutputGroup::Extract), extraction);
        assert!(consumer.db.verify_generation_head(&reused).unwrap());
        assert!(consumer.db.verify_generation_head(&previous).unwrap());
        let local_root = fs::canonicalize(consumer.root()).unwrap();
        assert!(
            m.input_artifacts
                .iter()
                .all(|f| fs::canonicalize(&f.path).unwrap().starts_with(&local_root))
        );
        assert!(
            ResourcePool::open(&shared.path().join("pool"))
                .unwrap()
                .snapshot()
                .unwrap()
                .reservations
                .is_empty()
        );
    }
}

/// The extractor is the fixture's explicit protocol tool. FASTQ trimming and
/// quantification execute the actual native engines; real archive decoding is
/// qualified separately from shared ownership and the one-CPU handoff here.
#[test]
fn fresh_archive_extracted_and_trimmed_views_keep_count_proof_through_file_purge() {
    use rnaa_core::shared_store::{GcOptions, SharedStore};
    use std::os::unix::fs::MetadataExt;
    let json = |root: &Path, args: &[&str]| -> serde_json::Value {
        let result = command(root, args);
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        serde_json::from_slice(&result.stdout).unwrap()
    };
    for paired in [false, true] {
        let shared = tempfile::tempdir().unwrap();
        let f = Fixture::new_with_config(paired, |config| {
            config.storage.shared_root = shared.path().join("store").display().to_string();
            config.resources.pool_root = shared.path().join("pool").display().to_string();
            config.quant.preprocess = false;
        });
        f.quant();
        let extraction = f.head(OutputGroup::Extract);
        // Decode needed three CPUs; final preprocessing of its verified shared
        // reads must work with exactly one, without nesting another CPU wait.
        f.configure(|config| {
            config.resources.cpu_threads = 1;
            config.quant.worker_budget = 1;
            config.quant.preprocess = true;
        });
        f.quant();
        assert_eq!(f.head(OutputGroup::Extract), extraction);
        let heads = f.db.generation_heads().unwrap();
        let count = f.head(OutputGroup::Quant);
        let requests = (f.server.count("GET"), f.server.count("HEAD"));
        let reads =
            f.db.list_artifacts_for_run(Some("RUN1"))
                .unwrap()
                .into_iter()
                .filter(|file| {
                    matches!(
                        file.kind,
                        ArtifactKind::Sra
                            | ArtifactKind::FastqSingle
                            | ArtifactKind::FastqR1
                            | ArtifactKind::FastqR2
                            | ArtifactKind::FastqTrimmedSingle
                            | ArtifactKind::FastqTrimmedR1
                            | ArtifactKind::FastqTrimmedR2
                    )
                })
                .collect::<Vec<_>>();
        let expected = if paired { 5 } else { 3 };
        assert_eq!(reads.len(), expected);
        for read in &reads {
            let global = Path::new(
                read.shared_path
                    .as_deref()
                    .expect("fresh input shared path"),
            );
            let local = fs::metadata(&read.path).unwrap();
            let blob = global.metadata().unwrap();
            assert!(local.permissions().readonly() && blob.permissions().readonly());
            assert_eq!((local.nlink(), blob.nlink()), (1, 1));
            assert_ne!((local.dev(), local.ino()), (blob.dev(), blob.ino()));
            assert_eq!(
                rnaa_core::util::compute_sha256(global).unwrap(),
                read.checksum
            );
        }
        let store = SharedStore::open(&shared.path().join("store")).unwrap();
        let owners = || {
            store
                .status()
                .unwrap()
                .iter()
                .map(|b| b.owners)
                .sum::<u64>()
        };
        let before = owners();
        let clean = [
            "storage",
            "files",
            "clean",
            "--mode",
            "all",
            "--apply",
            "--trash-days",
            "0",
        ];
        let trashed = json(f.root(), &clean);
        assert!(trashed["errors"].as_array().unwrap().is_empty());
        assert_eq!(
            trashed["entries"]
                .as_array()
                .unwrap()
                .iter()
                .filter(|e| e["state"] == "TRASHED")
                .count(),
            expected
        );
        let trash = trashed["entries"]
            .as_array()
            .unwrap()
            .iter()
            .find_map(|e| e["trash_id"].as_str())
            .unwrap();
        let collect = || {
            store
                .gc(GcOptions {
                    apply: true,
                    purge_expired: true,
                    trash_days: 0,
                })
                .unwrap()
        };
        assert!(collect().errors.is_empty());
        assert_eq!(owners(), before);
        json(f.root(), &["storage", "files", "restore", trash]);
        for read in &reads {
            assert!(Path::new(&read.path).is_file());
        }
        json(f.root(), &clean);
        let purged = json(
            f.root(),
            &["storage", "files", "gc", "--apply", "--purge-expired"],
        );
        assert!(purged["errors"].as_array().unwrap().is_empty());
        assert_eq!(
            purged["entries"]
                .as_array()
                .unwrap()
                .iter()
                .filter(|e| e["state"] == "PURGED")
                .count(),
            expected
        );
        assert!(collect().errors.is_empty());
        assert_eq!(owners(), before - expected as u64);
        f.quant();
        assert_eq!(f.db.generation_heads().unwrap(), heads);
        assert_eq!(f.head(OutputGroup::Quant), count);
        assert_eq!((f.server.count("GET"), f.server.count("HEAD")), requests);
        assert!(reads.iter().all(|read| !Path::new(&read.path).exists()));
        for head in &heads {
            assert!(f.db.verify_generation_head(head).unwrap());
        }
        assert_eq!(
            f.db.list_events(1000)
                .unwrap()
                .iter()
                .filter(|e| e.message == "preprocessing started")
                .count(),
            1
        );
        assert!(
            ResourcePool::open(&shared.path().join("pool"))
                .unwrap()
                .snapshot()
                .unwrap()
                .reservations
                .is_empty()
        );
    }
}
