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
