//! Shared numerical analysis retains current local metadata and independent lineage.
use crate::support;
use crate::support::catalog::{assert_verified_generation, project_head, published_paths};
use rnaa_storage::{
    ArtifactKind, Database, ProjectConfig, ProjectPaths,
    generations::{GenerationHead, OutputGroup},
    util::{Sha256, file_checksum},
};
use serde_json::Value;
use std::fs;
use support::native::success;
use support::shared_analysis::{
    assert_consumer_notes, assert_consumer_samplesheet, project, project_pair,
};
fn head(db: &Database) -> GenerationHead {
    project_head(db, OutputGroup::De)
}
fn manifest(paths: &ProjectPaths, db: &Database) -> Value {
    support::shared_analysis::manifest(paths, db, OutputGroup::De)
}
#[test]
fn normalization_and_de_reuse_all_numerical_outputs_but_keep_current_metadata_and_lineage() {
    let (temp, _, [(a, adb), (b, bdb)]) = project_pair(["first", "second"]);
    let root = temp.path();
    let [first, second] = [a.root.clone(), b.root.clone()];
    for args in [
        vec!["normalize"],
        vec!["deseq2", "--contrast", "condition", "B", "A"],
    ] {
        success(&first, &args);
        let producer = head(&adb);
        success(&second, &args);
        let consumer = head(&bdb);
        let source = manifest(&a, &adb);
        let adopted = manifest(&b, &bdb);
        assert_eq!(
            producer.request_sha256, consumer.request_sha256,
            "same science has a project-independent request"
        );
        support::shared_analysis::assert_reused_from(&adopted, &producer);
        assert_ne!(source["id"], adopted["id"]);
        assert_eq!(adopted["id"], bdb.project_id());
        let source_dir = published_paths(&a, &adb).de_project_dir(adb.project_id());
        let target = published_paths(&b, &bdb).de_project_dir(bdb.project_id());
        let mut names = vec![
            ("gene_counts.h5", ArtifactKind::Counts),
            ("gene_norm_counts.h5", ArtifactKind::NormalizedCounts),
            ("vst.h5", ArtifactKind::Vst),
            ("size_factors.h5", ArtifactKind::SizeFactors),
        ];
        if args[0] == "deseq2" {
            names.push(("de_condition_B_vs_A.h5", ArtifactKind::DeTable));
        }
        for (name, kind) in names {
            let actual = support::shared_analysis::assert_copied_view(
                (&adb, &source_dir.join(name)),
                (&bdb, &target.join(name)),
            );
            assert_eq!(actual, kind, "{name}");
        }
        assert_consumer_notes(&target.join("model_design.json"));
        assert_consumer_samplesheet(&target.join("sample_metadata.tsv"), true);
        let receipt = consumer.payload_path.join("support/shared_de_source.json");
        let consumer_manifest = manifest(&b, &bdb);
        let witness = &consumer_manifest["parameters"]["shared_result"]["producer_manifest"];
        assert_eq!(witness["kind"], "SHARED_DE_SOURCE");
        assert_eq!(
            witness["checksum"],
            file_checksum::<Sha256>(&receipt).unwrap()
        );
        assert_eq!(
            fs::read(&receipt).unwrap(),
            fs::read(source_dir.join("deseq2_manifest.json")).unwrap()
        );
        assert_verified_generation(&bdb, OutputGroup::De, bdb.project_id());
        success(&second, &args);
        assert_eq!(head(&bdb), consumer, "healthy local reuse keeps its head");
    }
    let imported = head(&bdb);
    // Scientific inputs differ for a reversed contrast; it cannot adopt B-vs-A.
    success(&second, &["deseq2", "--contrast", "condition", "A", "B"]);
    assert_ne!(
        manifest(&b, &bdb)["parameters"]["execution"],
        "shared_result_reuse"
    );
    success(&second, &["deseq2", "--contrast", "condition", "B", "A"]);
    assert_eq!(
        head(&bdb),
        imported,
        "restore the actually imported generation before removing its source"
    );
    fs::rename(&first, root.join("first-unavailable")).unwrap();
    success(&second, &["export", "--what", "de", "--require-current"]);
    assert_verified_generation(&bdb, OutputGroup::De, bdb.project_id());
}

#[test]
fn shared_analysis_producer_wait_holds_no_capacity_and_fences_cancellation_or_changed_metadata() {
    use rnaa_storage::{
        fingerprint::StageRequest,
        shared_store::{SharedResultKey, SharedStore},
    };
    use support::shared_analysis::{WaitChange, assert_producer_wait};
    let (_temp, shared, [(a, adb), (b, bdb)]) = project_pair(["producer", "consumer"]);
    success(&a.root, &["normalize"]);
    success(&b.root, &["normalize", "--design", "~ 1"]);
    let source: StageRequest<Value> =
        serde_json::from_value(manifest(&a, &adb)["parameters"]["request"].clone()).unwrap();
    let key = SharedResultKey::from_request(&source).unwrap();
    let store = SharedStore::open(&shared).unwrap();
    for change in [WaitChange::Cancel, WaitChange::Metadata, WaitChange::None] {
        assert_producer_wait(
            &b,
            &bdb,
            &store,
            &key,
            &["normalize", "--design", "~ condition"],
            OutputGroup::De,
            change,
        );
    }
}

#[test]
fn competing_projects_fit_once_and_publish_independent_complete_analysis_generations() {
    support::shared_analysis::assert_competing_results(
        OutputGroup::De,
        &["normalize"],
        "size_factors.h5",
    );
}
#[path = "shared_analysis_integration/failures.rs"]
mod failures;
