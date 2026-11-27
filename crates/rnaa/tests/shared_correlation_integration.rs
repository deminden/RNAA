//! Complete correlation reuse covers all network modes, adjustment and modules.
use crate::support;
use crate::support::catalog::project_head;
use crate::support::catalog::published_paths;
use rnaa_storage::{
    Database, ProjectPaths,
    generations::{GenerationHead, OutputGroup},
    util::compute_sha256,
};
use serde_json::Value;
use std::{fs, path::Path};
use support::{native::success, shared_analysis::project};
fn head(db: &Database) -> GenerationHead {
    project_head(db, OutputGroup::Corr)
}
fn read(path: impl AsRef<Path>) -> Value {
    crate::support::tables::read_json(path)
}
fn manifest(paths: &ProjectPaths, db: &Database) -> Value {
    support::shared_analysis::manifest(paths, db, OutputGroup::Corr)
}
#[test]
fn shared_correlation_copies_complete_science_and_rebuilds_current_local_metadata() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let store = root.join("shared");
    let [(a, adb), (b, bdb)] =
        crate::support::shared_analysis::project_pair(&store, ["producer", "consumer"]);
    let [ar, br] = [a.root.clone(), b.root.clone()];
    for dir in [&ar, &br] {
        success(dir, &["normalize"]);
    }
    let pathways = crate::support::native::synthetic_pathways(250);
    for dir in [&ar, &br] {
        fs::write(dir.join("pathways.gmt"), &pathways).unwrap();
    }
    for (adjust, output, geneset, modules) in [
        ("none", "dense", "all", false),
        ("residualize", "edges:topk=5", "topvar:100", true),
        ("none", "edges:threshold=0.5", "mean_gt:0", false),
    ] {
        let args = |dir: &Path| {
            let mut args = vec![
                "corr".to_owned(),
                "--adjust".into(),
                adjust.into(),
                "--out".into(),
                output.into(),
                "--geneset".into(),
                geneset.into(),
            ];
            if modules {
                args.extend([
                    "--module-gmt".into(),
                    dir.join("pathways.gmt").display().to_string(),
                    "--module-min-size".into(),
                    "2".into(),
                    "--module-top".into(),
                    "20".into(),
                    "--fgsea-permutations".into(),
                    "100".into(),
                ]);
            }
            args
        };
        let run = |dir: &Path| {
            let args = args(dir);
            success(dir, &args.iter().map(String::as_str).collect::<Vec<_>>());
        };
        run(&ar);
        let original = head(&adb);
        run(&br);
        let adopted = head(&bdb);
        let source = manifest(&a, &adb);
        let local = manifest(&b, &bdb);
        assert_eq!(original.request_sha256, adopted.request_sha256, "{output}");
        assert_eq!(
            local["parameters"]["execution"],
            "shared_result_reuse",
            "{output}: {}",
            fs::read_to_string(b.logs_dir.join("corr.log")).unwrap_or_default()
        );
        assert_eq!(local["id"], bdb.project_id());
        assert_eq!(
            local["parameters"]["shared_result"]["generation"]["generation_id"],
            original.generation_id
        );
        let source_paths = published_paths(&a, &adb);
        let target_paths = published_paths(&b, &bdb);
        for file in source["output_artifacts"].as_array().unwrap() {
            let from = Path::new(file["path"].as_str().unwrap());
            if from.extension().is_some_and(|e| e == "json") {
                continue;
            }
            let relative = from.strip_prefix(&source_paths.corr_dir).unwrap();
            let to = if relative.parent() == Some(Path::new(adb.project_id())) {
                target_paths
                    .corr_project_dir(bdb.project_id())
                    .join(from.file_name().unwrap())
            } else {
                target_paths.corr_dir.join(relative)
            };
            support::shared_analysis::assert_copied_view((&adb, from), (&bdb, &to));
        }
        let selected = source_paths.corr_dir.join("selected_matrix.h5");
        let local_selection = target_paths.corr_dir.join("selected_matrix.h5");
        if selected.exists() {
            let kind = support::shared_analysis::assert_copied_view(
                (&adb, &selected),
                (&bdb, &local_selection),
            );
            assert_eq!(kind, rnaa_storage::ArtifactKind::SelectedMatrix);
        } else {
            assert!(!local_selection.exists());
        }
        if adjust == "residualize" {
            let model = read(target_paths.corr_dir.join("model_design.json"));
            assert_eq!(
                model["metadata"]["schema"]["columns"]["notes"]["type"],
                "ignore"
            );
        }
        if modules {
            let module = read(
                target_paths
                    .corr_project_dir(bdb.project_id())
                    .join("module_fgsea_manifest.json"),
            );
            assert_eq!(module["id"], bdb.project_id());
            assert_eq!(module["parameters"]["execution"], "shared_result_reuse");
            assert!(
                module["input_artifacts"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .any(|f| f["kind"] == "ADJUSTED_MATRIX"
                        && Path::new(f["path"].as_str().unwrap())
                            .starts_with(&adopted.payload_path))
            );
            assert!(
                adopted
                    .payload_path
                    .join("support/shared_module_source.json")
                    .is_file()
            );
        }
        let descriptor = read(
            target_paths
                .corr_project_dir(bdb.project_id())
                .join("rnaa_corr_request.json"),
        );
        let metadata = descriptor["input_witnesses"]
            .as_array()
            .unwrap()
            .iter()
            .find(|f| f["kind"] == "METADATA")
            .unwrap();
        assert!(Path::new(metadata["path"].as_str().unwrap()).starts_with(&adopted.payload_path));
        let mut sheet = support::tables::tsv_reader()
            .from_path(metadata["path"].as_str().unwrap())
            .unwrap();
        let notes = sheet
            .headers()
            .unwrap()
            .iter()
            .position(|name| name == "notes")
            .unwrap();
        let local_notes = sheet
            .records()
            .map(|row| row.unwrap()[notes].to_owned())
            .collect::<Vec<_>>();
        assert_eq!(local_notes, ["consumer"; 8]);
        assert!(
            adopted
                .payload_path
                .join("support/shared_corr_source.json")
                .is_file()
        );
        assert!(
            bdb.verify_generation(OutputGroup::Corr, bdb.project_id())
                .unwrap()
        );
        run(&br);
        assert_eq!(
            head(&bdb),
            adopted,
            "healthy local reuse retains the imported head"
        );
    }
    support::native::configure_current_correlation(&b, &bdb);
    fs::rename(&ar, root.join("producer-unavailable")).unwrap();
    success(&br, crate::support::commands::EXPORT_CURRENT_CORRELATION);
    assert!(
        bdb.verify_generation(OutputGroup::Corr, bdb.project_id())
            .unwrap()
    );
    // A consumer is a complete new producer: discovery must not traverse the
    // unavailable original project through historical receipt paths.
    let cr = root.join("third");
    let (c, cdb) = project(&cr, &store, "third");
    success(&cr, &["normalize"]);
    success(
        &cr,
        &[
            "corr",
            "--adjust",
            "none",
            "--out",
            "edges:threshold=0.5",
            "--geneset",
            "mean_gt:0",
        ],
    );
    support::shared_analysis::assert_reused_from(&manifest(&c, &cdb), &head(&bdb));
    assert!(
        cdb.verify_generation(OutputGroup::Corr, cdb.project_id())
            .unwrap()
    );
}

#[path = "shared_correlation_integration/admission.rs"]
mod admission;
#[test]
fn concurrent_correlation_projects_compute_one_network_and_publish_complete_local_results() {
    support::shared_analysis::assert_competing_results(
        OutputGroup::Corr,
        &["corr", "--adjust", "none", "--out", "dense"],
        "corr_dense.h5",
    );
}
#[path = "shared_correlation_integration/failures.rs"]
mod failures;
#[path = "shared_correlation_integration/wait.rs"]
mod wait;

#[path = "shared_correlation_integration/compat.rs"]
mod compat;
