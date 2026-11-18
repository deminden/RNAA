//! Complete correlation reuse covers all network modes, adjustment and modules.
use crate::support;
use rnaa_core::{
    Database, ProjectPaths,
    generations::{GenerationHead, OutputGroup},
    util::compute_sha256,
};
use serde_json::Value;
use std::{fs, path::Path};
use support::{
    native::{command, success},
    shared_analysis::project,
};
fn head(db: &Database) -> GenerationHead {
    db.generation_head(OutputGroup::Corr, db.project_id())
        .unwrap()
        .unwrap()
}
fn read(path: impl AsRef<Path>) -> Value {
    serde_json::from_slice(&fs::read(path).unwrap()).unwrap()
}
fn manifest(paths: &ProjectPaths, db: &Database) -> Value {
    read(
        paths
            .with_generation_heads(db)
            .unwrap()
            .manifest_path("corr", db.project_id()),
    )
}
#[test]
fn shared_correlation_copies_complete_science_and_rebuilds_current_local_metadata() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let store = root.join("shared");
    let ar = root.join("producer");
    let br = root.join("consumer");
    let (a, adb) = project(&ar, &store, "producer");
    let (b, bdb) = project(&br, &store, "consumer");
    for dir in [&ar, &br] {
        success(dir, &["normalize"]);
    }
    let pathways = format!(
        "UP\tsynthetic\t{}\nDOWN\tsynthetic\t{}\n",
        (0..250)
            .map(|i| format!("G{i:04}"))
            .collect::<Vec<_>>()
            .join("\t"),
        (250..500)
            .map(|i| format!("G{i:04}"))
            .collect::<Vec<_>>()
            .join("\t")
    );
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
            local["parameters"]["execution"], "shared_result_reuse",
            "{output}"
        );
        assert_eq!(local["id"], bdb.project_id());
        assert_eq!(
            local["parameters"]["shared_result"]["generation"]["generation_id"],
            original.generation_id
        );
        let source_paths = a.with_generation_heads(&adb).unwrap();
        let target_paths = b.with_generation_heads(&bdb).unwrap();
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
            support::shared_analysis::assert_immutable_view(&adb, from);
            support::shared_analysis::assert_immutable_view(&bdb, &to);
            assert_eq!(
                compute_sha256(from).unwrap(),
                compute_sha256(&to).unwrap(),
                "{output}:{}",
                from.display()
            );
            #[cfg(unix)]
            {
                use std::os::unix::fs::MetadataExt;
                assert_ne!(
                    fs::metadata(from).unwrap().ino(),
                    fs::metadata(&to).unwrap().ino()
                );
            }
        }
        let selected = source_paths.corr_dir.join("selected_matrix.h5");
        if selected.exists() {
            let original = support::shared_analysis::assert_immutable_view(&adb, &selected);
            let copied = support::shared_analysis::assert_immutable_view(
                &bdb,
                &target_paths.corr_dir.join("selected_matrix.h5"),
            );
            assert_eq!(original.kind, rnaa_core::ArtifactKind::SelectedMatrix);
            assert_eq!(copied.kind, rnaa_core::ArtifactKind::SelectedMatrix);
            assert_eq!(
                compute_sha256(&selected).unwrap(),
                compute_sha256(&target_paths.corr_dir.join("selected_matrix.h5")).unwrap()
            );
        } else {
            assert!(!target_paths.corr_dir.join("selected_matrix.h5").exists());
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
        assert!(
            fs::read_to_string(metadata["path"].as_str().unwrap())
                .unwrap()
                .contains("consumer")
        );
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
    fs::rename(&ar, root.join("producer-unavailable")).unwrap();
    let exported = command(
        &br,
        &["export", "--what", "correlation", "--require-current"],
    );
    assert!(
        exported.status.success(),
        "{}",
        String::from_utf8_lossy(&exported.stderr)
    );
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
    assert_eq!(
        manifest(&c, &cdb)["parameters"]["execution"],
        "shared_result_reuse"
    );
    assert_eq!(
        manifest(&c, &cdb)["parameters"]["shared_result"]["generation"]["generation_id"],
        head(&bdb).generation_id
    );
    assert!(
        cdb.verify_generation(OutputGroup::Corr, cdb.project_id())
            .unwrap()
    );
}

#[path = "shared_correlation_integration/admission.rs"]
mod admission;
#[path = "shared_correlation_integration/concurrency.rs"]
mod concurrency;
#[path = "shared_correlation_integration/failures.rs"]
mod failures;
#[path = "shared_correlation_integration/wait.rs"]
mod wait;

#[path = "shared_correlation_integration/compat.rs"]
mod compat;
