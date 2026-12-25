//! Module report limits, resource-only reuse and failed admission through the CLI.
use crate::support;
use crate::support::catalog::project_head;
use crate::support::commands::fails_with_condition;
use crate::support::project::edit_project_config;
use rnaa_storage::error::Condition;
use rnaa_storage::{
    Database, ProjectPaths,
    generations::OutputGroup,
    util::{Sha256, file_checksum},
};
use std::{fs, path::Path};
use support::native::{setup, success};

fn prepare(root: &Path) -> (ProjectPaths, Database, Vec<String>) {
    let (paths, db) = setup(root);
    success(root, &crate::support::worker::DESEQ2_B_VS_A);
    let selection = root.join("genes.txt");
    crate::support::native::write_gene_list(&selection, 0..100);
    let gmt = root.join("pathways.gmt");
    fs::write(&gmt, crate::support::native::synthetic_pathways(50)).unwrap();
    let args = vec![
        "corr".into(),
        "--method".into(),
        "pearson".into(),
        "--adjust".into(),
        "none".into(),
        "--geneset".into(),
        format!("genes:{}", selection.display()),
        "--out".into(),
        "edges:topk=5".into(),
        "--module-gmt".into(),
        gmt.display().to_string(),
        "--module-min-size".into(),
        "2".into(),
        "--fgsea-permutations".into(),
        "100".into(),
    ];
    (paths, db, args)
}
fn with_top<'a>(args: &'a [String], top: &'a str) -> Vec<&'a str> {
    args.iter()
        .map(String::as_str)
        .chain(["--module-top", top])
        .collect()
}

#[test]
fn report_limits_change_the_report_and_preserve_full_scores_and_resource_only_reuse() {
    let root = tempfile::tempdir().unwrap();
    let (paths, db, base) = prepare(root.path());
    success(root.path(), &with_top(&base, "1"));
    let first = project_head(&db, OutputGroup::Corr);
    let first_paths = first.paths(&paths).unwrap();
    let network_manifest: serde_json::Value =
        crate::support::tables::read_json(first_paths.manifest_path("corr", db.project_id()));
    assert_eq!(
        network_manifest["parameters"]["method"], "pearson",
        "module options must not override the selected ordinary network method"
    );
    let directory = first_paths.corr_project_dir(db.project_id());
    let scores = file_checksum::<Sha256>(&directory.join("module_eigengenes.tsv")).unwrap();
    let members = file_checksum::<Sha256>(&directory.join("module_membership.tsv")).unwrap();
    assert!(
        fs::read_to_string(directory.join("module_membership.tsv"))
            .unwrap()
            .lines()
            .count()
            > fs::read_to_string(directory.join("modules_top_genes.tsv"))
                .unwrap()
                .lines()
                .count()
    );
    let args = with_top(&base, "3");
    success(root.path(), &args);
    let second = project_head(&db, OutputGroup::Corr);
    assert_ne!(first.generation_id, second.generation_id);
    let selected = second
        .paths(&paths)
        .unwrap()
        .corr_project_dir(db.project_id());
    assert_eq!(
        file_checksum::<Sha256>(&selected.join("module_eigengenes.tsv")).unwrap(),
        scores
    );
    assert_eq!(
        file_checksum::<Sha256>(&selected.join("module_membership.tsv")).unwrap(),
        members
    );
    edit_project_config(&paths, |config| {
        config.corr.block_rows = 7;
        config.corr.threads = 2;
    });
    success(root.path(), &args);
    assert_eq!(
        project_head(&db, OutputGroup::Corr).generation_id,
        second.generation_id
    );
    let manifest: serde_json::Value =
        crate::support::tables::read_json(selected.join("module_fgsea_manifest.json"));
    assert_eq!(manifest["parameters"]["limits"]["block_rows"], 256);
    assert_eq!(manifest["parameters"]["algorithm_version"], 5);
    assert_eq!(manifest["parameters"]["preranked_test"], "fgsea_multilevel");
    assert_eq!(
        manifest["parameters"]["method"], "spearman",
        "module construction has its own declared method"
    );
    // The other enrichment method is another result of the same modules.
    let simple = [args.as_slice(), &["--fgsea-simple"]].concat();
    success(root.path(), &simple);
    let third = project_head(&db, OutputGroup::Corr);
    assert_ne!(third.generation_id, second.generation_id);
    let selected = third
        .paths(&paths)
        .unwrap()
        .corr_project_dir(db.project_id());
    let manifest: serde_json::Value =
        crate::support::tables::read_json(selected.join("module_fgsea_manifest.json"));
    assert_eq!(manifest["parameters"]["preranked_test"], "fgsea_simple");
    assert_eq!(
        file_checksum::<Sha256>(&selected.join("module_membership.tsv")).unwrap(),
        members
    );
}

#[test]
fn bad_pathways_and_module_resource_limits_preserve_the_published_generation() {
    let root = tempfile::tempdir().unwrap();
    let (paths, db, base) = prepare(root.path());
    let args = with_top(&base, "1");
    success(root.path(), &args);
    let head = project_head(&db, OutputGroup::Corr);
    let directory = head
        .paths(&paths)
        .unwrap()
        .corr_project_dir(db.project_id());
    let eigengenes = directory.join("module_eigengenes.tsv");
    let hash = file_checksum::<Sha256>(&eigengenes).unwrap();
    let assert_unchanged = || {
        assert_eq!(project_head(&db, OutputGroup::Corr), head);
        assert_eq!(file_checksum::<Sha256>(&eigengenes).unwrap(), hash);
    };
    let gmt = root.path().join("pathways.gmt");
    let original = fs::read(&gmt).unwrap();
    fs::write(&gmt, "DUP\tx\tG0000\tG0001\nDUP\tx\tG0002\tG0003\n").unwrap();
    fails_with_condition(root.path(), &args, Condition::InvalidInput);
    assert_unchanged();
    fs::write(gmt, original).unwrap();
    edit_project_config(&paths, |config| config.corr.max_output_mb = 1);
    fails_with_condition(
        root.path(),
        &with_top(&base, "2"),
        Condition::ResourceRefused,
    );
    assert_unchanged();
}
