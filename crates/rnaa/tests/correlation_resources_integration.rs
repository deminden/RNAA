//! Resource failures preserve the previous published correlation generation.
use crate::support;
use crate::support::catalog::project_head;
use crate::support::commands::fails_with_condition;
use crate::support::project::edit_project_config;
use rnaa_storage::error::Condition;
use rnaa_storage::{
    generations::OutputGroup,
    util::{Sha256, file_checksum},
};
use support::native::success;

#[test]
fn resource_rejection_preserves_head_and_allocation_changes_reuse_history() {
    let (root, paths, db) = crate::support::native::temporary_project();
    success(root.path(), &crate::support::worker::DESEQ2_B_VS_A);
    success(
        root.path(),
        &crate::support::commands::corr_unadjusted("topvar:100", "edges:topk=5"),
    );
    support::native::configure_current_correlation(&paths, &db);
    let head = project_head(&db, OutputGroup::Corr);
    let published = head.paths(&paths).unwrap();
    let output = published
        .corr_project_dir(db.project_id())
        .join("edges_topk.h5");
    let hash = file_checksum::<Sha256>(&output).unwrap();
    edit_project_config(&paths, |config| {
        config.corr.max_output_mb = 1;
        config.corr.block_rows = 7;
        config.corr.threads = 2;
    });
    fails_with_condition(
        root.path(),
        &["corr", "--out", "dense"],
        Condition::ResourceRefused,
    );
    assert_eq!(project_head(&db, OutputGroup::Corr), head);
    assert_eq!(file_checksum::<Sha256>(&output).unwrap(), hash);
    success(root.path(), &["corr", "--out", "edges:topk=5"]);
    assert_eq!(project_head(&db, OutputGroup::Corr), head);
    assert_eq!(file_checksum::<Sha256>(&output).unwrap(), hash);
    let manifest: serde_json::Value =
        crate::support::tables::read_json(published.manifest_path("corr", db.project_id()));
    assert_eq!(
        manifest["parameters"]["limits"]["block_rows"], 256,
        "historical producer allocation is immutable"
    );
}
