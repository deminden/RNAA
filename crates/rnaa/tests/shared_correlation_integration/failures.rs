use super::*;
#[test]
fn failed_shared_correlation_publication_preserves_old_results_and_retry_releases_claims() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let store = root.join("shared");
    let ar = root.join("producer");
    let br = root.join("consumer");
    let (_, adb) = project(&ar, &store, "producer");
    let (b, bdb) = project(&br, &store, "consumer");
    for dir in [&ar, &br] {
        success(dir, &["normalize"]);
    }
    let target = ["corr", "--adjust", "none", "--out", "edges:topk=5"];
    success(&ar, &target);
    let producer = head(&adb);
    success(&br, &["corr", "--adjust", "none", "--out", "edges:topk=3"]);
    let previous = head(&bdb);
    let old = b
        .with_generation_heads(&bdb)
        .unwrap()
        .corr_project_dir(bdb.project_id())
        .join("edges_topk.tsv");
    let checksum = compute_sha256(&old).unwrap();
    let connection = rusqlite::Connection::open(bdb.path()).unwrap();
    connection.execute_batch("CREATE TRIGGER reject_shared_correlation BEFORE INSERT ON artifacts WHEN NEW.kind='ADJUSTED_MATRIX' BEGIN SELECT RAISE(ABORT,'injected correlation registration failure'); END;").unwrap();
    let failed = command(&br, &target);
    assert!(!failed.status.success());
    assert_eq!(head(&bdb), previous);
    assert_eq!(compute_sha256(&old).unwrap(), checksum);
    assert_eq!(head(&adb), producer);
    let pool = rnaa_core::resources::ResourcePool::open(&root.join("pool")).unwrap();
    assert!(pool.snapshot().unwrap().reservations.is_empty());
    connection
        .execute_batch("DROP TRIGGER reject_shared_correlation")
        .unwrap();
    success(&br, &target);
    assert_eq!(
        manifest(&b, &bdb)["parameters"]["execution"],
        "shared_result_reuse"
    );
    assert_eq!(
        manifest(&b, &bdb)["parameters"]["shared_result"]["generation"]["generation_id"],
        producer.generation_id
    );
    assert!(
        bdb.verify_generation(OutputGroup::Corr, bdb.project_id())
            .unwrap()
    );
    assert!(pool.snapshot().unwrap().reservations.is_empty());
}

#[test]
fn corrupted_private_source_files_are_not_adopted_and_healthy_history_remains_eligible() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let store = root.join("shared");
    let ar = root.join("a");
    let br = root.join("b");
    let (a, adb) = project(&ar, &store, "producer");
    let (b, bdb) = project(&br, &store, "consumer");
    let args = [
        "corr",
        "--adjust",
        "none",
        "--geneset",
        "topvar:100",
        "--out",
        "edges:topk=5",
    ];
    for dir in [&ar, &br] {
        success(dir, &["normalize"]);
        success(dir, &args);
    }
    let original = head(&adb);
    assert_eq!(
        manifest(&b, &bdb)["parameters"]["execution"],
        "shared_result_reuse"
    );
    let private = b
        .with_generation_heads(&bdb)
        .unwrap()
        .corr_dir
        .join("selected_matrix.h5");
    support::shared_analysis::make_writable(&private);
    fs::write(&private, b"corrupt sealed private matrix").unwrap();
    let cr = root.join("c");
    let (c, cdb) = project(&cr, &store, "third");
    success(&cr, &["normalize"]);
    success(&cr, &args);
    assert_eq!(
        manifest(&c, &cdb)["parameters"]["shared_result"]["generation"]["generation_id"],
        original.generation_id
    );
    let a_paths = a.with_generation_heads(&adb).unwrap();
    let expected = compute_sha256(
        &a_paths
            .corr_project_dir(adb.project_id())
            .join("edges_topk.tsv"),
    )
    .unwrap();
    support::shared_analysis::make_writable(&a_paths.corr_dir.join("selected_matrix.h5"));
    support::shared_analysis::make_writable(
        &c.with_generation_heads(&cdb)
            .unwrap()
            .corr_dir
            .join("selected_matrix.h5"),
    );
    fs::write(
        a_paths.corr_dir.join("selected_matrix.h5"),
        b"corrupt older private matrix",
    )
    .unwrap();
    fs::write(
        c.with_generation_heads(&cdb)
            .unwrap()
            .corr_dir
            .join("selected_matrix.h5"),
        b"corrupt newest private matrix",
    )
    .unwrap();
    let dr = root.join("d");
    let (d, ddb) = project(&dr, &store, "fourth");
    success(&dr, &["normalize"]);
    success(&dr, &args);
    assert_ne!(
        manifest(&d, &ddb)["parameters"]["execution"],
        "shared_result_reuse"
    );
    assert_eq!(
        compute_sha256(
            &d.with_generation_heads(&ddb)
                .unwrap()
                .corr_project_dir(ddb.project_id())
                .join("edges_topk.tsv")
        )
        .unwrap(),
        expected
    );
    assert_eq!(
        fs::read(&private).unwrap(),
        b"corrupt sealed private matrix"
    );
}
