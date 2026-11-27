use super::*;
use rnaa_storage::shared_store::{SharedResultKey, SharedStore};
use std::time::Duration;

#[test]
fn failed_shared_publication_preserves_old_heads_and_retry_releases_all_claims() {
    let (_root, shared, [(a, first), (b, second)]) = prepare_pair();
    quantify(&a, "180");
    let original = head(&first);
    let previous = head(&second);
    let conn = rusqlite::Connection::open(second.path()).unwrap();
    conn.execute_batch("CREATE TRIGGER reject_shared_result BEFORE INSERT ON artifacts WHEN NEW.kind='ABUNDANCE_H5' BEGIN SELECT RAISE(ABORT,'injected shared result registration failure'); END;").unwrap();
    assert!(
        !command(&b, &["quant", "--single-fragment-length", "180"])
            .status
            .success()
    );
    assert_eq!(head(&second), previous);
    assert!(second.verify_generation_head(&previous).unwrap());
    assert_eq!(head(&first), original);
    assert_empty_pool(&shared.join("pool"));
    conn.execute_batch("DROP TRIGGER reject_shared_result")
        .unwrap();
    quantify(&b, "180");
    assert_eq!(
        manifest(&second).parameters["execution"],
        "shared_result_reuse"
    );
    assert!(second.verify_generation_head(&head(&second)).unwrap());
    let store = SharedStore::open(&shared).unwrap();
    assert!(
        store
            .gc(rnaa_storage::shared_store::GcOptions {
                apply: true,
                purge_expired: false,
                trash_days: 7
            })
            .unwrap()
            .errors
            .is_empty()
    );
}

#[test]
fn cancelled_cli_request_wait_holds_no_capacity_and_preserves_the_old_result() {
    let (_root, shared, [(a, first), (b, second)]) = prepare_pair();
    quantify(&a, "180");
    let original = head(&first);
    let previous = head(&second);
    let request = first
        .scientific_request(&original.request_sha256)
        .unwrap()
        .unwrap();
    let store = SharedStore::open(&shared).unwrap();
    let held = store
        .claim_result_key(
            OutputGroup::Quant,
            &SharedResultKey::from_request(&request).unwrap(),
            &first,
            Duration::ZERO,
            &rnaa_storage::Fence::never(),
            None,
        )
        .unwrap();
    let (mut worker, attempt) = crate::support::shared_analysis::start_shared_request_wait(
        &second,
        &b,
        "quant",
        &original.request_sha256,
        commands::root_command(&b).args(["quant", "--single-fragment-length", "180"]),
    );
    let pool = shared.join("pool");
    assert_empty_pool(&pool);
    assert!(second.cancel_job(&attempt).unwrap());
    assert!(
        !worker
            .wait_exit_with(Duration::from_secs(5), || {
                fs::read_to_string(b.join("worker.stderr")).unwrap_or_default()
            })
            .success()
    );
    assert_eq!(head(&second), previous);
    assert_empty_pool(&pool);
    drop(held);
    quantify(&b, "180");
    assert_eq!(
        manifest(&second).parameters["execution"],
        "shared_result_reuse"
    );
    assert!(second.verify_generation_head(&head(&second)).unwrap());
}
