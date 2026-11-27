use super::*;
use rnaa_storage::{
    fingerprint::StageRequest,
    shared_store::{SharedResultKey, SharedStore},
};
use support::shared_analysis::{WaitChange, assert_producer_wait};
#[test]
fn correlation_producer_wait_retains_no_capacity_and_fences_stale_work() {
    let temp = tempfile::tempdir().unwrap();
    let root = temp.path();
    let store_root = root.join("shared");
    let [(a, adb), (b, bdb)] =
        crate::support::shared_analysis::project_pair(&store_root, ["producer", "consumer"]);
    let [ar, br] = [a.root.clone(), b.root.clone()];
    for dir in [&ar, &br] {
        success(dir, &["normalize"]);
    }
    let args = ["corr", "--adjust", "none", "--out", "edges:topk=5"];
    success(&ar, &args);
    success(&br, &["corr", "--adjust", "none", "--out", "edges:topk=3"]);
    let mut request: StageRequest<Value> =
        serde_json::from_value(manifest(&a, &adb)["parameters"]["request"].clone()).unwrap();
    let shared_key = SharedResultKey::from_request(&request).unwrap();
    request.parameters["output"] = Value::String("edges:topk=7".into());
    let fresh_key = SharedResultKey::from_request(&request).unwrap();
    let fresh_args = ["corr", "--adjust", "none", "--out", "edges:topk=7"];
    let store = SharedStore::open(&store_root).unwrap();
    for (key, args, change) in [
        (&shared_key, args, WaitChange::Cancel),
        (&shared_key, args, WaitChange::Metadata),
        (&shared_key, args, WaitChange::Settings),
        (&fresh_key, fresh_args, WaitChange::Settings),
        (&shared_key, args, WaitChange::None),
    ] {
        assert_producer_wait(&b, &bdb, &store, key, &args, OutputGroup::Corr, change);
    }
}
