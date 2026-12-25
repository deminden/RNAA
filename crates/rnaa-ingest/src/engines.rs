//! Ingest request provenance.
use rnaa_storage::engines::{KALLISTORS_DEPENDENCIES_SHA256, KALLISTORS_RESULTS};

pub(crate) fn kallistors_identity() -> std::collections::BTreeMap<String, String> {
    [
        ("kallistors", KALLISTORS_RESULTS),
        ("dependency_lock", KALLISTORS_DEPENDENCIES_SHA256),
    ]
    .into_iter()
    .map(|(name, version)| (name.into(), version.into()))
    .collect()
}
