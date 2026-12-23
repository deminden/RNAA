//! Ingest request provenance.
use rnaa_storage::engines::{KALLISTORS, KALLISTORS_DEPENDENCIES_SHA256};

pub(crate) fn kallistors_identity() -> std::collections::BTreeMap<String, String> {
    [
        ("kallistors", KALLISTORS),
        ("dependency_lock", KALLISTORS_DEPENDENCIES_SHA256),
    ]
    .into_iter()
    .map(|(name, version)| (name.into(), version.into()))
    .collect()
}
