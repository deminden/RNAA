//! Ingest request provenance.
use rnaa_storage::engines::{DEPENDENCY_LOCK_SHA256, KALLISTORS};

pub(crate) fn kallistors_identity() -> std::collections::BTreeMap<String, String> {
    [
        ("kallistors", KALLISTORS),
        ("dependency_lock", DEPENDENCY_LOCK_SHA256),
    ]
    .into_iter()
    .map(|(name, version)| (name.into(), version.into()))
    .collect()
}
