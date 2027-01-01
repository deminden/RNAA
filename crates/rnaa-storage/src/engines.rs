//! Resolved engine identities, generated from the workspace lockfile at build time.
pub const FASTERP: &str = env!("RNAA_FASTERP_VERSION");
pub const KALLISTORS: &str = env!("RNAA_KALLISTORS_VERSION");
pub const RSDESEQ2: &str = env!("RNAA_RSDESEQ2_VERSION");
pub const RSFGSEA: &str = env!("RNAA_RSFGSEA_VERSION");
pub const MINCORR: &str = env!("RNAA_MINCORR_VERSION");
pub const MINCORR_REVISION: &str = env!("RNAA_MINCORR_REVISION");
pub const DEPENDENCY_LOCK_SHA256: &str = env!("RNAA_DEPENDENCY_LOCK_SHA256");
/// The oldest kallistors whose indexes and counts equal those of `KALLISTORS`.
pub const KALLISTORS_RESULTS: &str = env!("RNAA_KALLISTORS_RESULTS_VERSION");
/// The oldest kallistors that draws the bootstrap samples of `KALLISTORS`; identifies them.
pub const KALLISTORS_DRAWS: &str = env!("RNAA_KALLISTORS_DRAWS_VERSION");
/// Whether this kallistors gives the results of `KALLISTORS_RESULTS`.
pub fn has_kallistors_results(version: &str) -> bool {
    env!("RNAA_KALLISTORS_EQUAL_VERSIONS")
        .split_whitespace()
        .any(|equal| equal == version)
}
/// `KALLISTORS_RESULTS` with the locked dependencies; identifies references and
/// counts.
pub const KALLISTORS_DEPENDENCIES_SHA256: &str = env!("RNAA_KALLISTORS_DEPENDENCIES_SHA256");
/// fasterp with its locked dependencies; identifies trimmed reads.
pub const FASTERP_DEPENDENCIES_SHA256: &str = env!("RNAA_FASTERP_DEPENDENCIES_SHA256");

#[cfg(test)]
#[path = "../build_support/lock.rs"]
mod lock;

#[cfg(test)]
mod tests {
    use super::lock::{dependency_digest, locked_packages};

    /// Every change of a dependency, also of a build tool, gives other digests, and then RNAA
    /// counts all runs again. If the results are the same, name the digests under
    /// `same-results` in `Cargo.toml`; if they are not, change them here.
    #[test]
    fn new_dependencies_do_not_make_counts_outdated_unnoticed() {
        let digests = [
            super::KALLISTORS_DEPENDENCIES_SHA256,
            super::FASTERP_DEPENDENCIES_SHA256,
        ];
        let known = [
            "91f12f7746750b9a2e941cab8e7c769cbd06a143394a196cbafaefa5e18dc212",
            "43a10c531ecb4ac7bcdd0284e7ce94391e2ef6122745853c6870d8588dceebe6",
        ];
        assert_eq!(digests, known);
    }

    #[test]
    fn counts_of_every_release_with_equal_results_stay_valid() {
        for version in [
            "0.8.1",
            "0.9.0",
            super::KALLISTORS_DRAWS,
            super::KALLISTORS,
            super::KALLISTORS_RESULTS,
        ] {
            assert!(super::has_kallistors_results(version), "{version}");
        }
        assert!(!super::has_kallistors_results("0.7.1"));
    }

    const LOCK: &str = r#"
[[package]]
name = "engine"
version = "1.0.0"
source = "registry"
checksum = "aa"
dependencies = ["math 2.0.0"]

[[package]]
name = "math"
version = "1.0.0"
source = "registry"
checksum = "bb"

[[package]]
name = "math"
version = "2.0.0"
source = "registry"
checksum = "cc"
dependencies = ["engine"]

[[package]]
name = "rnaa"
version = "0.6.1"
dependencies = ["engine", "math 1.0.0"]
"#;

    fn digest(lock: &str) -> Option<String> {
        dependency_digest(&locked_packages(lock.as_bytes()), "engine", "1.0.0")
    }

    #[test]
    fn only_an_engine_and_its_dependencies_change_its_digest() {
        let original = digest(LOCK).unwrap();
        // A new RNAA release and an unrelated dependency update.
        assert_eq!(digest(&LOCK.replace("0.6.1", "0.6.2")).unwrap(), original);
        assert_eq!(digest(&LOCK.replace("\"bb\"", "\"dd\"")).unwrap(), original);
        // The engine itself and a dependency it uses.
        assert_ne!(digest(&LOCK.replace("\"aa\"", "\"dd\"")).unwrap(), original);
        assert_ne!(digest(&LOCK.replace("\"cc\"", "\"dd\"")).unwrap(), original);
        assert_ne!(digest(&LOCK.replace("2.0.0", "2.0.1")).unwrap(), original);
        assert_eq!(digest(&LOCK.replace("1.0.0", "1.0.1")), None);
    }
}
