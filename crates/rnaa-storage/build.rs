//! Records the scientific engine versions and the dependency lockfile digest.
//!
//! The engines are pinned with exact requirements in the workspace manifest
//! and listed in `[package.metadata.rnaa.engines]` of this crate, so their
//! versions are known even where no lockfile is reachable (a build of the
//! published crate in a temporary target directory). Workspace and
//! source-archive builds read the workspace `Cargo.lock`, which also fixes the
//! digest used in scientific cache requests, and fail if the recorded engines
//! disagree with it.
//!
//! Trimming, references and quantification record a narrower digest: their own
//! engine with its dependencies. An RNAA release that leaves those alone keeps
//! the counts of existing projects.
#[path = "build_support/lock.rs"]
mod lock;
use lock::{dependency_digest, field, locked_packages};
use sha2::{Digest, Sha256};
use std::{
    env, fs,
    path::{Path, PathBuf},
};

/// Engine crate and the environment variable that carries its version.
const ENGINES: [(&str, &str); 5] = [
    ("fasterp", "RNAA_FASTERP_VERSION"),
    ("kallistors", "RNAA_KALLISTORS_VERSION"),
    ("rsdeseq2", "RNAA_RSDESEQ2_VERSION"),
    ("rsfgsea", "RNAA_RSFGSEA_VERSION"),
    ("mincorr", "RNAA_MINCORR_VERSION"),
];

/// Engines whose results are kept until they or their dependencies change.
const INGEST_ENGINES: [(&str, &str); 2] = [
    ("fasterp", "RNAA_FASTERP_DEPENDENCIES_SHA256"),
    ("kallistors", "RNAA_KALLISTORS_DEPENDENCIES_SHA256"),
];

fn main() {
    let manifest_dir =
        PathBuf::from(env::var("CARGO_MANIFEST_DIR").expect("Cargo sets CARGO_MANIFEST_DIR"));
    let manifest_path = manifest_dir.join("Cargo.toml");
    println!("cargo:rerun-if-changed={}", manifest_path.display());
    let manifest: toml::Value =
        toml::from_str(&fs::read_to_string(&manifest_path).expect("readable Cargo.toml"))
            .expect("Cargo.toml is valid TOML");
    let table = manifest
        .get("package")
        .and_then(|package| package.get("metadata"))
        .and_then(|metadata| metadata.get("rnaa"))
        .and_then(|rnaa| rnaa.get("engines"))
        .and_then(toml::Value::as_table)
        .expect("[package.metadata.rnaa.engines] lists the engine versions");
    let recorded = |key: &str| {
        table
            .get(key)
            .and_then(toml::Value::as_str)
            .unwrap_or_else(|| panic!("[package.metadata.rnaa.engines] needs `{key}`"))
            .to_owned()
    };

    let mut mincorr_revision = recorded("mincorr-revision");
    println!("cargo:rerun-if-changed=build_support/lock.rs");
    let mut packages = Vec::new();
    match find_lockfile(&manifest_dir) {
        Some((path, bytes)) => {
            println!("cargo:rerun-if-changed={}", path.display());
            packages = locked_packages(&bytes);
            for (engine, _) in ENGINES {
                let version = recorded(engine);
                let locked: Vec<_> = packages
                    .iter()
                    .filter(|entry| field(entry, "name") == Some(engine))
                    .collect();
                // An engine absent from the lockfile is not part of this build.
                if locked.is_empty() {
                    continue;
                }
                let entry = locked
                    .into_iter()
                    .find(|entry| field(entry, "version") == Some(&version))
                    .unwrap_or_else(|| {
                        panic!(
                            "{} does not lock {engine} {version}; update [package.metadata.rnaa.engines] \
                             in crates/rnaa-storage/Cargo.toml together with the workspace pin",
                            path.display()
                        )
                    });
                if engine == "mincorr"
                    && let Some((_, revision)) = field(entry, "source")
                        .and_then(|source| source.strip_prefix("git+")?.rsplit_once('#'))
                {
                    mincorr_revision = revision.to_owned();
                }
            }
            let digest = hex::encode(Sha256::digest(&bytes));
            println!("cargo:rustc-env=RNAA_DEPENDENCY_LOCK_SHA256={digest}");
        }
        None => {
            // Without a lockfile the transitive versions are unknown. A digest
            // that names this release keeps such builds apart from locked ones.
            println!(
                "cargo:warning=no Cargo.lock locking rnaa-storage was found; recording an unlocked build"
            );
            let label = format!(
                "rnaa-storage {} without a lockfile",
                env::var("CARGO_PKG_VERSION").unwrap_or_default()
            );
            println!(
                "cargo:rustc-env=RNAA_DEPENDENCY_LOCK_SHA256={}",
                hex::encode(Sha256::digest(label))
            );
        }
    }
    for (engine, variable) in ENGINES {
        println!("cargo:rustc-env={variable}={}", recorded(engine));
    }
    // A kallistors release with the same results keeps the identity of the one
    // that first had them, so that references and counts stay valid.
    let results = recorded("kallistors-results");
    let kallistors = recorded("kallistors");
    for entry in &mut packages {
        if field(entry, "name") == Some("kallistors")
            && field(entry, "version") == Some(&kallistors)
            && let Some(entry) = entry.as_table_mut()
        {
            let checksum = recorded("kallistors-results-checksum");
            entry.insert("version".into(), results.clone().into());
            entry.insert("checksum".into(), checksum.into());
        }
    }
    println!("cargo:rustc-env=RNAA_KALLISTORS_RESULTS_VERSION={results}");
    println!(
        "cargo:rustc-env=RNAA_KALLISTORS_DRAWS_VERSION={}",
        recorded("kallistors-draws")
    );
    let between = recorded("kallistors-between");
    println!("cargo:rustc-env=RNAA_KALLISTORS_EQUAL_VERSIONS={results} {between} {kallistors}");
    for (engine, variable) in INGEST_ENGINES {
        let version = if engine == "kallistors" {
            results.clone()
        } else {
            recorded(engine)
        };
        // Unlocked builds name the engine version alone, so that they keep
        // their counts across RNAA releases but never share them with locked
        // builds.
        let digest = dependency_digest(&packages, engine, &version).unwrap_or_else(|| {
            hex::encode(Sha256::digest(format!(
                "{engine} {version} without a lockfile"
            )))
        });
        // Dependencies that were checked to give the same results as earlier ones
        // take the digest of those, so that references and counts stay valid.
        let digest = table
            .get("same-results")
            .and_then(|known| known.get(&digest)?.as_str())
            .map_or(digest.as_str(), |earlier| earlier);
        println!("cargo:rustc-env={variable}={digest}");
    }
    println!("cargo:rustc-env=RNAA_MINCORR_REVISION={mincorr_revision}");
}

/// The nearest `Cargo.lock` above this crate or the build output directory
/// that locks this exact package.
fn find_lockfile(manifest_dir: &Path) -> Option<(PathBuf, Vec<u8>)> {
    let version = env::var("CARGO_PKG_VERSION").ok()?;
    let out_dir = env::var_os("OUT_DIR").map(PathBuf::from);
    std::iter::once(manifest_dir.to_path_buf())
        .chain(out_dir)
        .flat_map(|start| {
            start
                .ancestors()
                .map(|dir| dir.join("Cargo.lock"))
                .collect::<Vec<_>>()
        })
        .find_map(|path| {
            let bytes = fs::read(&path).ok()?;
            locked_packages(&bytes)
                .iter()
                .any(|entry| {
                    field(entry, "name") == Some("rnaa-storage")
                        && field(entry, "version") == Some(&version)
                })
                .then_some((path, bytes))
        })
}
