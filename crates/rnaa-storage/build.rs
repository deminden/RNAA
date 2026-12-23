//! Records the scientific engine versions and the dependency lockfile digest.
//!
//! The engines are pinned with exact requirements in the workspace manifest
//! and listed in `[package.metadata.rnaa.engines]` of this crate, so their
//! versions are known even where no lockfile is reachable (a build of the
//! published crate in a temporary target directory). Workspace and
//! source-archive builds read the workspace `Cargo.lock`, which also fixes the
//! digest used in scientific cache requests, and fail if the recorded engines
//! disagree with it.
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
    match find_lockfile(&manifest_dir) {
        Some((path, bytes)) => {
            println!("cargo:rerun-if-changed={}", path.display());
            let packages = locked_packages(&bytes);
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
    println!("cargo:rustc-env=RNAA_MINCORR_REVISION={mincorr_revision}");
}

fn field<'a>(entry: &'a toml::Value, key: &str) -> Option<&'a str> {
    entry.get(key)?.as_str()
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

fn locked_packages(bytes: &[u8]) -> Vec<toml::Value> {
    std::str::from_utf8(bytes)
        .ok()
        .and_then(|text| toml::from_str::<toml::Value>(text).ok())
        .and_then(|document| document.get("package")?.as_array().cloned())
        .unwrap_or_default()
}
