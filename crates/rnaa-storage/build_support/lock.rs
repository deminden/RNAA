//! Reading `Cargo.lock`, shared by the build script and its tests.
use sha2::{Digest, Sha256};
use std::collections::BTreeSet;

pub fn field<'a>(entry: &'a toml::Value, key: &str) -> Option<&'a str> {
    entry.get(key)?.as_str()
}

pub fn locked_packages(bytes: &[u8]) -> Vec<toml::Value> {
    std::str::from_utf8(bytes)
        .ok()
        .and_then(|text| toml::from_str::<toml::Value>(text).ok())
        .and_then(|document| document.get("package")?.as_array().cloned())
        .unwrap_or_default()
}

/// Digest of one locked package and everything it depends on. Other packages
/// in the lockfile, including the workspace's own versions, do not affect it.
pub fn dependency_digest(packages: &[toml::Value], name: &str, version: &str) -> Option<String> {
    let position = |name: &str, version: Option<&str>| {
        packages.iter().position(|entry| {
            field(entry, "name") == Some(name)
                && version.is_none_or(|version| field(entry, "version") == Some(version))
        })
    };
    let mut pending = vec![position(name, Some(version))?];
    let mut seen = BTreeSet::new();
    let mut lines = BTreeSet::new();
    while let Some(index) = pending.pop() {
        if !seen.insert(index) {
            continue;
        }
        let entry = &packages[index];
        lines.insert(
            ["name", "version", "source", "checksum"]
                .map(|key| field(entry, key).unwrap_or("-"))
                .join(" "),
        );
        let dependencies = entry.get("dependencies").and_then(toml::Value::as_array);
        for dependency in dependencies.into_iter().flatten() {
            // `name`, or `name version` when several versions are locked.
            let mut words = dependency.as_str()?.split(' ');
            pending.push(position(words.next()?, words.next())?);
        }
    }
    let mut digest = Sha256::new();
    for line in lines {
        digest.update(line);
        digest.update("\n");
    }
    Some(hex::encode(digest.finalize()))
}
