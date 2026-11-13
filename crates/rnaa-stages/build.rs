use sha2::{Digest, Sha256};
use std::{env, fs, path::Path};

fn main() {
    let manifest = env::var("CARGO_MANIFEST_DIR").expect("Cargo supplies the manifest directory");
    let lock = Path::new(&manifest).join("../../Cargo.lock");
    println!("cargo:rerun-if-changed={}", lock.display());
    let bytes = fs::read(&lock).expect("the workspace lockfile must be available");
    let digest = hex::encode(Sha256::digest(&bytes));
    converter_build_identity(
        Path::new(&manifest).parent().unwrap().parent().unwrap(),
        &bytes,
    );
    println!("cargo:rustc-env=RNAA_DEPENDENCY_LOCK_SHA256={digest}");
    let document: toml::Value =
        toml::from_str(std::str::from_utf8(&bytes).expect("Cargo.lock is UTF-8"))
            .expect("Cargo.lock is valid TOML");
    let packages = document["package"].as_array().expect("lockfile packages");
    for (package, variable) in [
        ("kallistors", "RNAA_KALLISTORS_VERSION"),
        ("rsdeseq2", "RNAA_RSDESEQ2_VERSION"),
        ("rsfgsea", "RNAA_RSFGSEA_VERSION"),
        ("mincorr", "RNAA_MINCORR_VERSION"),
    ] {
        let matches: Vec<_> = packages
            .iter()
            .filter(|entry| entry["name"].as_str() == Some(package))
            .collect();
        assert_eq!(matches.len(), 1, "expected one locked {package} engine");
        let entry = matches[0];
        let version = entry["version"].as_str().expect("engine version");
        println!("cargo:rustc-env={variable}={version}");
        if package == "mincorr" {
            let source = entry["source"].as_str().expect("mincorr Git source");
            let (_, revision) = source.rsplit_once('#').expect("locked Git revision");
            println!("cargo:rustc-env=RNAA_MINCORR_REVISION={revision}");
        }
    }
}

// Bind retained encodings to the sources and compilation settings actually used
// by this build. An installed executable path can be replaced during an upgrade;
// its later on-disk hash alone is therefore insufficient implementation identity.
fn converter_build_identity(root: &Path, lock: &[u8]) {
    fn sources(path: &Path, files: &mut Vec<std::path::PathBuf>) {
        let metadata = fs::symlink_metadata(path).expect("converter source metadata");
        assert!(
            !metadata.file_type().is_symlink(),
            "converter sources must not traverse symlinks"
        );
        if metadata.is_dir() {
            println!("cargo:rerun-if-changed={}", path.display());
            for entry in fs::read_dir(path).expect("converter source directory") {
                sources(&entry.expect("converter source entry").path(), files);
            }
        } else if path.extension().is_some_and(|s| s == "rs") {
            files.push(path.into());
        }
    }
    fn framed(hash: &mut Sha256, bytes: &[u8]) {
        hash.update((bytes.len() as u64).to_le_bytes());
        hash.update(bytes);
    }
    let mut hash = Sha256::new();
    framed(&mut hash, b"rnaa-retained-converter-build-v1");
    framed(&mut hash, lock);
    let mut files = Vec::new();
    files.push(root.join("Cargo.toml"));
    for name in ["rnaa", "rnaa-core", "rnaa-formats", "rnaa-stages"] {
        let directory = root.join("crates").join(name);
        sources(&directory.join("src"), &mut files);
        files.push(directory.join("Cargo.toml"));
        if directory.join("build.rs").exists() {
            files.push(directory.join("build.rs"));
        }
    }
    sources(&root.join("vendor/fasterp/src"), &mut files);
    files.push(root.join("vendor/fasterp/Cargo.toml"));
    files.sort();
    for path in files {
        println!("cargo:rerun-if-changed={}", path.display());
        let relative = path
            .strip_prefix(root)
            .expect("converter source is inside workspace");
        framed(
            &mut hash,
            relative.to_str().expect("UTF-8 source path").as_bytes(),
        );
        framed(&mut hash, &fs::read(&path).expect("converter source bytes"));
    }
    let compiler = std::process::Command::new(env::var_os("RUSTC").expect("Cargo supplies rustc"))
        .args(["--version", "--verbose"])
        .output()
        .expect("rustc build identity");
    assert!(
        compiler.status.success(),
        "rustc build identity command failed"
    );
    framed(&mut hash, &compiler.stdout);
    for key in [
        "TARGET",
        "HOST",
        "OPT_LEVEL",
        "DEBUG",
        "PROFILE",
        "CARGO_ENCODED_RUSTFLAGS",
        "CARGO_CFG_TARGET_FEATURE",
    ] {
        println!("cargo:rerun-if-env-changed={key}");
        framed(&mut hash, key.as_bytes());
        framed(&mut hash, env::var(key).unwrap_or_default().as_bytes());
    }
    println!(
        "cargo:rustc-env=RNAA_RETAINED_CONVERTER_BUILD_SHA256={}",
        hex::encode(hash.finalize())
    );
}
