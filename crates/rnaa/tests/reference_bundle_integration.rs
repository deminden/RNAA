//! One prepared reference for several projects.
#![cfg(unix)]
use crate::local_fastq_integration::{empty, mates, project, results, transcripts};
use crate::support::commands::{command, success};
use crate::support::project::{configure_project, temporary_project};
use rnaa_storage::{Database, ProjectPaths, generations::OutputGroup};
use std::{fs, path::Path};

fn count(paths: &ProjectPaths, db: &Database, reads: &[std::path::PathBuf; 2]) -> [String; 2] {
    let [first, second] = reads.each_ref().map(|path| path.to_str().unwrap());
    let root = &paths.root;
    success(
        root,
        &[
            "add", "--fastq", first, second, "--run", "RUN1", "--sample", "S1",
        ],
    );
    success(root, &["resolve"]);
    success(root, &["quant", "--preprocess"]);
    results(paths, db, "RUN1")
}

fn index(db: &Database) -> String {
    db.selected_reference().unwrap().unwrap().index.checksum
}

fn import(root: &Path, bundle: &Path) -> std::process::Output {
    command(root, &["refs", "import", bundle.to_str().unwrap()])
}

#[test]
fn an_imported_reference_gives_the_same_index_and_counts_without_building_it() {
    let shared = tempfile::tempdir().unwrap();
    let reads = ["R1.fastq.gz", "R2.fastq.gz"].map(|name| shared.path().join(name));
    for (path, bytes) in reads.iter().zip(mates(&transcripts())) {
        fs::write(path, bytes).unwrap();
    }
    let bundle = shared.path().join("reference");
    let directory = bundle.to_str().unwrap();
    let (first, paths, db) = project(empty);
    let output = command(first.path(), &["refs", "export", directory]);
    assert!(!output.status.success(), "exported a missing reference");
    let expected = count(&paths, &db, &reads);
    success(first.path(), &["refs", "export", directory]);
    let output = command(first.path(), &["refs", "export", directory]);
    assert!(!output.status.success(), "overwrote an exported reference");
    let expected_index = index(&db);

    let (second, paths, db) = temporary_project(empty);
    configure_project(&paths, &db, |config| {
        config.quant.unique_counts = true;
        config.quant.worker_budget = 1;
        config.resources.memory_mb = 1024;
        config.resources.disk_headroom_mb = 0;
    });
    let text = fs::read_to_string(&paths.config_path).unwrap();
    fs::write(&paths.config_path, format!("# my notes\n{text}")).unwrap();
    let output = import(second.path(), &bundle);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "{stderr}");
    let stdout = String::from_utf8_lossy(&output.stdout);
    assert!(stdout.contains("setting\trefs.custom_cdna = "), "{stdout}");
    let saved = fs::read_to_string(&paths.config_path).unwrap();
    assert!(saved.starts_with("# my notes\n"), "{saved}");
    assert_eq!(index(&db), expected_index);
    assert_eq!(count(&paths, &db, &reads), expected);
    // Counting used the imported reference, and importing again changes nothing.
    success(second.path(), &["refs", "import", directory]);
    let references = db.generation_heads_for_group(OutputGroup::Refs).unwrap();
    assert_eq!(references.len(), 1);
    assert!(db.verify_generation_head(&references[0]).unwrap());

    // Another project will do as well, and its files need no second copy.
    let (third, _, db) = temporary_project(empty);
    let output = import(third.path(), first.path());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "{stderr}");
    assert_eq!(index(&db), expected_index);
    #[cfg(target_os = "linux")]
    {
        use std::os::unix::fs::MetadataExt;
        let file = db.selected_reference().unwrap().unwrap().index;
        let links = fs::metadata(file.path()).unwrap().nlink();
        let exported = fs::metadata(bundle.join("kallisto.index")).unwrap();
        // The file system of the test may share blocks in another way.
        assert!(links == 1 || links >= 3 && exported.nlink() == links);
    }
}

#[test]
fn a_damaged_or_foreign_reference_is_refused_before_the_project_changes() {
    let shared = tempfile::tempdir().unwrap();
    let bundle = shared.path().join("reference");
    let (first, _, _) = project(empty);
    success(first.path(), &["refs", "prepare"]);
    success(first.path(), &["refs", "export", bundle.to_str().unwrap()]);
    let document = bundle.join("reference.json");
    let index = bundle.join("kallisto.index");
    let original = [&document, &index].map(|path| fs::read(path).unwrap());
    let restore = || {
        for (path, bytes) in [&document, &index].into_iter().zip(&original) {
            crate::support::shared_analysis::overwrite(path, bytes);
        }
    };
    let (project, paths, db) = temporary_project(empty);
    let config = fs::read(&paths.config_path).unwrap();
    let refused = |reason: &str| {
        let output = import(project.path(), &bundle);
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(
            !output.status.success() && stderr.contains(reason),
            "{stderr}"
        );
        assert!(db.selected_reference().unwrap().is_none());
    };
    let mut damaged = original[1].clone();
    let middle = damaged.len() / 2;
    damaged[middle] ^= 1;
    crate::support::shared_analysis::overwrite(&index, damaged);
    refused("differs from the exported file");
    restore();
    fs::remove_file(&document).unwrap();
    refused("not a complete reference");
    assert_eq!(fs::read(&paths.config_path).unwrap(), config);
    let mut other: serde_json::Value = serde_json::from_slice(&original[0]).unwrap();
    other["request_sha256"] = "0".repeat(64).into();
    other["kallistors_version"] = "0.1.0".into();
    fs::write(&document, serde_json::to_vec(&other).unwrap()).unwrap();
    refused("with kallistors 0.1.0");
}
