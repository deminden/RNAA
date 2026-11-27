use super::*;
use crate::{refs::planning::SourceCopy, test_resources};

#[test]
fn cached_reference_is_bound_to_the_publisher_checksum() -> Result<()> {
    use rnaa_storage::resources::ExecutionResources;
    use sha2::{Digest, Sha256};

    let root = tempfile::tempdir()?;
    let paths = ProjectPaths::new(root.path());
    let mut config = ProjectConfig::default();
    config.resources.pool_root = root.path().join("pool").display().to_string();
    let resources = ExecutionResources::open(
        &config.resources,
        test_resources::owner(root.path().canonicalize()?, "refs", "cached-source", None),
    )?;
    let contents = vec![b'A'; 8 * 1024 * 1024];
    let specification = SourceSpec::remote(
        "http://127.0.0.1:0/reference.fa",
        false,
        Some(hex::encode_upper(md5::Md5::digest(&contents))),
    );
    let path = transfer_path(&paths, &specification, "reference")?;
    fs::create_dir_all(path.parent().unwrap())?;
    fs::write(&path, &contents)?;
    let fence = Fence::never();
    let measurement = rnaa_runtime::metrics::Measurement::start();
    let source = rnaa_storage::manifest::with_uncached_digests(|| {
        acquire_source(
            &specification,
            crate::refs::ArtifactKind::ReferenceCdna,
            &paths,
            &config,
            "reference",
            &resources,
            &fence,
        )
    })?;
    if std::env::var_os("RNAA_METRICS").is_some() {
        println!(
            "reference acquisition {}",
            serde_json::to_string(&measurement.execution())?
        );
    }
    assert_eq!(source.input.bytes, contents.len() as u64);
    assert_eq!(
        source.input.checksum,
        hex::encode(Sha256::digest(&contents))
    );
    assert!(source.execution.is_none());
    fs::write(&path, vec![b'C'; contents.len()])?;
    let error = SourceCopy {
        input: &source.input,
        path: &root.path().join("reference.fa"),
    }
    .parse(&fence, |input| {
        Ok(std::io::copy(input, &mut std::io::sink())?)
    })
    .unwrap_err();
    assert_eq!(
        rnaa_storage::error::condition(&error),
        Some(Condition::InputChanged)
    );
    Ok(())
}

#[test]
fn reference_subjects_own_independent_transfer_caches_and_cleanup_cannot_remove_another_input()
-> Result<()> {
    let root = tempfile::tempdir()?;
    let paths = ProjectPaths::new(root.path());
    let spec = SourceSpec::remote("http://origin/shared.fa", false, None);
    let mut sources = Vec::new();
    for subject in ["reference-A", "reference-B"] {
        let path = transfer_path(&paths, &spec, subject)?;
        fs::create_dir_all(path.parent().unwrap())?;
        fs::write(&path, b"identical source")?;
        sources.push(MaterializedSource {
            input: ManifestArtifact::snapshot("REFERENCE_CDNA", &path)?,
            http: None,
            transfer: Some(path),
            execution: None,
        });
    }
    assert_ne!(sources[0].input.path, sources[1].input.path);
    sources[0].discard_transfer()?;
    assert!(sources[1].input.matches_file()?);
    let copied = root.path().join("generation-source.fa");
    let copy = SourceCopy {
        input: &sources[1].input,
        path: &copied,
    };
    let consume = |input: &mut dyn std::io::Read| Ok(std::io::copy(input, &mut std::io::sink())?);
    copy.parse(&Fence::never(), consume)?;
    let output = copy.witness();
    assert_eq!(output.path, copied.to_string_lossy());
    assert_eq!(output.checksum, sources[1].input.checksum);
    assert!(output.matches_file()?);
    assert_eq!(fs::read(&copied)?, b"identical source");

    fs::write(&sources[1].input.path, b"substituted text")?;
    let error = SourceCopy {
        path: &root.path().join("mismatched.fa"),
        ..copy
    }
    .parse(&Fence::never(), consume)
    .unwrap_err();
    assert_eq!(
        rnaa_storage::error::condition(&error),
        Some(Condition::InputChanged)
    );
    sources[1].discard_transfer()?;
    Ok(())
}
