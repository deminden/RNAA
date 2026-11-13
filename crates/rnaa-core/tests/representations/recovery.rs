//! Storage tests use labelled controlled bytes, not a scientific/HDF5 oracle.
use super::{storage_support::*, support::*};
use anyhow::{Result, bail};
use rnaa_core::{Database, ProjectConfig};
use std::{fs, path::Path};

#[test]
fn interrupted_prefix_recovers_but_changed_prefix_and_unknown_links_are_preserved() -> Result<()> {
    let root = tempfile::tempdir()?;
    let db = Database::create(root.path(), &ProjectConfig::default())?;
    let head = publish(&db)?;
    let bytes = vec![b'x'; 256 * 1024 + 11];
    let receipt = fixture_candidate(&db, &head, &bytes)?;
    let resources = resources(root.path())?;
    let run = |check: &dyn Fn() -> Result<()>| -> Result<_> {
        let s = admitted(&db, &resources, &head, receipt.derived.bytes)?;
        let source = s.source(
            &head.generation_id,
            Path::new(&receipt.source.path),
            &|| Ok(()),
        )?;
        publish_fixture(
            &source,
            &receipt,
            codec_request(),
            receipt.derived.bytes,
            &|| check(),
        )
    };
    assert!(
        run(&|| {
            if let Some(dir) = operation(head.payload_path.parent().unwrap())?
                && dir
                    .join("values.part")
                    .metadata()
                    .is_ok_and(|m| m.len() > 0 && m.len() < receipt.derived.bytes)
            {
                bail!("controlled interruption after prefix");
            }
            Ok(())
        })
        .is_err()
    );
    let dir = operation(head.payload_path.parent().unwrap())?.unwrap();
    let part = dir.join("values.part");
    let prefix = fs::read(&part)?;
    assert!(!prefix.is_empty() && prefix.len() < bytes.len());
    #[cfg(unix)]
    {
        let alias = root.path().join("foreign-link");
        fs::hard_link(&part, &alias)?;
        assert!(run(&|| Ok(())).is_err());
        assert_eq!(fs::read(&part)?, prefix);
        assert_eq!(fs::read(&alias)?, prefix);
        fs::remove_file(alias)?;
    }
    use std::io::{Seek, Write};
    let mut output = fs::OpenOptions::new().write(true).open(&part)?;
    output.write_all(b"!")?;
    output.sync_all()?;
    let damaged = fs::read(&part)?;
    assert!(run(&|| Ok(())).is_err());
    assert_eq!(fs::read(&part)?, damaged);
    output.rewind()?;
    output.write_all(&prefix)?;
    output.sync_all()?;
    drop(output);
    let foreign = dir.join("foreign-evidence.txt");
    fs::write(&foreign, "preserve me")?;
    assert!(run(&|| Ok(())).is_err());
    assert_eq!(fs::read_to_string(&foreign)?, "preserve me");
    fs::remove_file(foreign)?;
    let published = run(&|| Ok(()))?;
    assert_eq!(fs::read(&published.conversion().derived.path)?, bytes);
    assert!(!part.exists());
    Ok(())
}

#[test]
fn known_two_name_installation_and_post_install_interruption_resume_without_replacement()
-> Result<()> {
    for phase in ["two_names", "installed"] {
        let root = tempfile::tempdir()?;
        let db = Database::create(root.path(), &ProjectConfig::default())?;
        let head = publish(&db)?;
        let receipt =
            fixture_candidate(&db, &head, b"Controlled two-name recovery storage fixture")?;
        let resources = resources(root.path())?;
        let s = admitted(&db, &resources, &head, receipt.derived.bytes)?;
        let source = s.source(
            &head.generation_id,
            Path::new(&receipt.source.path),
            &|| Ok(()),
        )?;
        assert!(
            publish_fixture(
                &source,
                &receipt,
                codec_request(),
                receipt.derived.bytes,
                &|| {
                    if let Some(dir) = operation(head.payload_path.parent().unwrap())? {
                        let part = dir.join("values.part").exists();
                        let final_file = dir.join("values.h5").exists();
                        if final_file
                            && ((phase == "two_names" && part) || (phase == "installed" && !part))
                        {
                            bail!("controlled install interruption");
                        }
                    }
                    Ok(())
                }
            )
            .is_err()
        );
        let dir = operation(head.payload_path.parent().unwrap())?.unwrap();
        #[cfg(unix)]
        let inode = {
            use std::os::unix::fs::MetadataExt;
            dir.join("values.h5").metadata()?.ino()
        };
        drop(source);
        drop(s);
        let s = admitted(&db, &resources, &head, receipt.derived.bytes)?;
        let source = s.source(
            &head.generation_id,
            Path::new(&receipt.source.path),
            &|| Ok(()),
        )?;
        let published = publish_fixture(
            &source,
            &receipt,
            codec_request(),
            receipt.derived.bytes,
            &|| Ok(()),
        )?;
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            assert_eq!(
                Path::new(&published.conversion().derived.path)
                    .metadata()?
                    .ino(),
                inode
            );
        }
        assert!(!dir.join("values.part").exists());
    }
    Ok(())
}
