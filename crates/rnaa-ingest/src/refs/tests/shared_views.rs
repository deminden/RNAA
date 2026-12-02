//! Real native references: byte-preserving independent views and separate owners.
use super::*;
use rnaa_storage::{
    resources::ResourcePool,
    shared_store::{GcOptions, SharedStore},
};
#[cfg(unix)]
use std::{collections::BTreeMap, os::unix::fs::MetadataExt};

#[cfg(unix)]
#[test]
fn independent_native_projects_share_five_reference_payloads_without_changing_requests_or_reuse()
-> Result<()> {
    if ran_in_own_process(
        module_path!(),
        "independent_native_projects_share_five_reference_payloads_without_changing_requests_or_reuse",
    )? {
        return Ok(());
    }
    let shared = tempfile::tempdir()?;
    let store_path = shared.path().join("store");
    let mut projects = Vec::new();
    let mut expected = None;
    for sharing in [false, true, true] {
        let (root, paths, db, mut config) = local_project()?;
        if sharing {
            config.storage.shared_root = store_path.display().to_string();
        }
        config.resources.memory_mb = 512;
        config.resources.cpu_threads = 1;
        config.resources.disk_headroom_mb = 0;
        config.save(&paths.config_path)?;
        db.set_project_config(&config)?;
        let original_inputs = [
            file_checksum::<Sha256>(Path::new(&config.refs.custom_cdna))?,
            file_checksum::<Sha256>(Path::new(&config.refs.custom_gtf))?,
        ];

        let result = ensure_reference(&paths, &db, &config)?;
        let head = db.generation_head(OutputGroup::Refs, &result.id)?.unwrap();
        let records = db.list_artifacts()?;
        let mut witnesses = BTreeMap::new();
        let mut local_ids = BTreeMap::new();
        assert_eq!(records.len(), 6);
        for record in &records {
            let path = Path::new(&record.path);
            let local = path.metadata()?;
            if record.kind == ArtifactKind::Manifest {
                assert!(record.blob_id.is_none() && record.shared_path.is_none());
                continue;
            }
            assert_eq!(file_checksum::<Sha256>(path)?, record.checksum);
            witnesses.insert(record.kind.as_str().to_owned(), record.checksum.clone());
            if sharing {
                let global_path = record
                    .shared_path
                    .as_ref()
                    .expect("reference payload missing its shared view");
                let global = fs::metadata(global_path)?;
                assert!(local.permissions().readonly() && global.permissions().readonly());
                assert_eq!((local.nlink(), global.nlink()), (1, 1));
                assert_ne!((local.dev(), local.ino()), (global.dev(), global.ino()));
                assert_eq!(
                    file_checksum::<Sha256>(Path::new(global_path))?,
                    record.checksum
                );
            } else {
                assert!(record.blob_id.is_none() && record.shared_path.is_none());
                assert!(!store_path.exists());
            }
            local_ids.insert(path.to_path_buf(), (local.dev(), local.ino()));
        }
        assert_eq!(witnesses.len(), 5);
        let identity = (head.request_sha256.clone(), witnesses);
        if let Some(expected) = &expected {
            assert_eq!(&identity, expected);
        } else {
            expected = Some(identity);
        }
        let seal_path = head.payload_path.parent().unwrap().join("seal.json");
        let seal = fs::read(&seal_path)?;
        let manifest = fs::read(&result.manifest_path)?;
        let repeated = ensure_reference(&paths, &db, &config)?;
        assert_eq!(repeated.manifest_path, result.manifest_path);
        assert_eq!(
            db.generation_head(OutputGroup::Refs, &result.id)?.unwrap(),
            head
        );
        assert_eq!(fs::read(&seal_path)?, seal);
        assert_eq!(fs::read(&result.manifest_path)?, manifest);
        for (path, id) in local_ids {
            let m = path.metadata()?;
            assert_eq!((m.dev(), m.ino()), id);
        }
        assert_eq!(
            [
                file_checksum::<Sha256>(Path::new(&config.refs.custom_cdna))?,
                file_checksum::<Sha256>(Path::new(&config.refs.custom_gtf))?
            ],
            original_inputs
        );
        assert!(db.verify_generation_head(&head)?);
        assert!(
            ResourcePool::open(Path::new(&config.resources.pool_root))?
                .snapshot()?
                .reservations
                .is_empty()
        );
        projects.push((root, db, result));
    }
    let store = SharedStore::open(&store_path)?;
    assert_eq!(
        store.status()?.iter().map(|blob| blob.owners).sum::<u64>(),
        10
    );
    let collected = store.gc(GcOptions {
        apply: true,
        purge_expired: true,
        trash_days: 0,
    })?;
    assert!(collected.errors.is_empty(), "{:?}", collected.errors);
    assert!(
        collected
            .entries
            .iter()
            .all(|entry| entry.action == "held_owned")
    );
    for (_, db, result) in &projects {
        assert!(db.verify_generation_head(
            &db.generation_head(OutputGroup::Refs, &result.id)?.unwrap()
        )?);
        assert!(kallistors::index::Index::load(&result.kallisto_index_path).is_ok());
    }
    Ok(())
}
