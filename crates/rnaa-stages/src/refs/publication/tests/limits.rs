//! Complete fallback promises and filesystem authority survive final handoff.
use super::*;

#[test]
fn one_byte_short_view_memory_or_either_disk_cannot_create_incoming_owners_or_copies() -> Result<()>
{
    for short in ["memory", "local", "shared"] {
        let mut f = Fixture::new(true)?;
        let store = SharedStore::open(Path::new(&f.config.storage.shared_root))?;
        let plan = views::Views::capture(&f.outputs, &|| Ok(()))?;
        let before = views::Views::capture(&f.outputs, &|| Ok(()))?;
        drop(f.build.take());
        let mut request = ResourceRequest {
            cpu_threads: 1,
            memory_bytes: plan.memory_bytes,
            disks: vec![
                DiskRequest {
                    path: f.paths.root.clone(),
                    bytes: plan.local_bytes,
                },
                DiskRequest {
                    path: store.root().into(),
                    bytes: plan.shared_bytes,
                },
            ],
        };
        match short {
            "memory" => request.memory_bytes -= 1,
            "local" => request.disks[0].bytes -= 1,
            _ => request.disks[1].bytes -= 1,
        }
        let work = f
            .resources
            .reserve("short", request, &|| f.db.check_job())?;
        let mut records = Vec::new();
        let result = plan.prepare(&f.db, &store, &work, &mut records, &|| Ok(()), &|| Ok(()));
        assert!(result.is_err(), "{short} short promise created a view");
        assert!(
            store.status()?.is_empty(),
            "{short} short promise created shared ownership or content"
        );
        assert_eq!(views::Views::capture(&f.outputs, &|| Ok(()))?, before);
        f.prior_intact()?;
        drop(work);
        assert!(f.resources.pool().snapshot()?.reservations.is_empty());
    }
    Ok(())
}

#[test]
fn changed_shared_root_after_preparation_is_rejected_before_registration_and_head_selection()
-> Result<()> {
    let mut f = Fixture::new(true)?;
    let build = f.build.take().unwrap();
    let prepared = prepare(
        &f.db,
        &mut f.generation,
        &f.paths,
        &f.config,
        crate::payload_publication::Payload {
            outputs: &f.outputs,
            resources: &f.resources,
            claims: vec![build],
            control_bytes: 4 * MIB,
        },
        &|| f.db.check_job(),
        &|_| Ok(()),
    )?;
    let root = Path::new(&f.config.storage.shared_root);
    fs::rename(root, f.paths.root.join("saved-shared-root"))?;
    fs::create_dir(root)?;
    assert!(prepared.register(&prepared.db).is_err());
    f.prior_intact()?;
    assert_eq!(
        f.parent.list_artifacts()?.len(),
        1,
        "failed handoff must not register the new reference"
    );
    assert_eq!(
        fs::read_dir(root)?.count(),
        0,
        "foreign destination must be preserved"
    );
    drop(prepared);
    drop(f.generation);
    assert!(f.resources.pool().snapshot()?.reservations.is_empty());
    Ok(())
}
