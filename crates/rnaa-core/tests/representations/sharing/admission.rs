use super::*;
use std::cell::{Cell, RefCell};

#[test]
fn blob_wait_drops_cpu_full_promises_and_project_exclusion_before_cancel_or_retry() -> Result<()> {
    for cancel in [false, true] {
        let root = tempfile::tempdir()?;
        let one = root.path().join("one");
        let two = root.path().join("two");
        fs::create_dir(&one)?;
        fs::create_dir(&two)?;
        let first = Database::create(&one, &ProjectConfig::default())?;
        let second = Database::create(&two, &ProjectConfig::default())?;
        let (_, first_local) = local(&first, b"Identical controlled payload in two projects")?;
        let (_, second_local) = local(&second, b"Identical controlled payload in two projects")?;
        let target = root.path().join("shared");
        let conf = config(root.path());
        drop(first.share_representation(first_local.operation_id(), &target, &conf, &|| Ok(()))?);
        let store = SharedStore::open(&target)?;
        let reader = RefCell::new(Some(store.pin(
            &first_local.conversion().derived.checksum,
            "real-contending-reader",
        )?));
        let resources = ExecutionResources::open(
            &conf,
            ReservationOwner {
                project_root: fs::canonicalize(&two)?,
                attempt_id: "sharing-wait-observer".into(),
                stage: "sharing-test".into(),
                run_accession: None,
            },
        )?;
        let saw_wait = Cell::new(false);
        let result =
            second.share_representation(second_local.operation_id(), &target, &conf, &|| {
                let usage = resources.pool().snapshot()?;
                if usage
                    .reservations
                    .iter()
                    .any(|r| r.owner.stage == "representation_share.blob-wait")
                {
                    assert_eq!(usage.cpu_threads, 0);
                    assert_eq!(usage.reservations.len(), 1);
                    assert_eq!(usage.memory_bytes, 64 * 1024);
                    let promise = &usage.reservations[0].requested;
                    assert_eq!(promise.disks.len(), 1);
                    assert_eq!(promise.disks[0].bytes, 64 * 1024);
                    assert_eq!(project_state(&second)?.as_deref(), Some("PREPARED"));
                    // Taking a genuine maintenance session proves the exclusive
                    // project capability did not survive the capacity/blob wait.
                    let session = session(&second, &resources)?;
                    drop(session);
                    saw_wait.set(true);
                    if cancel {
                        bail!("controlled cancellation while waiting for shared blob");
                    }
                    reader.borrow_mut().take();
                }
                Ok(())
            });
        assert!(
            saw_wait.get(),
            "expected actual blob wait: {:?}",
            result
                .as_ref()
                .map(|r| r.report())
                .map_err(|e| format!("{e:#}"))
        );
        if cancel {
            assert!(
                format!("{:#}", result.err().context("waiting copy did not cancel")?)
                    .contains("controlled cancellation while waiting")
            );
            assert_eq!(project_state(&second)?.as_deref(), Some("PREPARED"));
            reader.borrow_mut().take();
            drop(second.share_representation(
                second_local.operation_id(),
                &target,
                &conf,
                &|| Ok(()),
            )?);
        } else {
            drop(result?);
        }
        assert_eq!(resources.pool().snapshot()?.memory_bytes, 0);
        assert_eq!(project_state(&second)?.as_deref(), Some("COMMITTED"));
        let report = store.gc(collect())?;
        assert_eq!(report.entries[0].owners, 2);
        assert_eq!(report.entries[0].action, "held_owned");
    }
    Ok(())
}
