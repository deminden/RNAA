//! Racing empty destinations cannot be overwritten by a cleanup handoff.
use super::*;
fn concurrent_empty_destination(restore: bool) -> Result<()> {
    let root = tempfile::tempdir()?;
    let id = abandon(root.path(), "writer")?;
    if restore {
        cleanup(root.path(), options(true))?;
    }
    let namespace = Namespace::load(root.path())?.unwrap();
    let record = namespace.read(&id)?;
    let source = namespace.location(&record, restore);
    let target = namespace.location(&record, !restore);
    let bytes = fs::read(source.join("values.h5"))?;
    let inspection = claim(
        root.path(),
        ScratchMaintenancePlan::inspection_request(root.path()),
    )?;
    let plan = ScratchMaintenancePlan::capture(root.path(), root.path(), &inspection, &|| Ok(()))?
        .unwrap();
    drop(inspection);
    let work = claim(root.path(), plan.request()?)?;
    let checks = std::cell::Cell::new(0);
    let foreign = std::cell::Cell::new(None);
    let mut config = options(true);
    if restore {
        config.restore = Some(id.clone());
    }
    let report = plan.execute(&work, config, &|| {
        let fresh = namespace.read(&id)?;
        if fresh.state
            == if restore {
                State::Restoring
            } else {
                State::Trashing
            }
            && source.exists()
            && !target.exists()
        {
            checks.set(checks.get() + 1);
            if checks.get() == 2 {
                io::create_directory(&target)?;
                foreign.set(Some(Identity::capture(&target, true)?));
            }
        }
        Ok(())
    })?;
    assert!(
        foreign.get().is_some(),
        "test did not race the actual directory handoff"
    );
    assert!(
        !report.complete,
        "cleanup overwrote a foreign empty destination"
    );
    assert_eq!(Identity::capture(&target, true)?, foreign.get().unwrap());
    assert_eq!(fs::read(source.join("values.h5"))?, bytes);
    assert_eq!(fs::read_dir(&target)?.count(), 0);
    Ok(())
}
#[test]
fn directory_handoff_does_not_overwrite_a_racing_trash_destination() -> Result<()> {
    concurrent_empty_destination(false)
}
#[test]
fn directory_handoff_does_not_overwrite_a_racing_restore_destination() -> Result<()> {
    concurrent_empty_destination(true)
}
