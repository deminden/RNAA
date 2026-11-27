//! Generation cleanup must respect a pin inherited during spawn.
use super::*;

#[path = "../../../../../tests/common/fork_handoff.rs"]
mod fork_handoff;

const WORKER_FLAG: &str = "RNAA_PIN_HANDOFF_TEST_WORKER";

#[test]
fn inherited_pin_during_spawn_handoff_keeps_cleanup_busy_after_parent_drop() -> Result<()> {
    fork_handoff::run_isolated(
        "generations::gc::unpublished::tests::handoff::handoff_worker",
        WORKER_FLAG,
    )
}

#[test]
fn handoff_worker() -> Result<()> {
    if std::env::var_os(WORKER_FLAG).is_none() {
        return Ok(());
    }
    let (_root, db) = setup()?;
    let head = abandoned(&db, false)?;
    let pin = crate::generations::GenerationStorePin::acquire(db.path(), &crate::Fence::never())?;
    fork_handoff::while_child_holds_pin(pin, || {
        let report = db.unpublished_generation_gc(options(true))?;
        assert!(report.busy);
        assert!(report.entries.is_empty());
        assert!(Receipt::all(&db)?.is_empty());
        assert!(head.payload_path.exists());
        Ok(())
    })?;
    let report = collect_when_idle(&db, options(true))?;
    assert_eq!(entry(&report, &head).state, "TRASHED");
    Ok(())
}
