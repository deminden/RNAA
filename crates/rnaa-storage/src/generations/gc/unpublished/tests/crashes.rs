use super::*;
use crate::generations::tests::{crashes::recover_crashed_generation, maintenance_fixture};
use rnaa_runtime::test_wait::{park_ready, spawn_logged};

#[test]
fn crash_worker() -> Result<()> {
    let Some(root) = std::env::var_os("RNAA_UNPUBLISHED_CRASH_ROOT") else {
        return Ok(());
    };
    let root = Path::new(&root);
    let db = Database::open(root)?;
    let phase = std::env::var("RNAA_UNPUBLISHED_CRASH_PHASE")?;
    let id = std::env::var("RNAA_UNPUBLISHED_CRASH_ID")?;
    if phase == "building" {
        let worker = JobLease::try_acquire(&db, crate::jobs::JobStage::Deseq2, None, &[])?.unwrap();
        let generation = Generation::begin(&worker.database(), OutputGroup::De)?;
        fs::write(
            generation.head().payload_path.join("partial.tsv"),
            "unfinished live worker",
        )?;
        return park_ready(&generation.head().generation_id);
    }
    let (_lock, db) = maintenance_fixture(&db)?;
    if phase.starts_with("trash") {
        let mut row = GenerationRow::unpublished(&db)?[&id].clone();
        let original_state = row.state.clone();
        row.state = "ABANDONED".into();
        let now = now_ms()?;
        let plan = Descriptor {
            schema_version: 1,
            operation_id: uuid::Uuid::new_v4().to_string(),
            generation: row,
            original_state,
            tree: tree::observe(&tree::container(&db, &id, false, false)?)?,
            trashed_at_ms: now,
            purge_after_ms: now,
        };
        db.mark_unpublished(&[plan])?;
        if phase == "trash_moved" {
            crate::filesystem::rename_durable(
                &tree::container(&db, &id, false, false)?,
                &tree::container(&db, &id, true, true)?,
            )?;
        }
    } else if phase.starts_with("restore") {
        Receipt::all(&db)?
            .get_mut(&id)
            .unwrap()
            .transition(&db, "RESTORING")?;
        if phase == "restore_moved" {
            crate::filesystem::rename_durable(
                &tree::container(&db, &id, true, false)?,
                &tree::container(&db, &id, false, true)?,
            )?;
        }
    } else if phase == "purge_partial" {
        Receipt::all(&db)?
            .get_mut(&id)
            .unwrap()
            .transition(&db, "PURGING")?;
        fs::remove_file(tree::container(&db, &id, true, false)?.join("payload/partial.tsv"))?;
    } else {
        bail!("unknown unpublished crash phase");
    }
    park_ready(&id)
}
#[test]
fn actual_killed_builders_and_maintenance_resume_only_durable_owned_intents() -> Result<()> {
    for phase in [
        "building",
        "trash_marked",
        "trash_moved",
        "restore_marked",
        "restore_moved",
        "purge_partial",
    ] {
        let (root, db) = setup()?;
        let initial = if phase == "building" {
            None
        } else {
            Some(abandoned(&db, true)?)
        };
        if phase.starts_with("restore") || phase == "purge_partial" {
            let mut opts = options(true);
            opts.trash_days = 0;
            let report = collect_when_idle(&db, opts)?;
            assert!(report.errors.is_empty(), "{phase}: {:?}", report.errors);
            assert!(
                Receipt::all(&db)?.contains_key(&initial.as_ref().unwrap().generation_id),
                "{phase}: cleanup did not create its receipt"
            );
        }
        let (mut child, id) = spawn_logged(
            root.path(),
            "generations::gc::unpublished::tests::crashes::crash_worker",
            |command| {
                command
                    .env("RNAA_UNPUBLISHED_CRASH_ROOT", root.path())
                    .env("RNAA_UNPUBLISHED_CRASH_PHASE", phase)
                    .env(
                        "RNAA_UNPUBLISHED_CRASH_ID",
                        initial
                            .as_ref()
                            .map_or("", |head| head.generation_id.as_str()),
                    );
            },
        )?;
        uuid::Uuid::parse_str(&id)?;
        if let Some(initial) = &initial {
            assert_eq!(
                id, initial.generation_id,
                "wrong ready generation at {phase}"
            );
        }
        assert!(db.unpublished_generation_gc(options(false))?.busy);
        child.terminate()?;
        if phase == "building" {
            let report = collect_when_idle(&db, options(false))?;
            assert_eq!(
                report
                    .entries
                    .iter()
                    .find(|row| row.generation_id == id)
                    .unwrap()
                    .action,
                "held_invalid"
            );
            let attempt = db
                .latest_analysis_job()?
                .context("missing builder attempt")?;
            assert_eq!(attempt.state, "RUNNING");
            recover_crashed_generation(&db, &attempt)?;
        }
        if phase.starts_with("restore") {
            db.restore_unpublished_generation(&id)?;
            assert!(Receipt::all(&db)?.is_empty());
            assert!(
                tree::container(&db, &id, false, false)?
                    .join("payload/partial.tsv")
                    .is_file()
            );
            assert_eq!(GenerationRow::unpublished(&db)?[&id].state, "ABANDONED");
        } else {
            let report = collect_when_idle(&db, options(true))?;
            assert!(report.errors.is_empty(), "{phase}: {:?}", report.errors);
            let result = report
                .entries
                .iter()
                .find(|entry| entry.generation_id == id)
                .unwrap_or_else(|| {
                    panic!(
                        "{phase}: missing {id} from report {}",
                        serde_json::to_string(&report).unwrap()
                    )
                });
            assert_eq!(
                result.state,
                if phase == "purge_partial" {
                    "PURGED"
                } else {
                    "TRASHED"
                }
            );
        }
        assert!(db.generation_heads()?.is_empty());
    }
    Ok(())
}
