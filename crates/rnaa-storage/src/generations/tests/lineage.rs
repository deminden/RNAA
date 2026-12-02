use super::counts_input as input;
use super::*;

fn publish(db: &Database, value: &str, inputs: &[ManifestArtifact]) -> Result<GenerationHead> {
    publish_de_fixture(db, value, inputs, |_| Ok(()))
}

#[test]
fn indexed_producer_checks_span_batches_and_keep_external_inputs_unbound() -> Result<()> {
    let (root, db) = setup()?;
    let first = publish(&db, "first", &[])?;
    let second = publish(&db, "second", &[])?;
    let external = root.path().join("external.tsv");
    fs::write(&external, b"external")?;
    let [a, b, unmanaged] = [
        input(&first)?,
        input(&second)?,
        ManifestArtifact::snapshot("MATRIX", &external)?,
    ];
    let inputs = (0..300)
        .map(|i| {
            let mut input = [&a, &b, &unmanaged][i % 3].clone();
            input.kind = format!("INPUT:{i}");
            input
        })
        .collect::<Vec<_>>();
    let mut edges = db.resolve_generation_dependencies(&inputs, root.path())?;
    assert_eq!(edges.len(), 200);
    for edge in &edges {
        assert!(
            (edge.producer_generation_id == first.generation_id && edge.input.path == a.path)
                || (edge.producer_generation_id == second.generation_id
                    && edge.input.path == b.path)
        );
    }
    edges.extend_from_within(..);
    db.verify_dependency_catalog(&edges)?;
    edges.last_mut().unwrap().input.bytes += 1;
    assert!(db.verify_dependency_catalog(&edges).is_err());
    Ok(())
}

#[test]
fn inputs_from_one_producer_each_require_the_indexed_file_and_seal() -> Result<()> {
    let (_root, db) = setup()?;
    let head = publish(&db, "producer", &[])?;
    let normalized = ManifestArtifact::snapshot(
        "NORMALIZED_COUNTS",
        &head.payload_path.join("normalized.tsv"),
    )?;
    let consumer = publish(&db, "consumer", &[input(&head)?, normalized.clone()])?;
    let mut edges = db.generation_lineage(&consumer)?.dependencies;
    assert_eq!(edges.len(), 2);
    assert!(
        edges
            .iter()
            .all(|edge| edge.producer_generation_id == head.generation_id)
    );
    let original_digest = std::mem::replace(&mut edges[1].producer_seal_sha256, "0".repeat(64));
    assert!(db.verify_dependency_catalog(&edges).is_err());
    edges[1].producer_seal_sha256 = original_digest;
    assert!(db.verify_dependency_catalog(&edges).is_ok());
    db.write(|conn| {
        conn.execute(
            "UPDATE generation_files SET bytes=bytes+1 WHERE generation_id=?1 AND path=?2",
            params![head.generation_id, normalized.path],
        )?;
        Ok(())
    })?;
    assert!(!db.verify_generation_head(&consumer)?);
    assert!(
        db.resolve_generation_dependencies(&[normalized], &consumer.payload_path)
            .is_err()
    );
    Ok(())
}

#[test]
fn inventory_budget_refusal_during_lineage_verification_is_not_corruption() -> Result<()> {
    use crate::error::{Condition, condition};

    let (_root, db) = setup()?;
    let first = publish(&db, "first", &[])?;
    let second = publish(&db, "second", &[])?;
    let consumer = publish(&db, "consumer", &[input(&first)?, input(&second)?])?;
    let mut limits = db.analysis_metadata_plan(false)?.limits;
    limits.max_tree_entries = 1;
    let scoped = db.with_inspection_limits(limits)?;
    let seal = db.committed_seal(&consumer.generation_id)?.unwrap();
    let error = scoped.lineage_matches_catalog(&seal).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::ResourceRefused));
    assert!(db.verify_generation_head(&consumer)?);
    Ok(())
}

#[test]
fn exact_edges_and_transitive_history_survive_head_replacement_and_detect_corruption() -> Result<()>
{
    let (temp, db) = setup()?;
    let first = publish(&db, "first", &[])?;
    let external = temp.path().join("external.tsv");
    let external =
        crate::test_support::write_witness("SOURCE", &external, "explicit external input")?;
    let second = publish(&db, "second", &[input(&first)?, external.clone()])?;
    let third = publish(&db, "third", &[input(&second)?])?;
    let lineage = db.generation_lineage(&second)?;
    assert!(lineage.recorded);
    assert_eq!(lineage.dependencies.len(), 1);
    assert_eq!(
        lineage.dependencies[0].producer_generation_id,
        first.generation_id
    );
    assert_eq!(lineage.external_inputs, vec![external]);
    let downstream = db.generation_lineage(&third)?;
    assert_eq!(downstream.dependencies.len(), 1);
    assert_eq!(
        downstream.dependencies[0].producer_generation_id,
        second.generation_id
    );
    assert!(db.verify_generation_head(&first)?);
    db.write(|conn| {
        conn.execute(
            "UPDATE generation_dependencies SET role='ALTERED' WHERE consumer_generation_id=?1",
            [&second.generation_id],
        )?;
        Ok(())
    })?;
    assert!(!db.verify_generation_head(&second)?);
    assert!(db.generation_lineage(&second).is_err());
    db.write(|conn| {
        conn.execute(
            "UPDATE generation_dependencies SET role='COUNTS' WHERE consumer_generation_id=?1",
            [&second.generation_id],
        )?;
        Ok(())
    })?;
    assert!(db.verify_generation_head(&second)?);
    let original = input(&first)?;
    let set_digest = |digest: &str| {
        db.write(|conn| {
            conn.execute(
                "UPDATE generation_files SET sha256=?1 WHERE generation_id=?2 AND path=?3",
                params![digest, first.generation_id, original.path],
            )?;
            Ok(())
        })
    };
    set_digest(&"0".repeat(64))?;
    assert!(!db.verify_generation_head(&first)?);
    assert!(!db.verify_generation_head(&second)?);
    set_digest(&original.checksum)?;
    assert!(db.verify_generation_head(&first)?);
    assert!(db.verify_generation_head(&third)?);
    let original_json: String = db.read(|conn| {
        Ok(conn.query_row(
            "SELECT inventory_json FROM artifact_generations WHERE generation_id=?1",
            [&first.generation_id],
            |row| row.get(0),
        )?)
    })?;
    replace_catalog_inventory(&db, &first, &format!(" {original_json}"))?;
    assert!(!db.verify_generation_head(&second)?);
    let mut altered: serde_json::Value = serde_json::from_str(&original_json)?;
    altered["head"]["request_sha256"] = serde_json::json!("b".repeat(64));
    replace_catalog_inventory(&db, &first, &serde_json::to_string(&altered)?)?;
    assert!(
        !db.verify_generation_head(&second)?,
        "edge binds the producer seal bytes as well as file bytes"
    );
    replace_catalog_inventory(&db, &first, &original_json)?;
    assert!(db.verify_generation_head(&second)?);
    Ok(())
}

#[test]
fn changed_dependency_catalog_rolls_back_consumer_head_registry_and_edge_publication() -> Result<()>
{
    let (_temp, db) = setup()?;
    let first = publish(&db, "first", &[])?;
    let before = db.list_artifacts()?.len();
    let (mut lease, mut candidate, records) = preparing(&db, "candidate")?;
    candidate.seal_with_inputs(&required(&records), &"a".repeat(64), &[input(&first)?])?;
    set_fixture_state(&db, &first, "ABANDONED")?;
    assert!(candidate.commit(&records, |_| Ok(())).is_err());
    set_fixture_state(&db, &first, "COMMITTED")?;
    assert_selected(&db, OutputGroup::De, db.project_id(), &first)?;
    assert_eq!(db.list_artifacts()?.len(), before);
    assert_eq!(
        db.read(|conn| Ok(conn.query_row(
            "SELECT COUNT(*) FROM generation_dependencies WHERE consumer_generation_id=?1",
            [&candidate.head().generation_id],
            |row| row.get::<_, i64>(0)
        )?))?,
        0
    );
    lease.finish(JobOutcome::Failed, Some("injected stale dependency"))?;
    Ok(())
}

#[test]
fn uncommitted_managed_sources_cannot_be_reclassified_as_external_inputs() -> Result<()> {
    use crate::error::{Condition, condition};
    let (_temp, db) = setup()?;
    let (mut producer_lease, producer, records) =
        preparing_run(&db, "building", OutputGroup::Quant)?;
    let source = ManifestArtifact::snapshot("ABUNDANCE", Path::new(&records[0].path))?;
    let (mut lease, mut consumer, outputs) = preparing(&db, "consumer")?;
    let error = consumer
        .seal_with_inputs(&required(&outputs), &"a".repeat(64), &[source])
        .unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    #[cfg(unix)]
    {
        let alias = db.path().parent().unwrap().join("building-source-alias");
        std::os::unix::fs::symlink(&records[0].path, &alias)?;
        let source = ManifestArtifact::snapshot("ABUNDANCE", &alias)?;
        let failed = consumer.seal_with_inputs(&required(&outputs), &"a".repeat(64), &[source]);
        assert_eq!(
            condition(&failed.unwrap_err()),
            Some(Condition::InvalidInput)
        );
    }
    assert!(
        db.generation_head(OutputGroup::De, db.project_id())?
            .is_none()
    );
    lease.finish(JobOutcome::Failed, None)?;
    drop(consumer);
    producer_lease.finish(JobOutcome::Failed, None)?;
    drop(producer);
    Ok(())
}

#[test]
fn pre_epoch_seal_is_preserved_but_cannot_authorize_a_consumer() -> Result<()> {
    use crate::error::{Condition, condition};
    let (temp, db) = setup()?;
    let first = publish(&db, "legacy", &[])?;
    let witness = first.payload_path.parent().unwrap().join("seal.json");
    let mut legacy: serde_json::Value = serde_json::from_slice(&fs::read(&witness)?)?;
    legacy.as_object_mut().unwrap().remove("lineage_version");
    let json = serde_json::to_string(&legacy)?;
    fs::write(&witness, &json)?;
    replace_catalog_inventory(&db, &first, &json)?;
    let upgraded = Database::open(temp.path())?;
    assert_eq!(fs::read(witness)?, json.as_bytes());
    let error = upgraded.verify_generation_head(&first).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    assert_eq!(
        condition(&publish(&upgraded, "new", &[input(&first)?]).unwrap_err()),
        Some(Condition::InputChanged)
    );
    assert!(first.payload_path.is_dir());
    Ok(())
}
