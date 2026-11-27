use super::*;
use rnaa_storage::{
    ArtifactKind, ArtifactRecord, ManifestArtifact,
    fingerprint::StageRequest,
    generations::{Generation, OutputGroup},
    jobs::{JobLease, JobOutcome},
};

fn plan(config: &ProjectConfig) -> AnalysisRequest<bool> {
    AnalysisRequest {
        observations: Vec::new(),
        request: StageRequest::new("normalize", 1, true),
        inputs: Vec::new(),
        policy: Some(ObservedConfig::de(config, &config.deseq2.design)),
    }
}

#[test]
fn invocation_overrides_are_fenced_independently_of_the_user_file() -> Result<()> {
    let temp = tempfile::tempdir()?;
    let path = temp.path().join("rnaa.toml");
    let mut base = ProjectConfig::default();
    base.save(&path)?;
    let mut effective = base.clone();
    effective.deseq2.design = "~ 1".into();
    let db = Database::create(temp.path(), &effective)?.with_config_file_baseline(&base);
    let request = plan(&effective);
    request.verify_current_settings(&db, &rnaa_storage::Fence::never())?;
    base.quant.threads += 1;
    base.save(&path)?;
    request.verify_current_settings(&db, &rnaa_storage::Fence::never())?;
    base.deseq2.design = "~ 1".into();
    base.save(&path)?;
    let error = request
        .verify_current_settings(&db, &rnaa_storage::Fence::never())
        .unwrap_err();
    assert_eq!(
        rnaa_storage::error::condition(&error),
        Some(Condition::InputChanged)
    );
    Ok(())
}

#[test]
fn pending_models_publish_with_the_result_and_fence_catalog_changes() -> Result<()> {
    let temp = tempfile::tempdir()?;
    let base = ProjectConfig::default();
    base.save(&temp.path().join("rnaa.toml"))?;
    let db = Database::create(temp.path(), &base)?.with_config_file_baseline(&base);
    let mut effective = base.clone();
    effective.deseq2.design = "~ 1".into();
    effective.corr.model = "~ batch".into();
    let request = plan(&effective);
    let pending = PendingSettings::begin_de(&db, &effective)?;
    pending.verify_current(&db, &effective, &request, &Fence::never())?;
    assert_eq!(db.catalog_config()?.deseq2.design, base.deseq2.design);
    let rolled_back: Result<()> = db.atomic(|db| {
        pending.publish(db, &effective, &request)?;
        anyhow::bail!("result selection failed");
    });
    assert!(rolled_back.is_err());
    assert_eq!(db.catalog_config()?.deseq2.design, base.deseq2.design);

    let mut changed = base.clone();
    changed.deseq2.design = "~ condition".into();
    db.set_project_config(&changed)?;
    let refused = db
        .atomic(|db| pending.publish(db, &effective, &request))
        .unwrap_err();
    assert_eq!(
        rnaa_storage::error::condition(&refused),
        Some(Condition::InputChanged)
    );
    assert_eq!(db.catalog_config()?.deseq2.design, changed.deseq2.design);

    let pending = PendingSettings::begin_de(&db, &effective)?;
    db.atomic(|db| pending.publish(db, &effective, &request))?;
    let saved = db.catalog_config()?;
    assert_eq!(saved.deseq2.design, effective.deseq2.design);
    assert_eq!(saved.corr.model, base.corr.model);
    Ok(())
}

#[test]
fn upstream_quantification_policy_edits_fence_both_de_and_correlation_publication() -> Result<()> {
    let temp = tempfile::tempdir()?;
    let mut config = ProjectConfig::default();
    let db = Database::create(temp.path(), &config)?;
    config.save(&temp.path().join("rnaa.toml"))?;
    let de = plan(&config);
    let mut corr = plan(&config);
    corr.policy = Some(ObservedConfig::corr(&config));
    config.quant.threads += 1;
    db.set_project_config(&config)?;
    config.save(&temp.path().join("rnaa.toml"))?;
    de.verify_current_settings(&db, &rnaa_storage::Fence::never())?;
    corr.verify_current_settings(&db, &rnaa_storage::Fence::never())?;
    config.quant.single_fragment_length += 10.0;
    db.set_project_config(&config)?;
    config.save(&temp.path().join("rnaa.toml"))?;
    assert!(
        de.verify_current_settings(&db, &rnaa_storage::Fence::never())
            .is_err()
    );
    assert!(
        corr.verify_current_settings(&db, &rnaa_storage::Fence::never())
            .is_err()
    );
    Ok(())
}
#[test]
fn model_policy_changes_cannot_publish_a_sealed_old_design_but_threads_can_change() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let mut config = ProjectConfig::default();
    config.deseq2.design = "~ condition".into();
    let db = Database::create(dir.path(), &config)?;
    config.save(&dir.path().join("rnaa.toml"))?;
    let request = plan(&config);
    request.verify_current_settings(&db, &rnaa_storage::Fence::never())?;
    config.quant.threads += 1;
    config.corr.threads += 1;
    db.set_project_config(&config)?;
    config.save(&dir.path().join("rnaa.toml"))?;
    request.verify_current_settings(&db, &rnaa_storage::Fence::never())?;
    let mut lease =
        JobLease::try_acquire(&db, rnaa_storage::jobs::JobStage::Normalize, None, &[])?.unwrap();
    let owned = lease.database();
    let digest = request.request.digest()?;
    owned.set_job_request(&digest)?;
    let mut generation = Generation::begin(&owned, OutputGroup::De)?;
    let path = generation.head().payload_path.join("counts.tsv");
    std::fs::write(&path, "old design result")?;
    let file = ManifestArtifact::snapshot("COUNTS", &path)?;
    let record = ArtifactRecord::local(db.project_id(), None, ArtifactKind::Counts, file);
    generation.seal(&[path], &digest)?;
    config.metadata.minimum_replicates = 3;
    db.set_project_config(&config)?;
    assert!(
        generation
            .commit(&[record], |db| request.verify_settings_catalog(db))
            .is_err()
    );
    assert!(
        db.generation_head(OutputGroup::De, db.project_id())?
            .is_none()
    );
    assert!(db.list_artifacts()?.is_empty());
    lease.finish(JobOutcome::Failed, Some("model policy changed"))?;
    Ok(())
}
#[test]
fn disk_edits_and_corr_input_path_changes_are_observed_without_changing_thread_policy() -> Result<()>
{
    let dir = tempfile::tempdir()?;
    let mut config = ProjectConfig::default();
    let db = Database::create(dir.path(), &config)?;
    config.save(&dir.path().join("rnaa.toml"))?;
    let mut request = plan(&config);
    request.policy = Some(ObservedConfig::corr(&config));
    request.verify_current_settings(&db, &rnaa_storage::Fence::never())?;
    config.corr.threads = 7;
    config.save(&dir.path().join("rnaa.toml"))?;
    request.verify_current_settings(&db, &rnaa_storage::Fence::never())?;
    config.corr.geneset = "genes:new-input.tsv".parse().unwrap();
    config.save(&dir.path().join("rnaa.toml"))?;
    assert!(
        request
            .verify_current_settings(&db, &rnaa_storage::Fence::never())
            .is_err()
    );
    request.verify_settings_catalog(&db)?;
    Ok(())
}

#[test]
fn module_options_fence_correlation_publication_but_not_de() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let mut config = ProjectConfig::default();
    config.corr.modules = Some(rnaa_storage::config::CorrModuleConfig {
        gmt_path: dir.path().join("pathways.gmt"),
        top_genes: 500,
        min_module_size: 25,
        neighbors: 20,
        permutations: 1000,
        seed: 42,
        pathway_min_size: 10,
        pathway_max_size: None,
        community_resolution: None,
    });
    let db = Database::create(dir.path(), &config)?;
    config.save(&dir.path().join("rnaa.toml"))?;
    let de = plan(&config);
    let mut corr = plan(&config);
    corr.policy = Some(ObservedConfig::corr(&config));
    corr.verify_current_settings(&db, &rnaa_storage::Fence::never())?;
    config.corr.modules.as_mut().unwrap().seed += 1;
    db.set_project_config(&config)?;
    config.save(&dir.path().join("rnaa.toml"))?;
    assert!(
        corr.verify_current_settings(&db, &rnaa_storage::Fence::never())
            .is_err()
    );
    de.verify_current_settings(&db, &rnaa_storage::Fence::never())?;
    Ok(())
}

#[test]
fn changing_external_matrix_selection_fences_correlation_publication() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let mut config = ProjectConfig::default();
    config.corr.matrix = Some(dir.path().join("first.tsv"));
    let db = Database::create(dir.path(), &config)?;
    config.save(&dir.path().join("rnaa.toml"))?;
    let mut request = plan(&config);
    request.policy = Some(ObservedConfig::corr(&config));
    request.verify_current_settings(&db, &rnaa_storage::Fence::never())?;
    config.corr.matrix = Some(dir.path().join("second.tsv"));
    db.set_project_config(&config)?;
    config.save(&dir.path().join("rnaa.toml"))?;
    assert!(
        request
            .verify_current_settings(&db, &rnaa_storage::Fence::never())
            .is_err()
    );
    Ok(())
}
