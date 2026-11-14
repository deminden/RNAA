//! Native CLI over simulated legacy storage; actual published-version execution
//! is qualified separately, never inferred from this controlled producer fixture.
#[path = "support/commands.rs"]
mod commands;
#[path = "abundance_analysis_integration/legacy.rs"]
mod legacy;
#[path = "support/native_count_fixture.rs"]
mod native;
use anyhow::{Context, Result};
use commands::{command, success};
use rnaa_core::{
    ProjectConfig, generations::OutputGroup, resources::ResourcePool, util::compute_sha256,
};
use std::collections::BTreeMap;

#[test]
fn normalization_reads_original_local_and_extensionless_shared_abundance_without_requantifying()
-> Result<()> {
    let mut expected = None;
    for route in ["original", "local", "shared"] {
        let root = tempfile::tempdir()?;
        let (paths, db) = native::setup(root.path());
        success(root.path(), &["quant"]);
        let originals = legacy::install(&db, &paths)?;
        let files = legacy::original_files(&originals)?;
        let heads = db.generation_heads_for_group(OutputGroup::Quant)?;
        let mut config = ProjectConfig::load(&paths.config_path)?;
        config.deseq2.counts_from_abundance = "no".into();
        config.deseq2.transform = "vst".into();
        if route != "shared" {
            config.storage.shared_root.clear();
        }
        config.save(&paths.config_path)?;
        db.set_project_config(&config)?;
        if route != "original" {
            let mut args = vec!["storage", "migrate-formats", "--apply"];
            for head in &heads {
                args.extend(["--generation", &head.generation_id]);
            }
            let output = command(root.path(), &args);
            assert!(
                output.status.success(),
                "migration: {}\n{}",
                String::from_utf8_lossy(&output.stdout),
                String::from_utf8_lossy(&output.stderr)
            );
        }
        success(root.path(), &["normalize"]);
        let head = db
            .generation_head(OutputGroup::De, db.project_id())?
            .context("DE head missing")?;
        assert!(db.verify_generation_head(&head)?);
        let directory = head.paths(&paths)?.de_project_dir(db.project_id());
        let mut hashes = BTreeMap::new();
        for name in [
            "gene_counts.h5",
            "gene_norm_counts.h5",
            "size_factors.h5",
            "vst.h5",
        ] {
            hashes.insert(name, compute_sha256(&directory.join(name))?);
        }
        if let Some((key, original)) = &expected {
            assert_eq!(
                &head.request_sha256, key,
                "input storage changed the scientific request"
            );
            assert_eq!(
                &hashes, original,
                "native numerical outputs changed for {route}"
            );
        } else {
            expected = Some((head.request_sha256.clone(), hashes));
        }
        let events = db.list_events(1000)?;
        let admitted = events
            .iter()
            .filter(|event| event.message == "abundance input resources admitted")
            .collect::<Vec<_>>();
        assert_eq!(
            admitted.len(),
            1,
            "must perform actual native work, not cache reuse"
        );
        let conversions = admitted[0].context["conversions"]
            .as_array()
            .context("conversion trace missing")?;
        assert_eq!(
            conversions.len(),
            if route == "original" { 0 } else { heads.len() }
        );
        for conversion in conversions {
            assert_eq!(
                conversion["physical"]["path"]
                    .as_str()
                    .context("physical path missing")?
                    .ends_with(".h5"),
                route == "local"
            );
            if route == "shared" {
                assert_eq!(conversion["shared_state"], "COMMITTED");
            }
        }
        let native_events = events
            .iter()
            .filter(|event| event.stage == "normalize" && event.message == "stage started")
            .count();
        assert_eq!(native_events, 1);
        success(
            root.path(),
            &["export", "--what", "counts", "--require-current"],
        );
        success(root.path(), &["normalize"]);
        assert_eq!(
            db.generation_head(OutputGroup::De, db.project_id())?
                .context("reused head missing")?,
            head
        );
        assert_eq!(
            db.list_events(1000)?
                .iter()
                .filter(|event| event.message == "abundance input resources admitted")
                .count(),
            1
        );
        assert_eq!(db.generation_heads_for_group(OutputGroup::Quant)?, heads);
        assert_eq!(legacy::original_files(&originals)?, files);
        for old in &originals {
            assert!(db.verify_generation_head(old)?);
        }
        assert!(
            ResourcePool::open(&paths.root.join("pool"))?
                .snapshot()?
                .reservations
                .is_empty()
        );
    }
    Ok(())
}
