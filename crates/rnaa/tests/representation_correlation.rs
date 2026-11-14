//! Real CLI/native count workflow consuming a controlled sealed legacy matrix.
//! The legacy text is a storage fixture, not a claimed DE fit or parity oracle.
#[path = "support/commands.rs"]
mod commands;
#[path = "support/native_count_fixture.rs"]
mod native_fixture;
#[path = "../../rnaa-stages/tests/scientific_representation_inputs/producer.rs"]
mod producer;
use anyhow::{Context, Result};
use rnaa_core::{
    Database,
    generations::{GenerationHead, OutputGroup},
};
use std::{fs, path::Path};

fn command(root: &Path, args: &[&str]) -> std::process::Output {
    std::process::Command::new(env!("CARGO_BIN_EXE_rnaa"))
        .arg("--root")
        .arg(root)
        .args(args)
        .env_remove("RNAA_SHARED_ROOT")
        .output()
        .unwrap()
}
fn success(root: &Path, args: &[&str]) {
    let result = command(root, args);
    assert!(
        result.status.success(),
        "{args:?}: {}\n{}",
        String::from_utf8_lossy(&result.stdout),
        String::from_utf8_lossy(&result.stderr)
    );
}

fn corr(root: &Path, matrix: &str, method: &str, out: &str) {
    success(
        root,
        &[
            "corr",
            "--matrix",
            matrix,
            "--adjust",
            "none",
            "--geneset",
            "all",
            "--method",
            method,
            "--out",
            out,
        ],
    );
}
fn adjusted(db: &Database, head: &GenerationHead) -> Result<Vec<u8>> {
    let file = db
        .generation_output_artifacts(head)?
        .into_iter()
        .find(|f| f.kind == "ADJUSTED_MATRIX")
        .context("adjusted output missing")?;
    assert!(file.matches_file()?);
    Ok(fs::read(file.path)?)
}
fn corr_head(db: &Database) -> Result<GenerationHead> {
    db.generation_head(OutputGroup::Corr, db.project_id())?
        .context("correlation head missing")
}

#[test]
fn normal_correlation_reads_local_then_shared_conversions_and_rejects_damaged_authority()
-> Result<()> {
    let root = tempfile::tempdir()?;
    let (paths, db) = native_fixture::setup(root.path());
    success(root.path(), &["quant", "--fastq-retention", "none"]);
    // Count publication used an explicit fixture store. Disable automatic
    // sharing for the first format migration, then enable it explicitly below.
    let mut config = rnaa_core::ProjectConfig::load(&paths.config_path)?;
    config.storage.shared_root.clear();
    config.save(&paths.config_path)?;
    db.set_project_config(&config)?;
    let quant_heads = db.generation_heads_for_group(OutputGroup::Quant)?;
    assert_eq!(quant_heads.len(), 8);
    let samples = db
        .list_active_runs()?
        .iter()
        .map(rnaa_core::cohorts::BiologicalSample::for_run)
        .map(|sample| sample.map(|s| s.id))
        .collect::<Result<Vec<_>>>()?;
    let mut text = format!("gene_id\t{}\n", samples.join("\t"));
    for gene in 0..3 {
        let values = (0..samples.len())
            .map(|i| match gene {
                0 => i + 1,
                1 => (i + 1).pow(2),
                _ => samples.len() - i,
            })
            .map(|v| v.to_string())
            .collect::<Vec<_>>();
        text.push_str(&format!("controlled_gene{gene}\t{}\n", values.join("\t")));
    }
    let (legacy, original) = producer::publish(&db, false, &text)?;
    let generation = legacy.generation_id.as_str();
    corr(root.path(), &original.path, "pearson", "edges:topk=1");
    let baseline = corr_head(&db)?;
    let expected = adjusted(&db, &baseline)?;
    assert!(
        !db.list_events(1000)?
            .iter()
            .any(|event| event.message == "converted adjustment resources admitted")
    );
    success(
        root.path(),
        &[
            "storage",
            "migrate-formats",
            "--apply",
            "--generation",
            generation,
        ],
    );
    corr(root.path(), &original.path, "spearman", "edges:topk=1");
    let local = corr_head(&db)?;
    assert_ne!(
        local.generation_id, baseline.generation_id,
        "the changed method must genuinely compute"
    );
    assert_eq!(adjusted(&db, &local)?, expected);
    let local_events = db.list_events(1000)?;
    let local_read = local_events
        .iter()
        .find(|event| event.message == "converted adjustment resources admitted")
        .context("normal CLI did not consume its local conversion")?;
    assert!(local_read.context["conversion"]["shared_state"].is_null());
    for phase in ["header", "model"] {
        assert!(
            local_events.iter().any(
                |event| event.message == "converted input resources admitted"
                    && event.context["phase"] == phase
                    && event.context["conversion"]["shared_state"].is_null()
            ),
            "normal CLI did not consume converted {phase}"
        );
    }
    let operation = local_read.context["conversion"]["operation_id"]
        .as_str()
        .context("conversion operation missing")?
        .to_owned();
    let shared = root.path().join("shared");
    success(
        root.path(),
        &[
            "storage",
            "migrate-formats",
            "--apply",
            "--generation",
            generation,
            "--shared-root",
            shared.to_str().unwrap(),
        ],
    );
    corr(root.path(), &original.path, "pearson", "dense");
    let shared_head = corr_head(&db)?;
    assert_ne!(shared_head.generation_id, local.generation_id);
    assert_eq!(adjusted(&db, &shared_head)?, expected);
    let events = db.list_events(1000)?;
    let reads = events
        .iter()
        .filter(|event| event.message == "converted adjustment resources admitted")
        .collect::<Vec<_>>();
    assert_eq!(reads.len(), 2);
    for phase in ["header", "model"] {
        assert!(
            events.iter().any(
                |event| event.message == "converted input resources admitted"
                    && event.context["phase"] == phase
                    && event.context["conversion"]["shared_state"] == "COMMITTED"
            ),
            "normal CLI did not consume shared converted {phase}"
        );
    }
    let shared_read = reads
        .iter()
        .find(|event| event.context["conversion"]["shared_state"] == "COMMITTED")
        .context("normal CLI did not consume its shared conversion")?;
    assert_eq!(shared_read.context["conversion"]["operation_id"], operation);
    let physical = shared_read.context["conversion"]["physical"]["path"]
        .as_str()
        .context("physical read witness missing")?;
    assert!(Path::new(physical).extension().is_none());
    assert_ne!(
        shared_read.context["conversion"]["physical"]["checksum"],
        original.checksum
    );
    assert!(original.matches_file()?);
    assert_eq!(fs::read_to_string(&original.path)?, text);
    assert_eq!(
        db.generation_head(OutputGroup::De, db.project_id())?,
        Some(legacy.clone())
    );
    assert_eq!(
        db.generation_heads_for_group(OutputGroup::Quant)?,
        quant_heads
    );
    for head in [&legacy, &baseline, &local, &shared_head] {
        assert!(db.verify_generation_head(head)?);
    }
    let heads = db.generation_heads()?;
    let converted_phases = events
        .iter()
        .filter(|event| event.message == "converted input resources admitted")
        .count();
    corr(root.path(), &original.path, "pearson", "dense");
    assert_eq!(db.generation_heads()?, heads);
    assert_eq!(
        db.list_events(1000)?
            .iter()
            .filter(|event| event.message == "converted adjustment resources admitted")
            .count(),
        2,
        "healthy reuse must not invoke another adjustment"
    );
    assert_eq!(
        db.list_events(1000)?
            .iter()
            .filter(|event| event.message == "converted input resources admitted")
            .count(),
        converted_phases,
        "healthy cache reuse must not decode another header or construct another model"
    );
    rusqlite::Connection::open(db.path())?.execute(
        "UPDATE generation_shared_representations SET descriptor_sha256=?1 WHERE operation_id=?2",
        rusqlite::params!["f".repeat(64), operation],
    )?;
    let failed = command(
        root.path(),
        &[
            "corr",
            "--matrix",
            &original.path,
            "--adjust",
            "none",
            "--geneset",
            "all",
            "--method",
            "kendall",
            "--out",
            "dense",
        ],
    );
    assert!(
        !failed.status.success(),
        "damaged required conversion must not fall back to the healthy original"
    );
    assert_eq!(db.generation_heads()?, heads);
    assert_eq!(adjusted(&db, &shared_head)?, expected);
    assert!(original.matches_file()?);
    Ok(())
}

#[test]
fn normal_cli_uses_converted_headers_models_and_selection_for_plain_and_annotated_inputs()
-> Result<()> {
    let root = tempfile::tempdir()?;
    let (paths, db) = native_fixture::setup(root.path());
    success(root.path(), &["quant", "--fastq-retention", "none"]);
    let mut config = rnaa_core::ProjectConfig::load(&paths.config_path)?;
    config.storage.shared_root.clear();
    config.save(&paths.config_path)?;
    db.set_project_config(&config)?;
    let quant = db.generation_heads_for_group(OutputGroup::Quant)?;
    let samples = db
        .list_active_runs()?
        .iter()
        .map(rnaa_core::cohorts::BiologicalSample::for_run)
        .map(|s| s.map(|s| s.id))
        .collect::<Result<Vec<_>>>()?;
    let text = |annotated: bool| {
        let mut text = format!(
            "gene_id\t{}{}\n",
            if annotated {
                "gene_symbol\tgene_biotype\t"
            } else {
                ""
            },
            samples.join("\t")
        );
        for gene in 0..3 {
            let values = (0..samples.len())
                .map(|sample| match gene {
                    0 => sample + 1,
                    1 => (sample + 1).pow(2),
                    _ => samples.len() - sample,
                })
                .map(|v| v.to_string())
                .collect::<Vec<_>>();
            text.push_str(&format!(
                "controlled_gene{gene}\t{}{}\n",
                if annotated {
                    "symbol\tprotein_coding\t"
                } else {
                    ""
                },
                values.join("\t")
            ));
        }
        text
    };
    let run = |matrix: &str, k: &str| {
        success(
            root.path(),
            &[
                "corr",
                "--matrix",
                matrix,
                "--adjust",
                "residualize",
                "--model",
                "~ condition",
                "--geneset",
                "topvar:2",
                "--method",
                "pearson",
                "--out",
                k,
            ],
        )
    };
    let data = |head: &GenerationHead| -> Result<Vec<Vec<u8>>> {
        let corr = head.payload_path.join("corr");
        Ok([
            "selected_matrix.h5",
            "adjusted_matrix.h5",
            "model_design.json",
        ]
        .iter()
        .map(|name| fs::read(corr.join(name)))
        .collect::<std::io::Result<Vec<_>>>()?)
    };
    let (plain, original_plain) = producer::publish(&db, false, &text(false))?;
    run(&original_plain.path, "edges:topk=1");
    let baseline = corr_head(&db)?;
    let expected = data(&baseline)?;
    let mut previous = baseline;
    for (index, annotated) in [false, true].into_iter().enumerate() {
        let (generation, original) = if annotated {
            producer::publish(&db, true, &text(true))?
        } else {
            (plain.clone(), original_plain.clone())
        };
        for shared in [false, true] {
            if shared {
                let store = root.path().join("shared-converted");
                success(
                    root.path(),
                    &[
                        "storage",
                        "migrate-formats",
                        "--apply",
                        "--generation",
                        &generation.generation_id,
                        "--shared-root",
                        store.to_str().unwrap(),
                    ],
                );
            } else {
                success(
                    root.path(),
                    &[
                        "storage",
                        "migrate-formats",
                        "--apply",
                        "--generation",
                        &generation.generation_id,
                    ],
                );
            }
            let k = format!("edges:topk={}", 2 + index * 2 + usize::from(shared));
            run(&original.path, &k);
            let head = corr_head(&db)?;
            assert_ne!(
                head.generation_id, previous.generation_id,
                "each changed request must compute"
            );
            assert_eq!(
                data(&head)?,
                expected,
                "annotated={annotated}, shared={shared}"
            );
            assert!(db.verify_generation_head(&head)?);
            let operation: String = rusqlite::Connection::open(db.path())?.query_row(
                "SELECT operation_id FROM generation_representations WHERE generation_id=?1 AND source_path=?2 AND state='COMMITTED'",
                rusqlite::params![generation.generation_id, original.path], |row| row.get(0))?;
            let events = db.list_events(2000)?;
            for phase in ["header", "model", "selection"] {
                assert!(
                    events.iter().any(|event| event.message
                        == "converted input resources admitted"
                        && event.context["phase"] == phase
                        && event.context["conversion"]["operation_id"] == operation
                        && event.context["conversion"]["annotated"] == annotated
                        && event.context["conversion"]["physical"]["checksum"]
                            != original.checksum
                        && event.context["conversion"]["shared_state"]
                            == if shared {
                                serde_json::json!("COMMITTED")
                            } else {
                                serde_json::Value::Null
                            }),
                    "normal CLI did not admit {phase}, annotated={annotated}, shared={shared}"
                );
            }
            let model_events = events
                .iter()
                .filter(|event| {
                    event.message == "converted input resources admitted"
                        && event.context["phase"] == "model"
                })
                .count();
            run(&original.path, &k);
            assert_eq!(corr_head(&db)?, head);
            assert_eq!(
                db.list_events(2000)?
                    .iter()
                    .filter(
                        |event| event.message == "converted input resources admitted"
                            && event.context["phase"] == "model"
                    )
                    .count(),
                model_events,
                "repeated converted requests must reuse the sealed model"
            );
            if !annotated {
                let mut saved = rnaa_core::ProjectConfig::load(&paths.config_path)?;
                let pool = saved.resources.pool_root.clone();
                let unavailable = root.path().join("unavailable-compute-pool");
                fs::write(&unavailable, b"not a directory")?;
                saved.resources.pool_root = unavailable.display().to_string();
                saved.save(&paths.config_path)?;
                db.set_project_config(&saved)?;
                let before = db
                    .list_events(2000)?
                    .iter()
                    .filter(|event| event.message == "converted input resources admitted")
                    .count();
                run(&original.path, &k);
                assert_eq!(corr_head(&db)?, head);
                assert_eq!(
                    db.list_events(2000)?
                        .iter()
                        .filter(|event| event.message == "converted input resources admitted")
                        .count(),
                    before,
                    "small healthy cache reuse must not open an unavailable compute pool"
                );
                saved.resources.pool_root = pool;
                saved.save(&paths.config_path)?;
                db.set_project_config(&saved)?;
            }
            assert!(original.matches_file()?);
            assert_eq!(fs::read_to_string(&original.path)?, text(annotated));
            assert_eq!(db.generation_heads_for_group(OutputGroup::Quant)?, quant);
            previous = head;
        }
    }
    Ok(())
}
