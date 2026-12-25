//! Run the CLI over frozen public yeast reads and independent R expectations.
use crate::support::project::run_record;
use crate::support::quant::record_raw;
use anyhow::{Context, Result};
use rnaa_bench::setup::rnaa;
use rnaa_storage::{Database, ProjectConfig, ProjectPaths, RunRecord, RunState};
use std::{collections::BTreeMap, fs, path::Path};

const FIXTURE: &str = "../../validation/scientific/yeast_reads";

fn prepare(root: &Path, input: &Path, binary: &Path) -> Result<()> {
    rnaa(binary, root, &["init"])?;
    let paths = ProjectPaths::new(root);
    let db = Database::open(root)?;
    let mut config = ProjectConfig::load(&paths.config_path)?;
    config.resources.pool_root = root.join("resources").display().to_string();
    config.resources.cpu_threads = 2;
    config.refs.custom_cdna = input.join("transcripts.fa").display().to_string();
    config.refs.custom_gtf = input.join("annotation.gtf").display().to_string();
    config.refs.index_k = 31;
    config.quant.preprocess = false;
    config.quant.unique_counts = true;
    config.quant.single_fragment_length = 200.0;
    config.quant.single_fragment_sd = 20.0;
    config.deseq2.design = "~ condition".into();
    config.deseq2.counts_from_abundance = rnaa_storage::config::CountMode::No;
    config.save(&paths.config_path)?;
    db.set_project_config(&config)?;

    let sheet = input.join("samples.tsv");
    let mut reader = crate::support::tables::tsv_reader().from_path(&sheet)?;
    for row in reader.records() {
        let row = row?;
        let (run, condition) = (&row[0], &row[1]);
        db.upsert_run(&RunRecord {
            sample_accession: Some(run.into()),
            metadata: BTreeMap::from([("condition".into(), condition.into())]),
            ..run_record(db.project_id(), "PRJNA675088", run, RunState::Verified)
        })?;
        let name = format!("{run}.fastq.gz");
        let raw = paths.raw_run_dir(run).join(&name);
        fs::create_dir_all(paths.raw_run_dir(run))?;
        fs::copy(input.join(name), &raw)?;
        record_raw(&db, run, &raw);
    }
    fs::copy(sheet, paths.samplesheet_path())?;
    Ok(())
}

fn compare(actual: &Path, expected: &Path, tolerance: f64) -> Result<()> {
    let mut expected = crate::support::tables::tsv_reader().from_path(expected)?;
    let mut actual = crate::support::tables::tsv_reader().from_path(actual)?;
    let fields = actual.headers()?.clone();
    let columns = expected
        .headers()?
        .iter()
        .map(|name| {
            fields
                .iter()
                .position(|field| field == name)
                .with_context(|| format!("missing {name}"))
        })
        .collect::<Result<Vec<_>>>()?;
    let rows = actual.records().collect::<csv::Result<Vec<_>>>()?;
    let reference = expected.records().collect::<csv::Result<Vec<_>>>()?;
    assert_eq!(rows.len(), reference.len());
    for (row, oracle) in rows.iter().zip(reference.iter()) {
        assert_eq!(&row[0], &oracle[0]);
        for (&column, want) in columns.iter().skip(1).zip(oracle.iter().skip(1)) {
            let got = &row[column];
            if want == "NA" {
                assert!(
                    matches!(got, "" | "NA" | "NaN"),
                    "{} {}: {got}",
                    &row[0],
                    &fields[column]
                );
            } else {
                let (got, want): (f64, f64) = (got.parse()?, want.parse()?);
                assert!(
                    (got - want).abs() <= tolerance * (1.0 + want.abs()),
                    "{} {}: observed {got}, expected {want}",
                    &row[0],
                    &fields[column]
                );
            }
        }
    }
    Ok(())
}

/// The exported matrices hold the tables of the runs, in the rows of the
/// count matrix. Each sample of this fixture has one run.
fn compare_unique(db: &Database, output: &Path) -> Result<()> {
    let read = |name: &str| -> Result<Vec<csv::StringRecord>> {
        Ok(crate::support::tables::tsv_reader()
            .has_headers(false)
            .from_path(output.join(name))?
            .into_records()
            .collect::<csv::Result<_>>()?)
    };
    let counts = read("de/gene_counts.tsv")?;
    let mut total = 0;
    for (side, name) in ["de/unique_forward.tsv", "de/unique_reverse.tsv"]
        .into_iter()
        .enumerate()
    {
        let matrix = read(name)?;
        assert_eq!(matrix[0], counts[0]);
        assert_eq!(matrix.len(), counts.len());
        for (column, run) in matrix[0].iter().enumerate().skip(1) {
            let head = db
                .generation_head(rnaa_storage::generations::OutputGroup::Quant, run)?
                .context("missing quantification")?;
            let table = db
                .generation_output_artifacts(&head)?
                .into_iter()
                .find(|file| file.kind == "UNIQUE_COUNTS")
                .context("missing unique counts")?;
            let mut genes = BTreeMap::new();
            rnaa_formats::unique_counts::visit(
                fs::File::open(table.path)?,
                &rnaa_storage::Fence::never(),
                |(gene, counts)| {
                    genes.insert(gene.to_owned(), counts[side]);
                    Ok(())
                },
            )?;
            for (row, count) in matrix.iter().zip(&counts).skip(1) {
                assert_eq!(row[0], count[0]);
                let value: u64 = row[column].parse()?;
                assert_eq!(value, genes[&row[0]], "{run} {}", &row[0]);
                total += value;
            }
        }
    }
    assert!(total > 0);
    Ok(())
}

fn compare_wald(actual: &Path, expected: &Path) -> Result<()> {
    let read = |file: &Path| -> Result<Vec<BTreeMap<String, String>>> {
        Ok(crate::support::tables::tsv_reader()
            .from_path(file)?
            .deserialize()
            .collect::<csv::Result<_>>()?)
    };
    let actual = read(actual)?;
    let expected = read(expected)?;
    assert_eq!(actual.len(), expected.len());
    for (actual, expected) in actual.iter().zip(&expected) {
        let gene = &actual["gene_id"];
        assert_eq!(gene, &expected["gene_id"]);
        let observed_mean: f64 = actual["baseMean"].parse()?;
        let expected_mean: f64 = expected["baseMean"].parse()?;
        assert!(
            (observed_mean - expected_mean).abs() <= 1e-9 * (1.0 + expected_mean.abs()),
            "{gene}"
        );
        for name in ["log2FoldChange", "lfcSE", "stat", "pvalue", "padj"] {
            let parse = |value: &str| -> Result<Option<f64>> {
                if matches!(value, "" | "NA") {
                    return Ok(None);
                }
                let value: f64 = value.parse()?;
                assert!(value.is_finite(), "{gene} {name}");
                Ok(Some(value))
            };
            let got = parse(&actual[name])?;
            let want = parse(&expected[name])?;
            assert_eq!(got.is_some(), want.is_some(), "{gene} {name} missingness");
            if name == "padj" {
                for alpha in [0.05, 0.10] {
                    assert_eq!(
                        got.is_some_and(|p| p < alpha),
                        want.is_some_and(|p| p < alpha),
                        "{gene} significance at alpha {alpha}"
                    );
                }
            }
        }
    }
    Ok(())
}

#[test]
fn public_yeast_reads_match_exact_assignments_and_r() -> Result<()> {
    let input = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join(FIXTURE)
        .canonicalize()?;
    let provenance: serde_json::Value =
        serde_json::from_slice(&fs::read(input.join("provenance.json"))?)?;
    for (file, proof) in provenance["files"]
        .as_object()
        .context("missing fixture checksums")?
    {
        let digest =
            rnaa_storage::util::file_checksum::<rnaa_storage::util::Sha256>(&input.join(file))?;
        assert_eq!(Some(digest.as_str()), proof["sha256"].as_str(), "{file}");
    }
    let work = tempfile::tempdir()?;
    let binary = Path::new(env!("CARGO_BIN_EXE_rnaa"));
    let root = work.path();
    prepare(root, &input, binary)?;
    rnaa(binary, root, &["refs", "prepare"])?;
    rnaa(binary, root, &["quant"])?;
    rnaa(binary, root, &["report", "--project"])?;
    let report = fs::read_to_string(root.join("reports/project.md"))?;
    let db = Database::open(root)?;
    let quant = db.generation_heads_for_group(rnaa_storage::generations::OutputGroup::Quant)?;
    assert_eq!(quant.len(), 4);
    for head in quant {
        let info = db
            .generation_output_artifacts(&head)?
            .into_iter()
            .find(|file| file.kind == "RUN_INFO_JSON")
            .context("missing run info")?;
        let info: serde_json::Value = serde_json::from_reader(fs::File::open(info.path)?)?;
        let processed = info["n_processed"]
            .as_u64()
            .context("missing processed reads")?;
        let mapped = info["n_pseudoaligned"]
            .as_u64()
            .context("missing mapped reads")?;
        let rate = format!(
            "{:.1}% ({mapped}/{processed})",
            100.0 * mapped as f64 / processed as f64
        );
        assert!(
            report
                .lines()
                .any(|line| line.starts_with(&format!("| {} |", head.subject))
                    && line.contains(&rate)
                    && line.contains(&head.generation_id))
        );
    }
    rnaa(
        binary,
        root,
        &["deseq2", "--contrast", "condition", "Cordycepin", "DMSO"],
    )?;
    rnaa(
        binary,
        root,
        &[
            "corr",
            "--adjust",
            "none",
            "--method",
            "spearman",
            "--out",
            "dense",
            "--geneset",
            "all",
        ],
    )?;
    let stdout = rnaa(
        binary,
        root,
        &["export", "--format", "tsv", "--what", "all"],
    )?;
    let output = stdout
        .lines()
        .filter_map(|line| line.split_once('\t'))
        .map(|(_, value)| Path::new(value))
        .find(|path| path.is_dir())
        .context("missing export directory")?;
    let manifest: serde_json::Value = serde_json::from_slice(&fs::read(
        output.join("provenance/de/deseq2_manifest.json"),
    )?)?;
    let mut models =
        crate::support::tables::tsv_reader().from_path(input.join("missingness_models.tsv"))?;
    let wald = models
        .records()
        .next()
        .context("missing yeast reference fit")??;
    assert_eq!(&wald[0], "wald");
    assert_eq!(
        manifest["parameters"]["dispersion_fit"]["selected"],
        &wald[1]
    );
    let execution = &manifest["parameters"]["execution_metrics"];
    assert!(execution["wall_ns"].as_u64().is_some_and(|ns| ns > 0));
    assert_eq!(execution["process_delta"]["phases"]["de.fit"]["calls"], 1);
    assert_eq!(
        execution["process_delta"]["phases"]["de.cohort_qc"]["calls"],
        1
    );
    let similarity = &manifest["parameters"]["cohort_qc"]["similarity"];
    let qc_samples = similarity["samples"]
        .as_array()
        .context("missing cohort QC")?;
    assert_eq!(qc_samples.len(), 4);
    assert!(qc_samples.iter().all(|sample| {
        sample["median_peer_r"].is_number()
            && sample["pc_scores"]
                .as_array()
                .is_some_and(|pcs| pcs.len() == 3)
    }));
    if let Some(destination) = std::env::var_os("RNAA_YEAST_ACTUAL") {
        let destination = Path::new(&destination);
        fs::create_dir_all(destination)?;
        for (reported, fixture) in [
            ("de/gene_counts.tsv", "counts.tsv"),
            ("de/gene_norm_counts.tsv", "normalized.tsv"),
            ("de/vst.tsv", "vst.tsv"),
            ("de/de_condition_Cordycepin_vs_DMSO.tsv", "wald.tsv"),
            ("corr/corr_dense.tsv", "spearman.tsv"),
            ("provenance/de/deseq2_manifest.json", "manifest.json"),
        ] {
            fs::copy(output.join(reported), destination.join(fixture))?;
        }
    }
    for (name, oracle, tolerance) in [
        ("de/gene_counts.tsv", "counts.tsv", 0.0),
        ("de/gene_norm_counts.tsv", "normalized.tsv", 1e-9),
        ("corr/corr_dense.tsv", "spearman.tsv", 1e-12),
    ] {
        compare(&output.join(name), &input.join(oracle), tolerance)
            .with_context(|| name.to_owned())?;
    }
    compare_unique(&db, output)?;
    // The sparse fixture has measurable local-trend differences. Exact Wald
    // parity gets its own gate on the airway and GTEx cohorts.
    compare_wald(
        &output.join("de/de_condition_Cordycepin_vs_DMSO.tsv"),
        &input.join("wald.tsv"),
    )?;
    Ok(())
}
