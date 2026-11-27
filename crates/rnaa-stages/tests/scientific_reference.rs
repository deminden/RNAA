//! Mandatory offline numerical gates against pinned independent scientific output.
#[path = "scientific_reference/correlation.rs"]
mod correlation;
#[path = "scientific_reference/import.rs"]
mod import;
#[path = "scientific_reference/modules.rs"]
mod modules;
#[path = "scientific_reference/workflows.rs"]
mod workflows;
use crate::support::{assert_close, read_table, reference};
use anyhow::{Context, Result};
use rnaa_stages::{
    analysis_request::{DeModel, deseq_request_with_plan_checked},
    corr::MetadataInputPlan,
    deseq2::{DeseqJob, RustDeseq2Runner},
};
use rnaa_storage::{ContrastSpec, Fence, ProjectConfig, ProjectPaths, ReferenceBundle};
use std::{collections::BTreeMap, fs, path::Path};

const DE_COLUMNS: &[&str] = &[
    "baseMean",
    "log2FoldChange",
    "lfcSE",
    "stat",
    "pvalue",
    "padj",
];

fn declared_abundances<'a>(
    paths: &ProjectPaths,
    counts: &[BTreeMap<String, String>],
    gene_column: &str,
    samples: impl IntoIterator<Item = &'a str>,
) -> Result<ReferenceBundle> {
    paths.ensure_layout()?;
    let mapping = paths.root.join("tx2gene.tsv");
    let mut map = String::from("transcript\tgene\n");
    for row in counts {
        let gene = &row[gene_column];
        map.push_str(&format!("t{gene}\t{gene}\n"));
    }
    fs::write(&mapping, map)?;
    for sample in samples {
        let directory = paths.quant_run_dir(sample);
        fs::create_dir_all(&directory)?;
        let values = counts
            .iter()
            .map(|row| row[sample].parse::<f64>())
            .collect::<std::result::Result<Vec<_>, _>>()?;
        let total = values.iter().sum::<f64>();
        let mut abundance = String::from("target_id\tlength\teff_length\test_counts\ttpm\n");
        for (row, count) in counts.iter().zip(values) {
            abundance.push_str(&format!(
                "t{}\t1000\t1000\t{count}\t{}\n",
                row[gene_column],
                count / total * 1e6
            ));
        }
        fs::write(directory.join("abundance.tsv"), abundance)?;
        fs::write(directory.join("rnaa_quant_import.json"), "{}")?;
    }
    Ok(ReferenceBundle {
        id: "oracle".into(),
        organism: "synthetic".into(),
        ensembl_release: "pinned".into(),
        cdna_path: mapping.clone(),
        gtf_path: mapping.clone(),
        kallisto_index_path: mapping.clone(),
        tx2gene_path: mapping.clone(),
        gene_annotation_path: None,
        manifest_path: mapping,
    })
}

fn de_parameters(directory: &Path) -> Result<serde_json::Value> {
    let manifest: rnaa_storage::StageManifest =
        serde_json::from_slice(&fs::read(directory.join("deseq2_manifest.json"))?)?;
    Ok(manifest.parameters)
}

fn fit_declared_counts(
    paths: &ProjectPaths,
    sheet: &Path,
    reference: &ReferenceBundle,
    config: &ProjectConfig,
    contrasts: &[ContrastSpec],
) -> Result<()> {
    let fence = Fence::never();
    let input = MetadataInputPlan::capture_checked(sheet, None, &fence)?;
    let request = deseq_request_with_plan_checked(
        paths,
        &input,
        DeModel {
            reference,
            design: &config.deseq2.design,
            contrasts,
        },
        config,
        "deseq2",
        &fence,
    )?;
    RustDeseq2Runner::default().deseq2(
        DeseqJob {
            project_id: "oracle",
            reference,
            request: &request,
            metadata: &input,
        },
        paths,
        config,
        None,
        &fence,
        |_| Ok(()),
    )?;
    Ok(())
}

#[test]
fn default_de_workflow_matches_r_deseq2_including_parametric_failure_local_fallback() -> Result<()>
{
    let oracle = reference("deseq2")?;
    let expected = read_table(&oracle.join("results_wald_ratio.tsv"))?;
    let counts = read_table(&oracle.join("counts.tsv"))?;
    let root = tempfile::tempdir()?;
    let paths = ProjectPaths::new(root.path());
    let samples = (1..=4).map(|i| format!("sample{i}")).collect::<Vec<_>>();
    let reference =
        declared_abundances(&paths, &counts, "gene", samples.iter().map(String::as_str))?;
    let sheet = root.path().join("samples.tsv");
    let mut metadata = String::from("run_accession\tcondition\n");
    for (i, sample) in samples.iter().enumerate() {
        metadata.push_str(&format!("{sample}\t{}\n", if i < 2 { "A" } else { "B" }));
    }
    fs::write(&sheet, metadata)?;
    let mut config = ProjectConfig::default();
    config.deseq2.design = "~ condition".into();
    let contrast = ContrastSpec::new(
        Some("B_vs_A".into()),
        "condition".into(),
        "B".into(),
        "A".into(),
    );
    fit_declared_counts(&paths, &sheet, &reference, &config, &[contrast])?;
    let directory = paths.de_project_dir("oracle");
    let actual = read_table(&directory.join("de_B_vs_A.h5"))?;
    assert_eq!(actual.len(), expected.len());
    for (row, expected) in actual.iter().zip(&expected) {
        assert_eq!(row["gene_id"], expected["gene"]);
        for &column in DE_COLUMNS {
            assert_close(
                row[column].parse()?,
                expected[column].parse()?,
                1e-8,
                1e-8,
                &format!("DESeq2 1.52.0 {} {column}", row["gene_id"]),
            );
        }
    }
    let actual = read_table(&directory.join("gene_norm_counts.h5"))?;
    let expected = read_table(&oracle.join("normalized_counts_ratio.tsv"))?;
    for (row, expected) in actual.iter().zip(expected) {
        assert_eq!(row["gene_id"], expected["gene"]);
        for sample in &samples {
            assert_close(
                row[sample].parse()?,
                expected[sample].parse()?,
                1e-10,
                1e-11,
                &format!("normalized counts {} {sample}", row["gene_id"]),
            );
        }
    }
    let actual = read_table(&directory.join("size_factors.h5"))?;
    let expected = read_table(&oracle.join("size_factors_ratio.tsv"))?;
    for (row, expected) in actual.iter().zip(expected) {
        assert_eq!(row["sample"], expected["sample"]);
        assert_close(
            row["size_factor"].parse()?,
            expected["size_factor"].parse()?,
            1e-12,
            1e-12,
            &format!("size factor {}", row["sample"]),
        );
    }
    let parameters = de_parameters(&directory)?;
    assert_eq!(parameters["dispersion_fit"]["selected"], "local");
    assert!(
        parameters["dispersion_fit"]["fallback_reason"]
            .as_str()
            .context("missing fallback evidence")?
            .contains("parametric")
    );
    Ok(())
}
