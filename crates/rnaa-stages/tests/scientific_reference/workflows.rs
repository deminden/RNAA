//! Public RNAA workflow versus independent R fits, including filtering/missingness.
use super::*;
use rnaa_formats::delimited::Tables;
use rnaa_storage::config::{Deseq2Config, LfcAlternative, LfcShrinkage, WaldThreshold};
use rnaa_storage::metadata::{ColumnSpec, ColumnType};
use std::path::PathBuf;

fn compare_tables(actual: &Path, expected: &Path, columns: &[&str], label: &str) -> Result<()> {
    let actual = read_table(actual)?;
    let expected = read_table(expected)?;
    assert_eq!(actual.len(), expected.len(), "{label}: row count");
    let actual = actual
        .iter()
        .map(|row| (&row["gene_id"], row))
        .collect::<std::collections::BTreeMap<_, _>>();
    for row in &expected {
        let gene = &row["gene_id"];
        let observed = actual.get(gene).context("missing oracle gene")?;
        for &column in columns {
            let expected = &row[column];
            let actual = &observed[column];
            let label = format!("{label} {gene} {column}");
            if expected == "NA" || expected == "NaN" {
                assert!(
                    actual.is_empty() || actual == "NA" || actual == "NaN",
                    "{label}: expected undefined, got {actual}"
                );
            } else {
                let tolerance = if columns.contains(&"log2FoldChange") {
                    1e-7
                } else {
                    1e-9
                };
                assert_close(
                    actual.parse()?,
                    expected.parse()?,
                    tolerance,
                    tolerance,
                    &label,
                );
            }
        }
    }
    Ok(())
}

fn fit_case(
    input: &Path,
    design: &str,
    configure: impl FnOnce(&mut Deseq2Config),
) -> Result<(tempfile::TempDir, PathBuf)> {
    let counts = read_table(&input.join("counts.tsv"))?;
    let sheet = input.join("metadata.tsv");
    let metadata = read_table(&sheet)?;
    let root = tempfile::tempdir()?;
    let paths = ProjectPaths::new(root.path());
    let reference = declared_abundances(
        &paths,
        &counts,
        "gene_id",
        metadata.iter().map(|row| row["run_accession"].as_str()),
    )?;
    let mut config = ProjectConfig::default();
    config.deseq2.design = design.into();
    configure(&mut config.deseq2);
    config
        .metadata
        .columns
        .insert("age".into(), ColumnSpec::new(ColumnType::Numeric));
    if metadata.first().is_some_and(|row| row.contains_key("cell")) {
        config
            .metadata
            .columns
            .insert("cell".into(), ColumnSpec::new(ColumnType::Factor));
    }
    let contrasts = [("B_vs_A", "B", "A"), ("A_vs_B", "A", "B")]
        .into_iter()
        .map(|(name, a, b)| {
            ContrastSpec::new(Some(name.into()), "condition".into(), a.into(), b.into())
        })
        .collect::<Vec<_>>();
    fit_declared_counts(&paths, &sheet, &reference, &config, &contrasts)?;
    Ok((root, paths.de_project_dir("oracle")))
}

fn compare_case(directory: &Path, input: &Path, oracle: &Path, case: &str) -> Result<()> {
    for direction in ["B_vs_A", "A_vs_B"] {
        compare_tables(
            &directory.join(format!("de_{direction}.h5")),
            &oracle.join(format!("{direction}.tsv")),
            DE_COLUMNS,
            &format!("{case} {direction}"),
        )?;
    }
    compare_expression(directory, input, oracle, case)
}

fn compare_expression(directory: &Path, input: &Path, oracle: &Path, case: &str) -> Result<()> {
    let metadata = read_table(&input.join("metadata.tsv"))?;
    let samples = metadata
        .iter()
        .map(|row| row["run_accession"].as_str())
        .collect::<Vec<_>>();
    compare_tables(
        &directory.join("gene_norm_counts.h5"),
        &oracle.join("normalized_counts.tsv"),
        &samples,
        &format!("{case} normalized counts"),
    )?;
    compare_tables(
        &directory.join("vst.h5"),
        &oracle.join("vst.tsv"),
        &samples,
        &format!("{case} VST"),
    )?;
    let actual = read_table(&directory.join("size_factors.h5"))?;
    let expected = read_table(&oracle.join("size_factors.tsv"))?;
    assert_eq!(actual.len(), expected.len());
    for (actual, expected) in actual.iter().zip(&expected) {
        assert_eq!(actual["sample"], expected["sample"]);
        assert_close(
            actual["size_factor"].parse()?,
            expected["size_factor"].parse()?,
            1e-12,
            1e-12,
            &format!("{case} size factor {}", actual["sample"]),
        );
    }
    Ok(())
}

fn run_case(case: &str, design: &str) -> Result<()> {
    let oracle = reference("de_workflows")?.join(case);
    let (_root, directory) = fit_case(&oracle, design, |_| {})?;
    compare_case(&directory, &oracle, &oracle, case)
}

#[test]
fn real_airway_counts_against_r_reference() -> Result<()> {
    let input = reference("airway")?;
    for (case, design) in [
        ("unpaired", "~ condition"),
        ("cell_blocked", "~ cell + condition"),
    ] {
        let (_root, directory) = fit_case(&input, design, |_| {})?;
        let oracle = input.join(case);
        write_airway_diagnostics(&directory, case)?;
        let parameters = de_parameters(&directory)?;
        let fit = fs::read_to_string(oracle.join("fit.tsv"))?;
        let expected_fit = fit
            .lines()
            .find_map(|line| line.strip_prefix("fit_type\t"))
            .context("missing R dispersion fit type")?;
        assert_eq!(parameters["dispersion_fit"]["selected"], expected_fit);
        if case == "unpaired" {
            compare_case(&directory, &input, &oracle, case)?;
        } else {
            // The fitted Wald statistics differ for this design. See WP3.md.
            compare_expression(&directory, &input, &oracle, case)?;
            for direction in ["B_vs_A", "A_vs_B"] {
                let observed = read_table(&directory.join(format!("de_{direction}.h5")))?;
                let expected = read_table(&oracle.join(format!("{direction}.tsv")))?;
                let missing_genes = |rows: Vec<std::collections::BTreeMap<String, String>>| {
                    rows.into_iter()
                        .filter(|row| row["pvalue"].is_empty() || row["pvalue"] == "NA")
                        .map(|mut row| row.remove("gene_id").unwrap())
                        .collect::<std::collections::BTreeSet<_>>()
                };
                assert_eq!(
                    missing_genes(observed),
                    missing_genes(expected),
                    "{direction}"
                );
            }
        }
    }
    Ok(())
}

#[test]
fn real_gtex_replacement_matches_r_for_wald_and_lrt() -> Result<()> {
    let input = reference("gtex")?;
    let original = input.join("without_replacement");
    let fit = fs::read_to_string(original.join("fit.tsv"))?;
    let expected_fit = fit
        .lines()
        .find_map(|line| line.strip_prefix("fit_type\t"))
        .context("missing R dispersion fit type")?;
    let replacement = read_table(&input.join("replacement.tsv"))?;
    for (reduced, suffix, column) in [
        (None, "", "replaced"),
        (Some("~ 1"), "_lrt", "lrt_replaced"),
    ] {
        let (_root, directory) = fit_case(&input, "~ condition", |de| {
            de.reduced_design = reduced.map(str::to_owned)
        })?;
        for direction in ["B_vs_A", "A_vs_B"] {
            compare_tables(
                &directory.join(format!("de_{direction}.h5")),
                &input.join(format!("with_replacement/{direction}{suffix}.tsv")),
                DE_COLUMNS,
                &format!("GTEx {direction}{suffix}"),
            )?;
        }
        compare_expression(&directory, &input, &original, "GTEx original counts")?;
        let parameters = de_parameters(&directory)?;
        assert_eq!(parameters["dispersion_fit"]["selected"], expected_fit);
        assert_eq!(
            parameters["outlier_policy"],
            "cooks_replacement_min_replicates_7_then_cutoff"
        );
        let refitted = replacement
            .iter()
            .filter(|row| row[column] == "TRUE")
            .count();
        assert!(refitted > 0);
        assert_eq!(parameters["outlier_refitted_genes"], refitted);
        if let Some(output) = std::env::var_os("RNAA_GTEX_ACTUAL") {
            write_diagnostics(
                &directory,
                &Path::new(&output).join(if reduced.is_some() { "lrt" } else { "wald" }),
            )?;
        }
    }
    Ok(())
}

#[test]
fn independent_filter_alpha_matches_r_on_real_counts() -> Result<()> {
    let input = reference("airway")?;
    for alpha in [0.05, 0.20] {
        let (_root, directory) = fit_case(&input, "~ condition", |de| {
            de.independent_filter_alpha = Some(alpha)
        })?;
        compare_tables(
            &directory.join("de_B_vs_A.h5"),
            &input.join(format!("unpaired/B_vs_A_alpha_{alpha:.2}.tsv")),
            DE_COLUMNS,
            &format!("airway alpha {alpha}"),
        )?;
        let parameters = de_parameters(&directory)?;
        assert_eq!(parameters["independent_filter_alpha"], alpha);
    }
    Ok(())
}

#[test]
fn wald_fold_change_threshold_matches_r_on_real_counts() -> Result<()> {
    let input = reference("airway")?;
    for (alternative, name, directions) in [
        (LfcAlternative::GreaterAbs, "greaterAbs", &["B_vs_A"][..]),
        (LfcAlternative::LessAbs, "lessAbs", &["B_vs_A"][..]),
        (
            LfcAlternative::Greater,
            "greater",
            &["B_vs_A", "A_vs_B"][..],
        ),
        (LfcAlternative::Less, "less", &["B_vs_A", "A_vs_B"][..]),
    ] {
        let threshold = WaldThreshold {
            log2_fold_change: 0.5,
            alternative,
        };
        let (_root, directory) = fit_case(&input, "~ condition", |de| {
            de.wald_threshold = Some(threshold)
        })?;
        for direction in directions {
            compare_tables(
                &directory.join(format!("de_{direction}.h5")),
                &input.join(format!("unpaired/{direction}_lfc_{name}.tsv")),
                DE_COLUMNS,
                &format!("airway lfc {name} {direction}"),
            )?;
        }
        let parameters = de_parameters(&directory)?;
        assert_eq!(
            parameters["wald_threshold"],
            serde_json::to_value(threshold)?
        );
    }
    Ok(())
}

#[test]
fn likelihood_ratio_matches_r_on_real_counts() -> Result<()> {
    let input = reference("airway")?;
    let (_root, directory) = fit_case(&input, "~ condition", |de| {
        de.reduced_design = Some("~ 1".into())
    })?;
    for direction in ["B_vs_A", "A_vs_B"] {
        compare_tables(
            &directory.join(format!("de_{direction}.h5")),
            &input.join(format!("unpaired/{direction}_lrt.tsv")),
            DE_COLUMNS,
            &format!("airway likelihood ratio {direction}"),
        )?;
    }
    let parameters = de_parameters(&directory)?;
    assert_eq!(parameters["reduced_design"], "~ 1");
    assert_eq!(parameters["test"], "likelihood_ratio");
    Ok(())
}

#[test]
fn ashr_fold_change_shrinkage_matches_r() -> Result<()> {
    let input = reference("airway")?;
    let (_root, directory) = fit_case(&input, "~ condition", |de| {
        de.lfc_shrinkage = Some(LfcShrinkage::Ashr)
    })?;
    for direction in ["B_vs_A", "A_vs_B"] {
        let observed = directory.join(format!("de_{direction}.h5"));
        compare_tables(
            &observed,
            &input.join(format!("unpaired/{direction}_ashr.tsv")),
            &["baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj"],
            direction,
        )?;
        compare_tables(
            &observed,
            &input.join(format!("unpaired/{direction}.tsv")),
            &["stat"],
            direction,
        )?;
    }
    let parameters = de_parameters(&directory)?;
    assert_eq!(parameters["lfc_shrinkage"], "ashr");
    Ok(())
}

fn write_airway_diagnostics(directory: &Path, case: &str) -> Result<()> {
    let Some(output) = std::env::var_os("RNAA_AIRWAY_ACTUAL") else {
        return Ok(());
    };
    write_diagnostics(directory, &Path::new(&output).join(case))
}

fn write_diagnostics(directory: &Path, output: &Path) -> Result<()> {
    fs::create_dir_all(output)?;
    for (stem, kind) in [
        ("de_B_vs_A", "DE_TABLE"),
        ("de_A_vs_B", "DE_TABLE"),
        ("gene_norm_counts", "NORM_COUNTS"),
        ("vst", "VST"),
        ("size_factors", "SIZE_FACTORS"),
    ] {
        let source =
            rnaa_storage::ManifestArtifact::snapshot(kind, &directory.join(format!("{stem}.h5")))?;
        let mut file = fs::File::create(output.join(format!("{stem}.tsv")))?;
        rnaa_stages::analysis_tables::export_hdf5(
            &source,
            Tables::single(&mut file, b'\t', false),
            &rnaa_storage::Fence::never(),
        )?;
    }
    fs::copy(
        directory.join("deseq2_manifest.json"),
        output.join("manifest.json"),
    )?;
    Ok(())
}
#[test]
fn categorical_and_reverse_contrasts_match_r() -> Result<()> {
    run_case("categorical", "~ condition")
}
#[test]
fn numeric_covariate_matches_r() -> Result<()> {
    run_case("numeric", "~ age + condition")
}
#[test]
fn numeric_interaction_matches_r() -> Result<()> {
    run_case("numeric_interaction", "~ age * condition")
}
#[test]
fn factor_interaction_matches_r() -> Result<()> {
    run_case("factor_interaction", "~ batch * condition")
}
#[test]
fn three_levels_character_contrast_zero_handling_matches_r() -> Result<()> {
    run_case("three_levels", "~ condition")
}
