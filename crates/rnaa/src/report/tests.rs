use super::*;

#[test]
fn report_summarises_samples_contrasts_correlation_and_modules() -> Result<()> {
    let root = tempfile::tempdir()?;
    let export = root.path().join("exports").join("rnaa-export-test");
    let de = export.join("de");
    let corr = export.join("corr");
    fs::create_dir_all(&de)?;
    fs::create_dir_all(&corr)?;
    fs::create_dir_all(export.join("provenance/de"))?;
    fs::write(
        export.join("provenance/de/deseq2_manifest.json"),
        r#"{"parameters":{
            "design":"~ condition",
            "de_engine":"rsdeseq2", "de_engine_version":"test",
            "dispersion_fit":{"selected":"parametric"},
            "fit_warnings":[{"kind":"not_converged","message":"1 of 5 genes did not converge","genes":["G3"]}],
            "size_factors_kind":"centered_summary_with_length_offsets",
            "reference":{"id":"fixture","release":"7"},
            "cohort_qc":{
                "schema_version":1,
                "confounded_with_study":["condition"],
                "similarity":{
                    "finite_genes":20, "selected_genes":20,
                    "variance_explained":[0.9,0.1], "peer_cutoff":0.55,
                    "low_similarity_samples":["S4"],
                    "samples":[{"sample_id":"S1", "median_peer_r":0.9, "pc_scores":[0.4,-0.01]}],
                    "metadata_associations":[{"component":1,"metadata":"plate","measure":"η²","value":1.0}]
                },
                "sex_markers":{"markers":["XIST"],"samples":[
                    {"sample_id":"S1","marker_counts":[10],"flag":"review_marker_counts"},
                    {"sample_id":"S2","marker_counts":[0],"flag":null}
                ]}
            }
        }}"#,
    )?;
    fs::write(
        export.join("export-manifest.json"),
        r#"{"project_id":"p1","attempt_id":"a1","generations":[{"output_group":"de","generation_id":"g1"}]}"#,
    )?;
    fs::write(
        de.join("sample_metadata.tsv"),
        "sample_id\tcondition\tstudy_accession\tplate\nS1\tA\tP1\tx\nS2\tA\tP1\tx\nS3\tB\tP2\ty\nS4\tB\tP2\ty\n",
    )?;
    fs::write(
        de.join("size_factors.tsv"),
        "sample\tsize_factor\nS1\t1.0\nS2\t0.9\nS3\t1.1\nS4\t5.0\n",
    )?;
    fs::write(de.join("vst.tsv"), "report uses the recorded diagnostics\n")?;
    fs::write(
        de.join("de_condition_B_vs_A.tsv"),
        "gene_id\tbaseMean\tlog2FoldChange\tlfcSE\tstat\tpvalue\tpadj\nG1\t10\t2\t0.1\t20\t1e-10\t1e-8\nG2\t10\t-1\t0.1\t-10\t1e-4\t0.01\nG3\t10\t0.1\t0.1\t1\t0.3\t0.5\nG4\t1\t0\t1\t0\t1\tNA\nG0\t5\t3\t0.1\t30\t1e-10\t1e-8\n",
    )?;
    fs::write(
        corr.join("edges_topk.tsv"),
        "gene_a\tgene_b\tr\tp_value\tq_value\nG1\tG2\t0.9\t1e-5\t1e-3\nG2\tG1\t0.9\t1e-5\t1e-3\nG3\tG4\t0.1\t0.8\t0.9\n",
    )?;
    fs::write(
        corr.join("module_membership.tsv"),
        "module_id\tmodule_size\tgene\trank_in_module\tconnectivity\nM0001\t2\tG1\t1\t1\nM0001\t2\tG2\t2\t1\n",
    )?;
    fs::write(
        corr.join("module_ora.tsv"),
        concat!(
            "module_id\tmodule_size\tpathway\tpathway_size\toverlap\texpected\tfold_enrichment\tp_value\tpadj\n",
            "M0001\t2\tP1\t3\t2\t0.3\t6.6\t1e-3\t2e-3\n",
            "M0001\t2\tP2\t3\t2\t0.3\t6.6\t1e-3\t2e-3\n",
            "M0001\t2\tP3\t3\t2\t0.3\t6.6\t1e-3\t2e-3\n",
        ),
    )?;
    let text = render(&export, 0.1, 1)?;
    for expected in [
        "**Check these statistics:** 1 of 5 genes did not converge.",
        "Genes: G3.",
        "Project `p1`",
        "4 samples; metadata columns: condition, study_accession, plate.",
        "more than four-fold from the median: S4",
        "Dispersion fit `parametric`",
        "Reference `fixture`, release `7`.",
        "`S1` — review marker counts.",
        "centred sample summaries",
        "`condition` is confounded with study accession",
        "Variance explained: PC1 90.0%, PC2 10.0%.",
        "Low-similarity review threshold 0.550",
        "**Review samples with low peer correlation:** S4.",
        "| S1 | 0.400 | -0.010 | 0.900 |",
        "| PC1 | plate | η² | 1.000 |",
        "| condition_B_vs_A | 4 | 3 | 2 | 1 |",
        "| G0 | 3.00 | 1.00e-8 |",
        "3 edges over 4 genes.",
        "2 edges have q < 0.05",
        "1 modules covering 2 genes.",
        "| M0001 | 2 | P1 | 2 | 2.00e-3 |",
    ] {
        assert!(text.contains(expected), "missing {expected:?} in\n{text}");
    }
    assert!(!text.contains("| PC1 | condition |"));
    assert!(!text.contains("| G1 | 2.00 |"));
    assert!(!text.contains("| M0001 | 2 | P2 |"));
    assert!(!text.contains("| M0001 | 2 | P3 |"));
    assert_eq!(latest_export(&root.path().join("exports"))?, export);
    Ok(())
}
