//! Compare planning limits with actual native request construction, including DE offsets.
use super::*;
#[test]
fn native_de_formulas_and_encoded_requests_fit_the_preparation_contract() -> Result<()> {
    let root = tempfile::tempdir()?;
    let paths = ProjectPaths::new(root.path());
    paths.ensure_layout()?;
    let sheet = root.path().join("samplesheet_quantified.tsv");
    let mut text = "run_accession\tcondition\tage\tdepth\tnote\n".to_owned();
    for i in 0..8 {
        text.push_str(&format!(
            "R{i}\t{}\t{}\t{}\tunused {i}\n",
            if i < 4 { "A" } else { "B" },
            20 + i % 4,
            10 + i
        ));
        let dir = paths.quant_run_dir(&format!("R{i}"), "kallistors");
        std::fs::create_dir_all(&dir)?;
        std::fs::write(
            dir.join("abundance.tsv"),
            "target_id\tlength\teff_length\test_counts\ttpm\nt1\t10\t5\t1\t1\n",
        )?;
        std::fs::write(dir.join("rnaa_quant_import.json"), "{}")?;
    }
    std::fs::write(&sheet, text)?;
    let mapping = root.path().join("tx2gene.tsv");
    std::fs::write(&mapping, "target_id\tgene_id\nt1\tg1\n")?;
    let reference = ReferenceBundle {
        id: "test".into(),
        organism: "test".into(),
        ensembl_release: "test".into(),
        cdna_path: mapping.clone(),
        gtf_path: mapping.clone(),
        kallisto_index_path: mapping.clone(),
        tx2gene_path: mapping.clone(),
        gene_annotation_path: None,
        manifest_path: mapping,
    };
    let input = MetadataInputPlan::capture_checked(&sheet, None, &|| Ok(()))?;
    let mut config = ProjectConfig::default();
    for name in ["age", "depth"] {
        config.metadata.columns.insert(
            name.into(),
            rnaa_core::metadata::ColumnSpec::new(rnaa_core::metadata::ColumnType::Numeric),
        );
    }
    for formula in [
        "~ 1",
        "~ 0 + condition",
        "~ condition * age",
        "~ condition + poly(age,2)",
        "~ condition + offset(depth)",
    ] {
        config.deseq2.design = formula.into();
        let plan = plan(
            &input,
            &config,
            &[],
            Overhead {
                encoded: 64 * 1024,
                observations: 64 * 1024,
            },
            512 * 1024 * 1024,
            &|| Ok(()),
        )?;
        let request = rnaa_stages::analysis_request::deseq_request_with_plan_checked(
            &paths,
            &input,
            rnaa_stages::analysis_request::DeModel {
                reference: &reference,
                design: formula,
                contrasts: &[],
            },
            &config,
            "normalize",
            &|| Ok(()),
        )?;
        let encoded = rnaa_core::util::json_pretty_encoding_checked(&request, &|| Ok(()))?;
        assert!(
            encoded.bytes <= plan.work_bytes,
            "{formula}:{}>{}",
            encoded.bytes,
            plan.work_bytes
        );
        let frozen =
            request.freeze_checked(&root.path().join("private.json"), plan.work_bytes, &|| {
                Ok(())
            })?;
        assert!(frozen.memory_bytes() <= plan.memory, "{formula}");
        assert_eq!(plan.shape.samples, 8);
        assert_eq!(plan.shape.pooling, 0);
        frozen.remove_checked(&|| Ok(()))?;
    }
    Ok(())
}
