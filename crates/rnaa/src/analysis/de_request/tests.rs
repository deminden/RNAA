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
    }
    std::fs::write(&sheet, text)?;
    let reference = crate::test_support::de_inputs(&paths, 8, "tx2gene.tsv")?;
    let input = MetadataInputPlan::capture_checked(&sheet, None, &Fence::never())?;
    let mut config = ProjectConfig::default();
    for name in ["age", "depth"] {
        config.metadata.columns.insert(
            name.into(),
            rnaa_storage::metadata::ColumnSpec::new(rnaa_storage::metadata::ColumnType::Numeric),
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
            &Fence::never(),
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
            &Fence::never(),
        )?;
        let encoded = rnaa_storage::util::json_pretty_encoding_checked(
            &request,
            &rnaa_runtime::Fence::never(),
        )?;
        assert!(
            encoded.bytes <= plan.work_bytes,
            "{formula}:{}>{}",
            encoded.bytes,
            plan.work_bytes
        );
        let frozen = request.freeze_checked(
            &root.path().join("private.json"),
            plan.work_bytes,
            &rnaa_storage::Fence::never(),
        )?;
        assert!(frozen.memory_bytes() <= plan.memory, "{formula}");
        assert_eq!(plan.shape.samples, 8);
        assert_eq!(plan.shape.pooling, 0);
        frozen.remove_checked(&rnaa_storage::Fence::never())?;
    }
    Ok(())
}
