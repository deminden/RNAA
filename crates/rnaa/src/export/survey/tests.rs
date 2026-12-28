use super::*;
use rnaa_storage::ManifestArtifact;
use std::fs;

fn fixture(root: &Path) -> Result<Vec<Entry>> {
    let mut entries = Vec::new();
    for (name, text) in [
        (
            "de/sample_metadata.tsv",
            "sample_id\tcondition\tage\nS1\tA\t21.0\nS2\tB\t32\n",
        ),
        (
            "de/gene_counts.tsv",
            "gene_id\tS1\tS2\nG1\t1\t2\nG2\t3\t4\n",
        ),
        (
            "de/gene_norm_counts.tsv",
            "gene_id\tS1\tS2\nG1\t1\t2\nG2\t3\t4\n",
        ),
        ("de/vst.tsv", "gene_id\tS1\tS2\nG1\t1\t2\nG2\t3\t4\n"),
        ("corr/adjusted_matrix.tsv", "gene_id\tS1\tS2\nG2\t3\t4\n"),
        ("de/de_test.tsv", "gene_id\tpvalue\nG1\t0.5\nG2\t0.2\n"),
        ("corr/edges_topk.tsv", "gene_a\tgene_b\tr\nG2\tG2\t1\n"),
        ("corr/corr_dense.tsv", "gene_id\tG2\nG2\t1\n"),
        ("corr/module_membership.tsv", "module_id\tgene\nM1\tG2\n"),
        (
            "corr/module_eigengenes.tsv",
            "module_id\tS1\tS2\nM1\t0.5\t1\n",
        ),
    ] {
        let path = root.join(name);
        fs::create_dir_all(path.parent().context("fixture parent")?)?;
        fs::write(&path, text)?;
        entries.push(Entry {
            generation_id: "fixture".into(),
            source: ManifestArtifact::snapshot(
                if name == "de/sample_metadata.tsv" {
                    "SAMPLESHEET"
                } else if name.starts_with("de/de_") {
                    "DE_TABLE"
                } else if name.contains("edges_") {
                    "CORR_EDGES"
                } else if name.contains("dense") {
                    "CORR_DENSE"
                } else if name.contains("module_") {
                    "CORR_MODULES"
                } else {
                    "TEST"
                },
                &path,
            )?,
            output: name.into(),
            output_sha256: String::new(),
            output_bytes: 0,
            rows: None,
            columns: None,
        });
    }
    Ok(entries)
}

#[test]
fn cancellation_interrupts_a_single_large_metadata_row() -> Result<()> {
    use rnaa_storage::error::{Condition, condition};
    use std::sync::atomic::{AtomicUsize, Ordering};

    let temp = tempfile::tempdir()?;
    fs::create_dir(temp.path().join("de"))?;
    let path = temp.path().join("de/sample_metadata.tsv");
    fs::write(
        &path,
        format!(
            "sample_id\tgroup\nS1\t\"{}\"\n",
            "x".repeat(4 * 1024 * 1024)
        ),
    )?;
    let probes = AtomicUsize::new(0);
    let probe = || {
        if probes.fetch_add(1, Ordering::Relaxed) >= 5 {
            return Err(Condition::Cancelled.into());
        }
        Ok(())
    };
    let error = read_metadata(&path, None, None, &Fence::unthrottled(&probe))
        .err()
        .context("large row parsing ignored cancellation")?;
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    Ok(())
}

#[test]
fn summary_checks_design_values_and_gene_identity() -> Result<()> {
    let temp = tempfile::tempdir()?;
    let entries = fixture(temp.path())?;
    let design: SurveyDesign = serde_json::from_str(
        r#"{"samples":["S1","S2"],"columns":{
        "condition":{"type":"factor","values":["A","B"]},
        "age":{"type":"numeric","values":[21.0,32.0]}
    }}"#,
    )?;
    let (summary, source) = summarize(
        temp.path(),
        &entries,
        Some("condition"),
        Some(&design),
        &Fence::never(),
    )?;
    assert_eq!(source.output, "de/sample_metadata.tsv");
    let summary = serde_json::to_value(summary)?;
    assert_eq!(summary["stratification"]["levels"]["A"], 1);
    assert_eq!(summary["sample_count"], 2);
    assert_eq!(summary["gene_count"], 2);
    assert_eq!(summary["correlation_gene_count"], 1);
    assert_eq!(summary["correlation_dense_tables"], 1);
    assert_eq!(summary["module_tables"], 2);
    for (table, changed) in [
        ("corr/module_membership.tsv", "module_id\tgene\nM1\tG1\n"),
        (
            "corr/module_eigengenes.tsv",
            "module_id\tS2\tS1\nM1\t0.5\t1\n",
        ),
        ("corr/corr_dense.tsv", "gene_id\tG2\nG1\t1\n"),
        ("corr/corr_dense.tsv", "gene_id\tG2\nG2\t1\nG2\t1\n"),
        ("corr/edges_topk.tsv", "gene_a\tgene_b\tr\nG1\tG2\t1\n"),
        (
            "de/sample_metadata.tsv",
            "sample_id\tcondition\tage\nS1\tA\t22\nS2\tB\t32\n",
        ),
        (
            "de/sample_metadata.tsv",
            "sample_id\tcondition\tage\nS1\tA\t21\n",
        ),
        ("de/vst.tsv", "gene_id\tS1\tS2\nG1\t1\t2\nG3\t3\t4\n"),
        ("de/vst.tsv", "gene_id\tS1\tS2\nG1\t1\t2\n"),
        ("de/vst.tsv", "gene_id\tS1\tS2\nG2\t3\t4\nG1\t1\t2\n"),
    ] {
        let path = temp.path().join(table);
        let original = fs::read(&path)?;
        fs::write(&path, changed)?;
        let error =
            summarize(temp.path(), &entries, None, Some(&design), &Fence::never()).unwrap_err();
        assert_eq!(
            rnaa_storage::error::condition(&error),
            Some(Condition::InputChanged),
            "{table}: {error:#}"
        );
        fs::write(path, original)?;
    }
    Ok(())
}
