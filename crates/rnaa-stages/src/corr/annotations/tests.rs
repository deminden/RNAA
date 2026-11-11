use super::*;
use anyhow::Result;
use std::{fs, path::Path};

fn fixture(root: &Path) -> Result<(std::path::PathBuf, Vec<PathBuf>)> {
    let annotation = root.join("genes.tsv");
    fs::write(
        &annotation,
        "gene_id\tgene_name\tgene_biotype\nG1.1\tFirst\tprotein_coding\nG1.2\tSecond\tignored\nG2\t\"Symbol\twith\nquotes\"\"\"\tother\n",
    )?;
    let edges = root.join("edges_topk.tsv");
    fs::write(
        &edges,
        "gene_a\tgene_b\tr\nG1\tG2\t0.5000\nG2\tMISSING\t-1e-20\n",
    )?;
    let genes = root.join("module_t_values.tsv");
    fs::write(
        &genes,
        "module_id\tgene\tspearman_r\tt_value\nM0001\tG1\t0.8\t2.345\nM0001\tMISSING\t-0.8\t-2.345\n",
    )?;
    Ok((annotation, vec![edges, genes]))
}

#[test]
fn bounded_sidecars_preserve_first_annotation_quotes_missing_values_and_numeric_text() -> Result<()>
{
    let root = tempfile::tempdir()?;
    let (annotation, outputs) = fixture(root.path())?;
    let plan =
        preflight_correlation_annotations_checked(&outputs, &annotation, &|| Ok(()))?.unwrap();
    let sidecars = annotate_correlation_with_plan_checked(&plan, &|| Ok(()))?;
    assert_eq!(sidecars.len(), 2);
    assert_eq!(
        fs::read_to_string(&sidecars[0])?,
        "gene_a_id\tgene_a_symbol\tgene_a_biotype\tgene_b_id\tgene_b_symbol\tgene_b_biotype\tr\nG1\tFirst\tprotein_coding\tG2\t\"Symbol\twith\nquotes\"\"\"\tother\t0.5000\nG2\t\"Symbol\twith\nquotes\"\"\"\tother\tMISSING\t\t\t-1e-20\n"
    );
    assert_eq!(
        fs::read_to_string(&sidecars[1])?,
        "module_id\tgene\tgene_symbol\tgene_biotype\tspearman_r\tt_value\nM0001\tG1\tFirst\tprotein_coding\t0.8\t2.345\nM0001\tMISSING\t\t\t-0.8\t-2.345\n"
    );
    assert!(
        sidecars
            .iter()
            .map(|path| fs::metadata(path).unwrap().len())
            .sum::<u64>()
            <= plan.output_bytes()
    );
    assert_eq!(
        plan.disk_requests()
            .iter()
            .map(|disk| disk.bytes)
            .sum::<u64>(),
        plan.output_bytes()
    );
    Ok(())
}

#[test]
fn header_only_tables_and_unused_outputs_need_no_special_numeric_shape() -> Result<()> {
    let root = tempfile::tempdir()?;
    let annotation = root.path().join("genes.tsv");
    let output = root.path().join("edges_threshold.tsv");
    fs::write(&annotation, "gene_id\tgene_name\tgene_biotype\n")?;
    fs::write(&output, "gene_a\tgene_b\tr\n")?;
    let plan =
        preflight_correlation_annotations_checked(&[output], &annotation, &|| Ok(()))?.unwrap();
    let sidecars = annotate_correlation_with_plan_checked(&plan, &|| Ok(()))?;
    assert_eq!(fs::read_to_string(&sidecars[0])?.lines().count(), 1);
    assert!(
        preflight_correlation_annotations_checked(
            &[root.path().join("corr_dense.tsv")],
            &root.path().join("unavailable"),
            &|| Ok(())
        )?
        .is_none()
    );
    Ok(())
}

#[test]
fn source_changes_and_budget_failure_preserve_existing_sidecars() -> Result<()> {
    for target in ["annotation", "table", "budget"] {
        let root = tempfile::tempdir()?;
        let (annotation, outputs) = fixture(root.path())?;
        let mut plan =
            preflight_correlation_annotations_checked(&outputs, &annotation, &|| Ok(()))?.unwrap();
        let destination = plan.targets[0].output.clone();
        fs::write(&destination, "previous output")?;
        if target == "budget" {
            plan.output_bytes = 1;
        } else {
            let path = if target == "annotation" {
                &annotation
            } else {
                &outputs[0]
            };
            let mut changed = fs::read(path)?;
            let position = changed.iter().rposition(|byte| *byte != b'\n').unwrap();
            changed[position] = b'X';
            fs::write(path, changed)?;
        }
        assert!(annotate_correlation_with_plan_checked(&plan, &|| Ok(())).is_err());
        assert_eq!(fs::read_to_string(&destination)?, "previous output");
    }
    Ok(())
}

#[test]
fn output_aliases_and_duplicate_destinations_are_rejected_before_writes() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (annotation, outputs) = fixture(root.path())?;
    assert!(
        preflight_correlation_annotations_checked(
            &[outputs[0].clone(), outputs[0].clone()],
            &annotation,
            &|| Ok(())
        )
        .is_err()
    );
    let annotation_output = root.path().join("edges_topk_annotated.tsv");
    fs::copy(annotation, &annotation_output)?;
    let before = fs::read(&annotation_output)?;
    assert!(
        preflight_correlation_annotations_checked(&outputs, &annotation_output, &|| Ok(()))
            .is_err()
    );
    assert_eq!(fs::read(annotation_output)?, before);
    Ok(())
}

#[test]
fn cancellation_inside_a_large_annotation_field_keeps_the_previous_file() -> Result<()> {
    use std::{
        collections::BTreeSet,
        sync::atomic::{AtomicBool, Ordering},
    };
    let root = tempfile::tempdir()?;
    let (annotation, outputs) = fixture(root.path())?;
    fs::write(
        &annotation,
        format!(
            "gene_id\tgene_name\tgene_biotype\nG1\t{}\tx\n",
            "S".repeat(512 * 1024)
        ),
    )?;
    let plan =
        preflight_correlation_annotations_checked(&outputs, &annotation, &|| Ok(()))?.unwrap();
    let destination = &plan.targets[0].output;
    fs::write(destination, "previous output")?;
    let original = fs::read_dir(root.path())?
        .map(|entry| entry.map(|entry| entry.path()))
        .collect::<std::io::Result<BTreeSet<_>>>()?;
    let cancelled = AtomicBool::new(false);
    let error = annotate_correlation_with_plan_checked(&plan, &|| {
        for entry in fs::read_dir(root.path())? {
            let entry = entry?;
            if !original.contains(&entry.path()) && entry.metadata()?.len() >= 64 * 1024 {
                cancelled.store(true, Ordering::Relaxed);
                anyhow::bail!("cancelled inside annotation field");
            }
        }
        Ok(())
    })
    .unwrap_err();
    assert!(cancelled.load(Ordering::Relaxed));
    assert!(format!("{error:#}").contains("cancelled inside annotation field"));
    assert_eq!(fs::read_to_string(destination)?, "previous output");
    assert_eq!(fs::read_dir(root.path())?.count(), original.len());
    Ok(())
}

#[test]
fn same_size_record_growth_is_refused_before_annotation_decoding() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (annotation, outputs) = fixture(root.path())?;
    let header = "gene_id\tgene_name\tgene_biotype\n";
    let body = "G1\ta\tb\n".repeat(1000);
    fs::write(&annotation, format!("{header}{body}"))?;
    let plan =
        preflight_correlation_annotations_checked(&outputs, &annotation, &|| Ok(()))?.unwrap();
    let changed = format!("{header}G1\t{}\tb\n", "X".repeat(body.len() - 6));
    assert_eq!(changed.len(), header.len() + body.len());
    fs::write(&annotation, changed)?;
    let error = annotate_correlation_with_plan_checked(&plan, &|| Ok(())).unwrap_err();
    assert!(format!("{error:#}").contains("admitted shape"));
    assert!(plan.targets.iter().all(|target| !target.output.exists()));
    Ok(())
}

#[test]
fn wide_tables_with_permissive_input_quotes_fit_the_output_bound() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (annotation, outputs) = fixture(root.path())?;
    let table = &outputs[1];
    let mut text = format!(
        "gene\t{}\n",
        (0..999)
            .map(|i| format!("column{i}"))
            .collect::<Vec<_>>()
            .join("\t")
    );
    let fields = "\ta\"".repeat(999);
    for _ in 0..1000 {
        text.push_str(&format!("G1{fields}\n"));
    }
    fs::write(table, text)?;
    let plan = preflight_correlation_annotations_checked(
        std::slice::from_ref(table),
        &annotation,
        &|| Ok(()),
    )?
    .unwrap();
    let sidecars = annotate_correlation_with_plan_checked(&plan, &|| Ok(()))?;
    assert!(fs::metadata(&sidecars[0])?.len() <= plan.output_bytes());
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(&sidecars[0])?;
    let row = reader.records().next().unwrap()?;
    assert_eq!(
        (row.get(0), row.get(1), row.get(3)),
        (Some("G1"), Some("First"), Some("a\""))
    );
    Ok(())
}
