use super::*;
use anyhow::Result;
use rnaa_formats::edge_h5::{EdgePlan, EdgeWriter};
use rnaa_storage::error::{Condition, condition};
use rnaa_storage::{ArtifactKind, ManifestArtifact, model::StageOutput};
use std::{
    fs,
    io::{Read, Write},
    path::{Path, PathBuf},
};

fn write_edges(path: &Path, text: &str) -> Result<()> {
    let fence = &Fence::never();
    let mut writer = EdgeWriter::create(path, EdgePlan::new(text.len() as u64)?, fence)?;
    writer.write_all(text.as_bytes())?;
    writer.finish()
}

fn read_edges(path: &Path) -> Result<String> {
    let input = ManifestArtifact::snapshot(ArtifactKind::CorrEdges.as_str(), path)?;
    let fence = &Fence::never();
    let mut reader = crate::analysis_tables::TextTableReader::open(&input, fence)?;
    let mut text = String::new();
    reader.read_to_string(&mut text)?;
    reader.finish()?;
    Ok(text)
}

fn fixture(root: &Path) -> Result<(PathBuf, Vec<StageOutput>)> {
    let annotation = root.join("genes.tsv");
    fs::write(
        &annotation,
        "gene_id\tgene_name\tgene_biotype\nG1.1\tFirst\tprotein_coding\nG1.2\tSecond\tignored\nG2\t\"Symbol\twith\nquotes\"\"\"\tother\n",
    )?;
    let edges = root.join("edges_topk.h5");
    write_edges(
        &edges,
        "gene_a\tgene_b\tr\nG1\tG2\t0.5000\nG2\tMISSING\t-1e-20\n",
    )?;
    let genes = root.join("module_t_values.tsv");
    fs::write(
        &genes,
        "module_id\tgene\tspearman_r\tt_value\nM0001\tG1\t0.8\t2.345\nM0001\tMISSING\t-0.8\t-2.345\n",
    )?;
    Ok((
        annotation,
        vec![
            (ArtifactKind::CorrEdges, edges),
            (ArtifactKind::EnrichmentTable, genes),
        ],
    ))
}

#[test]
fn bounded_sidecars_preserve_first_annotation_quotes_missing_values_and_numeric_text() -> Result<()>
{
    let root = tempfile::tempdir()?;
    let (annotation, outputs) = fixture(root.path())?;
    let plan = preflight_correlation_annotations(&outputs, &annotation, &Fence::never())?.unwrap();
    let sidecars = annotate_correlation_with_plan(&plan, &Fence::never())?;
    assert_eq!(sidecars.len(), 2);
    assert_eq!(sidecars[0].0, ArtifactKind::CorrEdges);
    assert_eq!(sidecars[1].0, ArtifactKind::EnrichmentTable);
    assert_eq!(
        read_edges(&sidecars[0].1)?,
        "gene_a_id\tgene_a_symbol\tgene_a_biotype\tgene_b_id\tgene_b_symbol\tgene_b_biotype\tr\nG1\tFirst\tprotein_coding\tG2\t\"Symbol\twith\nquotes\"\"\"\tother\t0.5000\nG2\t\"Symbol\twith\nquotes\"\"\"\tother\tMISSING\t\t\t-1e-20\n"
    );
    assert_eq!(
        fs::read_to_string(&sidecars[1].1)?,
        "module_id\tgene\tgene_symbol\tgene_biotype\tspearman_r\tt_value\nM0001\tG1\tFirst\tprotein_coding\t0.8\t2.345\nM0001\tMISSING\t\t\t-0.8\t-2.345\n"
    );
    assert!(
        sidecars
            .iter()
            .map(|(_, path)| fs::metadata(path).unwrap().len())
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
    let output = root.path().join("edges_threshold.h5");
    fs::write(&annotation, "gene_id\tgene_name\tgene_biotype\n")?;
    write_edges(&output, "gene_a\tgene_b\tr\n")?;
    let plan = preflight_correlation_annotations(
        &[(ArtifactKind::CorrEdges, output)],
        &annotation,
        &Fence::never(),
    )?
    .unwrap();
    let sidecars = annotate_correlation_with_plan(&plan, &Fence::never())?;
    assert_eq!(read_edges(&sidecars[0].1)?.lines().count(), 1);
    assert!(
        preflight_correlation_annotations(
            &[(ArtifactKind::CorrDense, root.path().join("corr_dense.h5"))],
            &root.path().join("unavailable"),
            &Fence::never()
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
        let inputs = if target == "budget" {
            &outputs[1..]
        } else {
            &outputs[..1]
        };
        let mut plan =
            preflight_correlation_annotations(inputs, &annotation, &Fence::never())?.unwrap();
        let destination = plan.targets[0].output.clone();
        fs::write(&destination, "previous output")?;
        if target == "budget" {
            plan.output_bytes = 1;
        } else {
            let path = if target == "annotation" {
                &annotation
            } else {
                &outputs[0].1
            };
            let mut changed = fs::read(path)?;
            let position = changed.iter().rposition(|byte| *byte != b'\n').unwrap();
            changed[position] = b'X';
            fs::write(path, changed)?;
        }
        assert!(annotate_correlation_with_plan(&plan, &Fence::never()).is_err());
        assert_eq!(fs::read_to_string(&destination)?, "previous output");
    }
    Ok(())
}

#[test]
fn output_aliases_and_duplicate_destinations_are_rejected_before_writes() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (annotation, outputs) = fixture(root.path())?;
    assert!(
        preflight_correlation_annotations(
            &[outputs[0].clone(), outputs[0].clone()],
            &annotation,
            &Fence::never()
        )
        .is_err()
    );
    let annotation_output = root.path().join("edges_topk_annotated.h5");
    fs::copy(annotation, &annotation_output)?;
    let before = fs::read(&annotation_output)?;
    assert!(
        preflight_correlation_annotations(&outputs, &annotation_output, &Fence::never()).is_err()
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
        preflight_correlation_annotations(&outputs[1..], &annotation, &Fence::never())?.unwrap();
    let destination = &plan.targets[0].output;
    fs::write(destination, "previous output")?;
    let original = fs::read_dir(root.path())?
        .map(|entry| entry.map(|entry| entry.path()))
        .collect::<std::io::Result<BTreeSet<_>>>()?;
    let cancelled = AtomicBool::new(false);
    let probe = || {
        for entry in fs::read_dir(root.path())? {
            let entry = entry?;
            if !original.contains(&entry.path()) && entry.metadata()?.len() >= 64 * 1024 {
                cancelled.store(true, Ordering::Relaxed);
                return Err(Condition::Cancelled.with_message("cancelled inside annotation field"));
            }
        }
        Ok(())
    };
    let fence = Fence::with_interval(&probe, std::time::Duration::ZERO);
    let error = annotate_correlation_with_plan(&plan, &fence).unwrap_err();
    assert!(cancelled.load(Ordering::Relaxed));
    assert_eq!(condition(&error), Some(Condition::Cancelled));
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
    let plan = preflight_correlation_annotations(&outputs, &annotation, &Fence::never())?.unwrap();
    let changed = format!("{header}G1\t{}\tb\n", "X".repeat(body.len() - 6));
    assert_eq!(changed.len(), header.len() + body.len());
    fs::write(&annotation, changed)?;
    let error = annotate_correlation_with_plan(&plan, &Fence::never()).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::InputChanged));
    assert!(plan.targets.iter().all(|target| !target.output.exists()));
    Ok(())
}

#[test]
fn a_recent_probe_cannot_authorize_replacing_a_staged_sidecar() -> Result<()> {
    let root = tempfile::tempdir()?;
    let (annotation, outputs) = fixture(root.path())?;
    let plan =
        preflight_correlation_annotations(&outputs[..1], &annotation, &Fence::never())?.unwrap();
    let destination = &plan.targets[0].output;
    fs::write(destination, "previous output")?;
    let entries = fs::read_dir(root.path())?.count();
    let probe = || {
        if fs::read_dir(root.path())?.count() != entries {
            return Err(Condition::Cancelled.with_message("cancelled before sidecar replacement"));
        }
        Ok(())
    };
    let fence = Fence::with_interval(&probe, std::time::Duration::from_secs(3600));
    fence.poll()?;
    let error = annotate_correlation_with_plan(&plan, &fence).unwrap_err();
    assert_eq!(condition(&error), Some(Condition::Cancelled));
    assert_eq!(fs::read_to_string(destination)?, "previous output");
    assert_eq!(fs::read_dir(root.path())?.count(), entries);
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
    fs::write(&table.1, text)?;
    let plan = preflight_correlation_annotations(
        std::slice::from_ref(table),
        &annotation,
        &Fence::never(),
    )?
    .unwrap();
    let sidecars = annotate_correlation_with_plan(&plan, &Fence::never())?;
    assert!(fs::metadata(&sidecars[0].1)?.len() <= plan.output_bytes());
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_path(&sidecars[0].1)?;
    let row = reader.records().next().unwrap()?;
    assert_eq!(
        (row.get(0), row.get(1), row.get(3)),
        (Some("G1"), Some("First"), Some("a\""))
    );
    Ok(())
}
