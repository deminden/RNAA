//! Resource rejection and bounded selection through the public correlation API.
use crate::support::read_edge_tsv;
use anyhow::Result;
use rnaa_stages::corr::{CorrelationLimits, CorrelationPlan, CorrelationSpec};
use rnaa_storage::{
    Fence, ProjectPaths,
    error::{Condition, condition},
    model::{CorrelationMethod, OutputMode},
};
use std::{fs, path::Path};

fn input(root: &std::path::Path, genes: usize) -> Result<std::path::PathBuf> {
    let path = root.join("matrix.tsv");
    let mut data = String::from("gene_id\tsample1\tsample2\tsample3\tsample4\n");
    for i in 0..genes {
        data.push_str(&format!(
            "gene{i:05}\t{}\t{}\t{}\t{}\n",
            i % 11,
            (i * 3 + 7) % 17,
            (i + 5) % 19,
            (i * 7) % 23
        ));
    }
    fs::write(&path, data)?;
    Ok(path)
}
#[test]
fn bounded_topk_matches_across_tiles_and_threads() -> Result<()> {
    let root = tempfile::tempdir()?;
    let paths = ProjectPaths::new(root.path());
    paths.ensure_layout()?;
    let matrix = input(root.path(), 257)?;
    let mut expected = None;
    for (block_rows, threads) in [(1, 1), (7, 2), (64, 3)] {
        let fence = &Fence::never();
        let mode = OutputMode::TopK { k: 5 };
        let outputs = CorrelationPlan::capture(
            &matrix,
            CorrelationLimits {
                block_rows,
                ..Default::default()
            },
            CorrelationSpec {
                method: CorrelationMethod::Spearman,
                output: &mode,
                threads,
            },
            fence,
        )?
        .correlate(&paths, "resource", None, None, fence)?
        .outputs;
        let bytes = read_edge_tsv(&outputs[0].1)?;
        let mut table = csv::ReaderBuilder::new()
            .delimiter(b'\t')
            .from_reader(bytes.as_slice());
        assert_eq!(
            table.headers()?,
            &csv::StringRecord::from(vec!["gene_a", "gene_b", "r", "p_value", "q_value"])
        );
        let rows = table
            .deserialize::<(String, String, f64, f64, f64)>()
            .map(|row| {
                let (a, b, r, p, q) = row?;
                Ok((a, b, [r, p, q].map(f64::to_bits)))
            })
            .collect::<csv::Result<Vec<_>>>()?;
        assert_eq!(rows.len(), 257 * 5);
        if let Some(expected) = &expected {
            assert_eq!(
                &rows, expected,
                "output must preserve exact ties across resource changes"
            );
        } else {
            expected = Some(rows);
        }
        let manifest: serde_json::Value =
            serde_json::from_slice(&fs::read(&outputs.last().unwrap().1)?)?;
        let stats = &manifest["parameters"]["statistics"];
        // Tiles span block_rows rows; retained edges are bounded by k per gene.
        assert!(stats["peak_block_entries"].as_u64().unwrap() <= (block_rows * 257) as u64);
        assert!(stats["peak_retained_edges"].as_u64().unwrap() <= 257 * 5);
        assert_eq!(stats["peak_stripe_entries"], 0);
    }
    Ok(())
}
#[test]
fn oversized_output_or_working_set_is_rejected_before_output() -> Result<()> {
    let root = tempfile::tempdir()?;
    let paths = ProjectPaths::new(root.path());
    paths.ensure_layout()?;
    let matrix = input(root.path(), 1000)?;
    for limits in [
        CorrelationLimits {
            max_output_mb: 1,
            ..Default::default()
        },
        CorrelationLimits {
            max_memory_mb: 1,
            ..Default::default()
        },
    ] {
        assert_refused(
            &paths,
            &matrix,
            limits,
            OutputMode::Dense,
            Condition::ResourceRefused,
        );
    }
    Ok(())
}
#[test]
fn invalid_modes_limits_and_single_sample_fail_before_output() -> Result<()> {
    let root = tempfile::tempdir()?;
    let paths = ProjectPaths::new(root.path());
    paths.ensure_layout()?;
    let matrix = input(root.path(), 3)?;
    let invalid = |output| {
        assert_refused(
            &paths,
            &matrix,
            CorrelationLimits::default(),
            output,
            Condition::InvalidInput,
        );
    };
    for mode in [
        OutputMode::TopK { k: 0 },
        OutputMode::Threshold {
            min_abs_r: f64::NAN,
        },
        OutputMode::Threshold { min_abs_r: 1.1 },
    ] {
        invalid(mode);
    }
    assert_refused(
        &paths,
        &matrix,
        CorrelationLimits {
            block_rows: 0,
            ..Default::default()
        },
        OutputMode::Dense,
        Condition::InvalidConfiguration,
    );
    fs::write(&matrix, "gene_id\tone\na\t1\nb\t2\n")?;
    invalid(OutputMode::Dense);
    Ok(())
}

#[track_caller]
fn assert_refused(
    paths: &ProjectPaths,
    matrix: &Path,
    limits: CorrelationLimits,
    output: OutputMode,
    expected: Condition,
) {
    let error = CorrelationPlan::capture(
        matrix,
        limits,
        CorrelationSpec {
            method: CorrelationMethod::Pearson,
            output: &output,
            threads: 1,
        },
        &Fence::never(),
    )
    .err()
    .expect("invalid request passed correlation planning");
    assert_eq!(condition(&error), Some(expected), "{error:#}");
    assert!(!paths.corr_project_dir("resource").exists());
}
