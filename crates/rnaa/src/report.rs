//! Markdown reports from sealed project data or portable export tables.
mod project;
mod qc;
mod tables;
use crate::cli::ReportArgs;
use anyhow::{Context, Result, bail};
use std::{
    cmp::Ordering,
    collections::BTreeMap,
    fmt::Write as _,
    fs,
    path::{Path, PathBuf},
};
use tables::{Input, Row, Tables, cell, scan_export};

/// Largest sample count shown as a per-sample table.
const SAMPLE_TABLE_LIMIT: usize = 60;

pub(crate) fn run(root: &Path, args: ReportArgs) -> Result<()> {
    if !(args.alpha > 0.0 && args.alpha < 1.0) {
        bail!("--alpha must be within (0, 1)");
    }
    if args.project {
        return project::run(root, args);
    }
    let export = match args.export {
        Some(path) => path,
        None => latest_export(&root.join("exports"))?,
    };
    if !export.is_dir() {
        bail!("export directory not found: {}", export.display());
    }
    let text = render(&export, args.alpha, args.top.max(1))?;
    let out = match args.out {
        Some(path) => path,
        None => {
            let name = export
                .file_name()
                .context("export path has no name")?
                .to_string_lossy()
                .into_owned();
            root.join("reports").join(format!("{name}.md"))
        }
    };
    if let Some(parent) = out.parent().filter(|parent| !parent.as_os_str().is_empty()) {
        fs::create_dir_all(parent)?;
    }
    fs::write(&out, text).with_context(|| format!("failed to write {}", out.display()))?;
    println!("{}", out.display());
    Ok(())
}

fn latest_export(exports: &Path) -> Result<PathBuf> {
    let mut newest: Option<(std::time::SystemTime, PathBuf)> = None;
    for entry in fs::read_dir(exports).with_context(|| {
        format!(
            "no exports in {}; run `rnaa export` first",
            exports.display()
        )
    })? {
        let entry = entry?;
        let path = entry.path();
        // Transcript-only exports have nothing to summarise.
        if !path.join("export-manifest.json").is_file()
            || !(path.join("de").is_dir() || path.join("corr").is_dir())
        {
            continue;
        }
        let modified = entry.metadata()?.modified()?;
        if newest.as_ref().is_none_or(|(time, _)| modified > *time) {
            newest = Some((modified, path));
        }
    }
    newest
        .map(|(_, path)| path)
        .context("no completed analysis export found; run `rnaa export` first")
}

/// The exported table `stem` (TSV or CSV) under `directory`, if present.
fn find(directory: &Path, stem: &str) -> Option<PathBuf> {
    ["tsv", "csv"]
        .into_iter()
        .map(|extension| directory.join(format!("{stem}.{extension}")))
        .find(|path| path.is_file())
}

fn number(value: &str) -> Option<f64> {
    value.parse::<f64>().ok().filter(|value| value.is_finite())
}

fn decimal(value: Option<f64>) -> String {
    value.map_or_else(|| "NA".into(), |value| format!("{value:.3}"))
}

fn median(values: &mut [f64]) -> f64 {
    values.sort_by(f64::total_cmp);
    let middle = values.len() / 2;
    if values.len() % 2 == 1 {
        values[middle]
    } else {
        (values[middle - 1] + values[middle]) / 2.0
    }
}

#[derive(serde::Deserialize)]
struct ExportIdentity {
    project_id: Option<String>,
    attempt_id: Option<String>,
    generations: Option<Vec<ExportGeneration>>,
}

#[derive(serde::Deserialize)]
struct ExportGeneration {
    output_group: Option<String>,
    generation_id: Option<String>,
}

fn render(export: &Path, alpha: f64, top: usize) -> Result<String> {
    let mut out = String::new();
    let name = export
        .file_name()
        .map(|name| name.to_string_lossy().into_owned())
        .unwrap_or_default();
    writeln!(out, "# RNAA project report\n")?;
    writeln!(
        out,
        "Export `{name}`, summarised by rnaa {}.",
        env!("CARGO_PKG_VERSION")
    )?;
    if let Ok(bytes) = fs::read(export.join("export-manifest.json"))
        && let Ok(manifest) = serde_json::from_slice::<ExportIdentity>(&bytes)
    {
        writeln!(
            out,
            "Project `{}`, export attempt `{}`.",
            manifest.project_id.as_deref().unwrap_or("?"),
            manifest.attempt_id.as_deref().unwrap_or("?"),
        )?;
        if let Some(heads) = manifest.generations {
            writeln!(out, "\n| Output | Generation |\n| --- | --- |")?;
            for head in heads {
                writeln!(
                    out,
                    "| {} | `{}` |",
                    head.output_group.as_deref().unwrap_or("?"),
                    head.generation_id.as_deref().unwrap_or("?")
                )?;
            }
        }
    }
    write_de(
        &mut out,
        &Tables::Export(&export.join("de")),
        qc::read_provenance(export)?.as_ref(),
        alpha,
        top,
    )?;
    let corr = export.join("corr");
    correlation(&mut out, &corr)?;
    modules(&mut out, &Tables::Export(&corr), top)?;
    Ok(out)
}

fn write_de(
    out: &mut String,
    de: &Tables<'_>,
    provenance: Option<&qc::Provenance>,
    alpha: f64,
    top: usize,
) -> Result<()> {
    samples(out, de)?;
    qc::write(out, provenance)?;
    contrasts(out, de, alpha, top)
}

fn samples(out: &mut String, de: &Tables<'_>) -> Result<()> {
    let factors = de
        .scan(
            "size_factors",
            |headers| {
                let column = headers
                    .iter()
                    .position(|name| name == "size_factor")
                    .unwrap_or(1);
                (column, Vec::new())
            },
            |(column, factors), row| {
                factors.push((
                    row.text(0).unwrap_or_default().to_owned(),
                    row.number(*column),
                ));
            },
        )?
        .map(|(_, factors)| factors);
    let show_table = factors
        .as_ref()
        .is_some_and(|rows| rows.len() <= SAMPLE_TABLE_LIMIT);
    let mut annotations = factors
        .iter()
        .filter(|_| show_table)
        .flatten()
        .map(|(sample, _)| (sample.as_str(), None))
        .collect::<BTreeMap<_, _>>();
    let metadata = de.scan(
        "sample_metadata",
        |headers| {
            (
                headers
                    .iter()
                    .skip(1)
                    .map(str::to_owned)
                    .collect::<Vec<_>>(),
                0,
            )
        },
        |(_, count), row| {
            *count += 1;
            if let Row::Text(row) = row
                && let Some(fields) = row.get(0).and_then(|id| annotations.get_mut(id))
                && fields.is_none()
            {
                *fields = Some(row.clone());
            }
        },
    )?;
    if factors.is_none() && metadata.is_none() {
        return Ok(());
    }
    writeln!(out, "\n## Samples\n")?;
    let mut extra = &[][..];
    if let Some((headers, count)) = &metadata {
        extra = headers;
        writeln!(
            out,
            "{count} samples; metadata columns: {}.",
            extra.join(", ")
        )?;
    }
    let factors = factors.as_deref().unwrap_or_default();
    let mut values: Vec<f64> = factors.iter().filter_map(|(_, value)| *value).collect();
    if values.is_empty() {
        return Ok(());
    }
    let (min, max) = values
        .iter()
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &v| {
            (lo.min(v), hi.max(v))
        });
    let middle = median(&mut values);
    writeln!(
        out,
        "\nSize factors: median {middle:.3}, range {min:.3}–{max:.3} (max/min {:.2}).",
        max / min
    )?;
    let outside: Vec<&str> = factors
        .iter()
        .filter(|(_, value)| {
            value.is_some_and(|value| value < middle / 4.0 || value > middle * 4.0)
        })
        .map(|(sample, _)| sample.as_str())
        .collect();
    if !outside.is_empty() {
        writeln!(
            out,
            "\n**Note:** size factors more than four-fold from the median: {}.",
            outside.join(", ")
        )?;
    }
    if show_table {
        write!(out, "\n| Sample | Size factor |")?;
        for header in extra {
            write!(out, " {} |", cell(header))?;
        }
        write!(out, "\n| --- | ---: |")?;
        for _ in extra {
            write!(out, " --- |")?;
        }
        writeln!(out)?;
        for (sample, value) in factors {
            write!(out, "| {} | {} |", cell(sample), decimal(*value))?;
            let fields = annotations.get(sample.as_str()).and_then(Option::as_ref);
            for index in 1..=extra.len() {
                let field = fields
                    .and_then(|fields| fields.get(index))
                    .unwrap_or_default();
                write!(out, " {} |", cell(field))?;
            }
            writeln!(out)?;
        }
    }
    Ok(())
}

#[derive(Default)]
struct ContrastSummary {
    tested: usize,
    up: usize,
    down: usize,
    top_genes: Vec<(f64, String, f64)>,
}

impl ContrastSummary {
    fn read(input: &Input<'_>, alpha: f64, top: usize) -> Result<Option<Self>> {
        let state = input.scan_columns(
            ["log2FoldChange", "padj"],
            Self::default(),
            |summary, [lfc, padj], row| {
                if let Some(q) = row.number(padj) {
                    summary.tested += 1;
                    if q < alpha {
                        let change = row.number(lfc).unwrap_or(0.0);
                        summary.up += usize::from(change > 0.0);
                        summary.down += usize::from(change <= 0.0);
                        summary.top_genes.push((
                            q,
                            row.text(0).unwrap_or_default().to_owned(),
                            change,
                        ));
                        if summary.top_genes.len() >= top.saturating_mul(2) {
                            summary.keep_top(top);
                        }
                    }
                }
            },
        )?;
        Ok(state.map(|mut summary| {
            summary.keep_top(top);
            summary
        }))
    }

    fn keep_top(&mut self, top: usize) {
        keep_top(&mut self.top_genes, top, |a, b| {
            a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1))
        });
    }
}

fn keep_top<T>(rows: &mut Vec<T>, top: usize, order: impl FnMut(&T, &T) -> Ordering) {
    rows.sort_by(order);
    rows.truncate(top);
}

fn contrasts(out: &mut String, de: &Tables<'_>, alpha: f64, top: usize) -> Result<()> {
    let mut tables = de.contrasts()?;
    if tables.is_empty() {
        return Ok(());
    }
    tables.sort_by(|a, b| a.path().cmp(b.path()));
    writeln!(out, "\n## Differential expression\n")?;
    writeln!(
        out,
        "Significant: adjusted p-value below {alpha}. Genes with NA adjusted p-values were filtered (independent filtering or outliers).\n"
    )?;
    writeln!(
        out,
        "| Contrast | Tested | Significant | Up | Down |\n| --- | ---: | ---: | ---: | ---: |"
    )?;
    let mut tops = Vec::new();
    for input in tables {
        let Some(ContrastSummary {
            tested,
            up,
            down,
            top_genes,
        }) = ContrastSummary::read(&input, alpha, top)?
        else {
            continue;
        };
        let name = input
            .path()
            .file_stem()
            .unwrap_or_default()
            .to_string_lossy()
            .trim_start_matches("de_")
            .to_string();
        writeln!(
            out,
            "| {} | {tested} | {} | {up} | {down} |",
            cell(&name),
            up + down
        )?;
        tops.push((name, top_genes));
    }
    for (name, genes) in tops.into_iter().filter(|(_, genes)| !genes.is_empty()) {
        writeln!(
            out,
            "\nTop genes, {name}:\n\n| Gene | log2 fold change | Adjusted p |\n| --- | ---: | ---: |"
        )?;
        for (q, gene, change) in genes {
            writeln!(out, "| {} | {change:.2} | {q:.2e} |", cell(&gene))?;
        }
    }
    Ok(())
}

fn correlation(out: &mut String, corr: &Path) -> Result<()> {
    let edges = find(corr, "edges_topk").or_else(|| find(corr, "edges_threshold"));
    let dense = find(corr, "corr_dense");
    if edges.is_none() && dense.is_none() {
        return Ok(());
    }
    writeln!(out, "\n## Correlation\n")?;
    if let Some(path) = edges {
        let (q, genes, edges, below) = scan_export(
            &path,
            |header| {
                let q = header.iter().position(|name| name == "q_value");
                (q, std::collections::BTreeSet::new(), 0_usize, 0_usize)
            },
            |(q, genes, edges, below), row| {
                *edges += 1;
                for gene in row.iter().take(2) {
                    if !genes.contains(gene) {
                        genes.insert(gene.to_owned());
                    }
                }
                *below += usize::from(
                    q.and_then(|index| row.get(index))
                        .and_then(number)
                        .is_some_and(|value| value < 0.05),
                );
            },
        )?;
        writeln!(
            out,
            "`{}`: {edges} edges over {} genes.",
            path.file_name().unwrap_or_default().to_string_lossy(),
            genes.len()
        )?;
        if q.is_some() {
            writeln!(
                out,
                "{below} edges have q < 0.05 (Benjamini–Hochberg over all evaluated pairs)."
            )?;
        }
    }
    if dense.is_some() {
        writeln!(out, "A dense correlation matrix was exported.")?;
    }
    Ok(())
}

fn modules(out: &mut String, corr: &Tables<'_>, top: usize) -> Result<()> {
    let Some(membership) = corr.find("module_membership") else {
        return Ok(());
    };
    let Some((genes, sizes)) = membership.scan_columns(
        ["module_id", "module_size"],
        (0, BTreeMap::new()),
        |(genes, sizes), [id, size], row| {
            *genes += 1;
            if let Some((id, size)) = row.text(id).zip(row.text(size)) {
                match sizes.get_mut(id) {
                    Some(value) => size.clone_into(value),
                    None => {
                        sizes.insert(id.to_owned(), size.to_owned());
                    }
                }
            }
        },
    )?
    else {
        return Ok(());
    };
    writeln!(out, "\n## Modules\n")?;
    writeln!(out, "{} modules covering {genes} genes.", sizes.len())?;
    let Some(pathways) = corr.find("module_ora") else {
        return Ok(());
    };
    let order = |a: &(f64, [String; 3]), b: &(f64, [String; 3])| a.0.total_cmp(&b.0);
    let mut cutoff = f64::INFINITY;
    let Some(mut rows) = pathways.scan_columns(
        ["padj", "module_id", "pathway", "overlap"],
        Vec::new(),
        |rows, [padj, module, pathway, overlap], row| {
            if let Some(q) = row.number(padj)
                && q.total_cmp(&cutoff).is_lt()
            {
                let fields = [module, pathway, overlap]
                    .map(|column| row.text(column).unwrap_or_default().to_owned());
                rows.push((q, fields));
                if rows.len() >= top.saturating_mul(2) {
                    keep_top(rows, top, order);
                    cutoff = rows.last().map_or(f64::INFINITY, |row| row.0);
                }
            }
        },
    )?
    else {
        return Ok(());
    };
    keep_top(&mut rows, top, order);
    writeln!(
        out,
        "\nTop over-represented pathways (hypergeometric, BH over all module-by-pathway tests):\n\n| Module | Size | Pathway | Overlap | Adjusted p |\n| --- | ---: | --- | ---: | ---: |"
    )?;
    for (q, [module, pathway, overlap]) in rows {
        writeln!(
            out,
            "| {} | {} | {} | {} | {q:.2e} |",
            cell(&module),
            cell(sizes.get(&module).map(String::as_str).unwrap_or("?")),
            cell(&pathway),
            cell(&overlap)
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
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
}
