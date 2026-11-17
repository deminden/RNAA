//! A single Markdown summary of one export: samples and size factors, a sample
//! PCA of the transformed matrix, contrasts with counts of significant genes,
//! correlation edges, modules and their top enrichments.
//!
//! The report reads only the export directory (plain tables written by
//! `rnaa export`), never the catalog, so it can be produced for any export
//! that was copied elsewhere.
use crate::cli::ReportArgs;
use anyhow::{Context, Result, bail};
use std::{
    cmp::Ordering,
    collections::BinaryHeap,
    fmt::Write as _,
    fs,
    path::{Path, PathBuf},
};

/// Genes with the largest variance used for the sample PCA.
const PCA_GENES: usize = 500;
/// Largest sample count shown as a per-sample table.
const SAMPLE_TABLE_LIMIT: usize = 60;

pub(crate) fn run(root: &Path, args: ReportArgs) -> Result<()> {
    let export = match args.export {
        Some(path) => path,
        None => latest_export(&root.join("exports"))?,
    };
    if !export.is_dir() {
        bail!("export directory not found: {}", export.display());
    }
    if !(args.alpha > 0.0 && args.alpha < 1.0) {
        bail!("--alpha must be within (0, 1)");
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

struct Table {
    headers: Vec<String>,
    rows: Vec<Vec<String>>,
}

impl Table {
    fn column(&self, name: &str) -> Option<usize> {
        self.headers.iter().position(|header| header == name)
    }
}

/// The exported table `stem` (TSV or CSV) under `directory`, if present.
fn find(directory: &Path, stem: &str) -> Option<PathBuf> {
    ["tsv", "csv"]
        .into_iter()
        .map(|extension| directory.join(format!("{stem}.{extension}")))
        .find(|path| path.is_file())
}

fn reader(path: &Path) -> Result<csv::Reader<fs::File>> {
    let delimiter = if path.extension().is_some_and(|ext| ext == "csv") {
        b','
    } else {
        b'\t'
    };
    csv::ReaderBuilder::new()
        .delimiter(delimiter)
        .flexible(true)
        .from_path(path)
        .with_context(|| format!("failed to read {}", path.display()))
}

fn read(path: &Path) -> Result<Table> {
    let mut reader = reader(path)?;
    let headers = reader.headers()?.iter().map(str::to_string).collect();
    let rows = reader
        .records()
        .map(|record| Ok(record?.iter().map(str::to_string).collect()))
        .collect::<Result<_>>()?;
    Ok(Table { headers, rows })
}

fn number(value: &str) -> Option<f64> {
    value.parse::<f64>().ok().filter(|value| !value.is_nan())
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
        && let Ok(manifest) = serde_json::from_slice::<serde_json::Value>(&bytes)
    {
        writeln!(
            out,
            "Project `{}`, export attempt `{}`.",
            manifest["project_id"].as_str().unwrap_or("?"),
            manifest["attempt_id"].as_str().unwrap_or("?"),
        )?;
        if let Some(heads) = manifest["generations"].as_array() {
            writeln!(out, "\n| Output | Generation |\n| --- | --- |")?;
            for head in heads {
                writeln!(
                    out,
                    "| {} | `{}` |",
                    head["output_group"].as_str().unwrap_or("?"),
                    head["generation_id"].as_str().unwrap_or("?")
                )?;
            }
        }
    }
    let de = export.join("de");
    samples(&mut out, &de)?;
    pca(&mut out, &de)?;
    contrasts(&mut out, &de, alpha, top)?;
    let corr = export.join("corr");
    correlation(&mut out, &corr)?;
    modules(&mut out, &corr, top)?;
    Ok(out)
}

fn samples(out: &mut String, de: &Path) -> Result<()> {
    let metadata = find(de, "sample_metadata")
        .map(|path| read(&path))
        .transpose()?;
    let factors = find(de, "size_factors")
        .map(|path| read(&path))
        .transpose()?;
    if metadata.is_none() && factors.is_none() {
        return Ok(());
    }
    writeln!(out, "\n## Samples\n")?;
    if let Some(metadata) = &metadata {
        writeln!(
            out,
            "{} samples; metadata columns: {}.",
            metadata.rows.len(),
            metadata
                .headers
                .iter()
                .skip(1)
                .cloned()
                .collect::<Vec<_>>()
                .join(", ")
        )?;
    }
    let Some(factors) = factors else {
        return Ok(());
    };
    let column = factors.column("size_factor").unwrap_or(1);
    let mut values: Vec<f64> = factors
        .rows
        .iter()
        .filter_map(|row| row.get(column).and_then(|value| number(value)))
        .collect();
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
        .rows
        .iter()
        .filter(|row| {
            row.get(column)
                .and_then(|value| number(value))
                .is_some_and(|value| value < middle / 4.0 || value > middle * 4.0)
        })
        .map(|row| row[0].as_str())
        .collect();
    if !outside.is_empty() {
        writeln!(
            out,
            "\n**Note:** size factors more than four-fold from the median: {}.",
            outside.join(", ")
        )?;
    }
    if factors.rows.len() <= SAMPLE_TABLE_LIMIT {
        let extra = metadata
            .as_ref()
            .map(|metadata| metadata.headers.iter().skip(1).cloned().collect::<Vec<_>>())
            .unwrap_or_default();
        write!(out, "\n| Sample | Size factor |")?;
        for header in &extra {
            write!(out, " {header} |")?;
        }
        write!(out, "\n| --- | ---: |")?;
        for _ in &extra {
            write!(out, " --- |")?;
        }
        writeln!(out)?;
        for row in &factors.rows {
            let value = row.get(column).and_then(|value| number(value));
            write!(
                out,
                "| {} | {} |",
                row[0],
                value.map_or("NA".into(), |value| format!("{value:.3}"))
            )?;
            let fields = metadata
                .as_ref()
                .and_then(|metadata| metadata.rows.iter().find(|meta| meta[0] == row[0]));
            for index in 1..=extra.len() {
                let field = fields
                    .and_then(|fields| fields.get(index))
                    .map_or("", String::as_str);
                write!(out, " {field} |")?;
            }
            writeln!(out)?;
        }
    }
    Ok(())
}

/// A gene row kept for PCA, ordered by variance (smallest first in the heap).
struct Row(f64, Vec<f64>);
impl PartialEq for Row {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for Row {}
impl PartialOrd for Row {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Row {
    fn cmp(&self, other: &Self) -> Ordering {
        other.0.total_cmp(&self.0)
    }
}

fn pca(out: &mut String, de: &Path) -> Result<()> {
    let Some(path) = find(de, "vst") else {
        return Ok(());
    };
    let mut reader = reader(&path)?;
    let samples: Vec<String> = reader
        .headers()?
        .iter()
        .skip(1)
        .map(str::to_string)
        .collect();
    if samples.len() < 3 {
        return Ok(());
    }
    // Stream the matrix, keeping the most variable genes.
    let mut kept = BinaryHeap::new();
    let mut genes = 0_usize;
    for record in reader.records() {
        let record = record?;
        let values: Option<Vec<f64>> = record.iter().skip(1).map(number).collect();
        let Some(values) = values.filter(|values| values.len() == samples.len()) else {
            continue;
        };
        genes += 1;
        let mean = values.iter().sum::<f64>() / values.len() as f64;
        let centred: Vec<f64> = values.iter().map(|value| value - mean).collect();
        let variance = centred.iter().map(|value| value * value).sum::<f64>();
        kept.push(Row(variance, centred));
        if kept.len() > PCA_GENES {
            kept.pop();
        }
    }
    if kept.len() < 2 {
        return Ok(());
    }
    let rows = kept.into_vec();
    let matrix = nalgebra::DMatrix::from_fn(samples.len(), rows.len(), |sample, gene| {
        rows[gene].1[sample]
    });
    let svd = matrix.svd(true, false);
    let u = svd.u.context("PCA did not produce sample scores")?;
    let singular = svd.singular_values;
    let total: f64 = singular.iter().map(|value| value * value).sum();
    if total <= 0.0 {
        return Ok(());
    }
    let mut order: Vec<usize> = (0..singular.len()).collect();
    order.sort_by(|&a, &b| singular[b].total_cmp(&singular[a]));
    let explained = |index: usize| 100.0 * singular[order[index]].powi(2) / total;
    writeln!(out, "\n## Sample PCA\n")?;
    writeln!(
        out,
        "Variance-stabilised matrix, {} most variable of {genes} genes, centred per gene.",
        rows.len()
    )?;
    let components = order.len().min(3);
    let shares: Vec<String> = (0..components)
        .map(|index| format!("PC{} {:.1}%", index + 1, explained(index)))
        .collect();
    writeln!(out, "Variance explained: {}.", shares.join(", "))?;
    if samples.len() <= SAMPLE_TABLE_LIMIT && components >= 2 {
        writeln!(out, "\n| Sample | PC1 | PC2 |\n| --- | ---: | ---: |")?;
        for (index, sample) in samples.iter().enumerate() {
            let score =
                |component: usize| u[(index, order[component])] * singular[order[component]];
            writeln!(out, "| {sample} | {:.2} | {:.2} |", score(0), score(1))?;
        }
    }
    Ok(())
}

fn contrasts(out: &mut String, de: &Path, alpha: f64, top: usize) -> Result<()> {
    let mut tables: Vec<PathBuf> = fs::read_dir(de)
        .map(|entries| {
            entries
                .filter_map(|entry| entry.ok().map(|entry| entry.path()))
                .filter(|path| {
                    let name = path.file_name().unwrap_or_default().to_string_lossy();
                    name.starts_with("de_")
                        && !name.contains("_annotated")
                        && (name.ends_with(".tsv") || name.ends_with(".csv"))
                })
                .collect()
        })
        .unwrap_or_default();
    if tables.is_empty() {
        return Ok(());
    }
    tables.sort();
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
    for path in &tables {
        let table = read(path)?;
        let (Some(lfc), Some(padj)) = (table.column("log2FoldChange"), table.column("padj")) else {
            continue;
        };
        let name = path
            .file_stem()
            .unwrap_or_default()
            .to_string_lossy()
            .trim_start_matches("de_")
            .to_string();
        let mut tested = 0;
        let mut up = 0;
        let mut down = 0;
        let mut significant = Vec::new();
        for row in &table.rows {
            let Some(q) = row.get(padj).and_then(|value| number(value)) else {
                continue;
            };
            tested += 1;
            if q < alpha {
                let change = row.get(lfc).and_then(|value| number(value)).unwrap_or(0.0);
                if change > 0.0 {
                    up += 1;
                } else {
                    down += 1;
                }
                significant.push((q, row[0].clone(), change));
            }
        }
        writeln!(
            out,
            "| {name} | {tested} | {} | {up} | {down} |",
            significant.len()
        )?;
        significant.sort_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)));
        significant.truncate(top);
        tops.push((name, significant));
    }
    for (name, genes) in tops.into_iter().filter(|(_, genes)| !genes.is_empty()) {
        writeln!(
            out,
            "\nTop genes, {name}:\n\n| Gene | log2 fold change | Adjusted p |\n| --- | ---: | ---: |"
        )?;
        for (q, gene, change) in genes {
            writeln!(out, "| {gene} | {change:.2} | {q:.2e} |")?;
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
        let table = read(&path)?;
        let mut genes = std::collections::BTreeSet::new();
        for row in &table.rows {
            genes.extend(row.iter().take(2).cloned());
        }
        writeln!(
            out,
            "`{}`: {} edges over {} genes.",
            path.file_name().unwrap_or_default().to_string_lossy(),
            table.rows.len(),
            genes.len()
        )?;
        if let Some(q) = table.column("q_value") {
            let below = table
                .rows
                .iter()
                .filter(|row| {
                    row.get(q)
                        .and_then(|value| number(value))
                        .is_some_and(|q| q < 0.05)
                })
                .count();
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

fn modules(out: &mut String, corr: &Path, top: usize) -> Result<()> {
    let Some(path) = find(corr, "module_membership") else {
        return Ok(());
    };
    let membership = read(&path)?;
    let (Some(id), Some(size)) = (
        membership.column("module_id"),
        membership.column("module_size"),
    ) else {
        return Ok(());
    };
    let mut sizes = std::collections::BTreeMap::new();
    for row in &membership.rows {
        if let (Some(module), Some(size)) = (row.get(id), row.get(size)) {
            sizes.insert(module.clone(), size.clone());
        }
    }
    writeln!(out, "\n## Modules\n")?;
    writeln!(
        out,
        "{} modules covering {} genes.",
        sizes.len(),
        membership.rows.len()
    )?;
    if let Some(path) = find(corr, "module_ora") {
        let table = read(&path)?;
        if let (Some(module), Some(pathway), Some(overlap), Some(padj)) = (
            table.column("module_id"),
            table.column("pathway"),
            table.column("overlap"),
            table.column("padj"),
        ) {
            let mut rows: Vec<(f64, &Vec<String>)> = table
                .rows
                .iter()
                .filter_map(|row| {
                    row.get(padj)
                        .and_then(|value| number(value))
                        .map(|q| (q, row))
                })
                .collect();
            rows.sort_by(|a, b| a.0.total_cmp(&b.0));
            writeln!(
                out,
                "\nTop over-represented pathways (hypergeometric, BH over all module-by-pathway tests):\n\n| Module | Size | Pathway | Overlap | Adjusted p |\n| --- | ---: | --- | ---: | ---: |"
            )?;
            for (q, row) in rows.into_iter().take(top) {
                writeln!(
                    out,
                    "| {} | {} | {} | {} | {q:.2e} |",
                    row[module],
                    sizes.get(&row[module]).map_or("?", String::as_str),
                    row[pathway],
                    row[overlap]
                )?;
            }
        }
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
        fs::write(
            export.join("export-manifest.json"),
            r#"{"project_id":"p1","attempt_id":"a1","generations":[{"output_group":"de","generation_id":"g1"}]}"#,
        )?;
        fs::write(
            de.join("sample_metadata.tsv"),
            "sample_id\tcondition\nS1\tA\nS2\tA\nS3\tB\nS4\tB\n",
        )?;
        fs::write(
            de.join("size_factors.tsv"),
            "sample\tsize_factor\nS1\t1.0\nS2\t0.9\nS3\t1.1\nS4\t5.0\n",
        )?;
        let mut vst = String::from("gene_id\tS1\tS2\tS3\tS4\n");
        for gene in 0..20 {
            let shift = if gene % 2 == 0 { 2.0 } else { -2.0 };
            vst.push_str(&format!(
                "G{gene}\t{}\t{}\t{}\t{}\n",
                5.0,
                5.1,
                5.0 + shift,
                5.1 + shift + gene as f64 * 0.01
            ));
        }
        fs::write(de.join("vst.tsv"), vst)?;
        fs::write(
            de.join("de_condition_B_vs_A.tsv"),
            "gene_id\tbaseMean\tlog2FoldChange\tlfcSE\tstat\tpvalue\tpadj\nG1\t10\t2\t0.1\t20\t1e-10\t1e-8\nG2\t10\t-1\t0.1\t-10\t1e-4\t0.01\nG3\t10\t0.1\t0.1\t1\t0.3\t0.5\nG4\t1\t0\t1\t0\t1\tNA\n",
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
            "module_id\tmodule_size\tpathway\tpathway_size\toverlap\texpected\tfold_enrichment\tp_value\tpadj\nM0001\t2\tP1\t3\t2\t0.3\t6.6\t1e-3\t2e-3\n",
        )?;
        let text = render(&export, 0.1, 5)?;
        for expected in [
            "Project `p1`",
            "4 samples; metadata columns: condition.",
            "more than four-fold from the median: S4",
            "Variance explained: PC1",
            "| condition_B_vs_A | 3 | 2 | 1 | 1 |",
            "| G1 | 2.00 | 1.00e-8 |",
            "3 edges over 4 genes.",
            "2 edges have q < 0.05",
            "1 modules covering 2 genes.",
            "| M0001 | 2 | P1 | 2 | 2.00e-3 |",
        ] {
            assert!(text.contains(expected), "missing {expected:?} in\n{text}");
        }
        assert_eq!(latest_export(&root.path().join("exports"))?, export);
        Ok(())
    }
}
