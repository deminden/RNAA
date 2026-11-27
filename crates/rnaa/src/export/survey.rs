//! Frozen survey consistency checks and biological-sample metadata summary.
use super::{Entry, inspection::SelectedArtifacts};
use anyhow::{Context, Result, bail};
use rnaa_storage::{
    Database, Fence,
    error::Condition,
    generations::{GenerationHead, OutputGroup},
};
use serde::{Deserialize, Serialize};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs::File,
    io::{self, Read},
    path::Path,
};

#[derive(Serialize)]
pub(super) struct SurveyProof {
    matrix_sha256: String,
    matrix_bytes: u64,
    correlation_input_generation: Option<String>,
    shared_dependencies: BTreeMap<String, String>,
    #[serde(skip)]
    pub(super) design_contract: Option<SurveyDesign>,
}

#[derive(Deserialize)]
pub(super) struct SurveyDesign {
    samples: Vec<String>,
    columns: BTreeMap<String, SurveyColumn>,
}

#[derive(Deserialize)]
#[serde(tag = "type", rename_all = "lowercase")]
enum SurveyColumn {
    Factor { values: Vec<String> },
    Numeric { values: Vec<f64> },
}

impl SurveyColumn {
    fn len(&self) -> usize {
        match self {
            Self::Factor { values } => values.len(),
            Self::Numeric { values } => values.len(),
        }
    }

    fn matches(&self, row: usize, actual: &str) -> bool {
        match self {
            Self::Factor { values } => values[row] == actual,
            Self::Numeric { values } => actual
                .parse::<f64>()
                .is_ok_and(|value| value.is_finite() && value == values[row]),
        }
    }
}

#[derive(Debug, Serialize)]
pub(super) struct SurveySummary<'a> {
    schema_version: u32,
    sample_count: usize,
    gene_count: usize,
    correlation_gene_count: usize,
    metadata_columns: Vec<String>,
    differential_tables: usize,
    correlation_edge_tables: usize,
    correlation_dense_tables: usize,
    module_tables: usize,
    enrichment_tables: usize,
    stratification: Option<Stratification<'a>>,
    scope: &'static str,
}

#[derive(Debug, Serialize)]
struct Stratification<'a> {
    column: &'a str,
    levels: BTreeMap<String, u64>,
    missing: u64,
}

pub(super) fn compatibility(
    db: &Database,
    de: &GenerationHead,
    corr: &GenerationHead,
    selected: &SelectedArtifacts,
) -> Result<SurveyProof> {
    let de_request = db
        .scientific_request(&de.request_sha256)?
        .context("analysis has no verified scientific request")?;
    let mut corr_request = db
        .scientific_request(&corr.request_sha256)?
        .context("correlation has no verified scientific request")?;
    let mut shared = BTreeMap::new();
    for key in ["active_cohort", "eligibility", "reference"] {
        let left = de_request
            .dependencies
            .get(key)
            .with_context(|| format!("analysis request lacks {key} identity"))?;
        let right = corr_request
            .dependencies
            .get(key)
            .with_context(|| format!("correlation request lacks {key} identity"))?;
        if left != right {
            return Err(Condition::InputChanged.with_message(format_args!(
                "correlation and analysis {key} identities differ"
            )));
        }
        shared.insert(key.into(), left.clone());
    }
    drop(de_request);
    let matrices = selected.files.iter().filter(|file| {
        selected.heads[file.owner].output_group == OutputGroup::De
            && !file.is_provenance()
            && super::is_native_vst(&file.source)
    });
    let vst = &rnaa_runtime::exactly_one(matrices)
        .context("survey requires exactly one selected VST matrix")?
        .source;
    if super::recorded_matrix(&corr_request.inputs, vst).is_none() {
        return Err(Condition::InputChanged
            .with_message("correlation input does not match the selected analysis VST matrix"));
    }
    let design_contract = serde_json::from_value(std::mem::take(
        corr_request
            .parameters
            .get_mut("design_contract")
            .context("correlation design contract is missing")?,
    ))
    .context("correlation design contract is invalid")?;
    drop(corr_request);
    let lineage = db.generation_lineage(corr)?;
    let matches_matrix = |input: &rnaa_storage::ManifestArtifact| {
        input.kind == "MATRIX"
            && input.checksum_type == "sha256"
            && input.checksum == vst.checksum
            && input.bytes == vst.bytes
    };
    let witnesses = lineage
        .dependencies
        .iter()
        .filter(|edge| matches_matrix(&edge.input))
        .map(|edge| Some(&edge.producer_generation_id))
        .chain(
            lineage
                .external_inputs
                .iter()
                .filter(|input| matches_matrix(input))
                .map(|_| None),
        );
    let producer = rnaa_runtime::exactly_one(witnesses)
        .context("correlation matrix identity lacks one verified lineage witness")?;
    Ok(SurveyProof {
        matrix_sha256: vst.checksum.clone(),
        matrix_bytes: vst.bytes,
        correlation_input_generation: producer.cloned(),
        shared_dependencies: shared,
        design_contract,
    })
}

fn table<'a>(entries: &'a [Entry], name: &str) -> Result<&'a Entry> {
    rnaa_runtime::exactly_one(entries.iter().filter(|entry| entry.output == name))
        .with_context(|| format!("survey requires exactly one {name} table"))
}

struct SurveyReader<'a> {
    file: File,
    fence: &'a Fence<'a>,
}

impl Read for SurveyReader<'_> {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        self.fence
            .poll()
            .map_err(|error| rnaa_storage::error::io_error(io::ErrorKind::Other, error))?;
        self.file.read(buffer)
    }
}

type SurveyTable<'a> = csv::Reader<SurveyReader<'a>>;

fn reader<'a>(path: &Path, fence: &'a Fence<'a>) -> Result<SurveyTable<'a>> {
    Ok(csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(SurveyReader {
            file: File::open(path)?,
            fence,
        }))
}

fn open_table<'a>(
    root: &Path,
    entries: &[Entry],
    name: &str,
    fence: &'a Fence<'a>,
) -> Result<SurveyTable<'a>> {
    reader(&root.join(&table(entries, name)?.output), fence)
}

pub(super) fn summarize<'a>(
    root: &Path,
    entries: &'a [Entry],
    stratify: Option<&'a str>,
    design_contract: Option<&SurveyDesign>,
    fence: &Fence<'_>,
) -> Result<(SurveySummary<'a>, &'a Entry)> {
    let source = table(entries, "de/sample_metadata.tsv")?;
    if source.source.kind != "SAMPLESHEET" {
        bail!("survey metadata output missing");
    }
    let Metadata {
        headers,
        samples,
        levels,
        missing,
    } = read_metadata(&root.join(&source.output), stratify, design_contract, fence)?;
    let genes = analysis_genes(root, entries, &samples, fence)?;
    let correlation_genes = correlation_genes(root, entries, &samples, &genes, fence)?;
    check_de_tables(root, entries, &genes, fence)?;
    check_network_tables(root, entries, &correlation_genes, fence)?;
    check_module_scores(root, entries, &samples, fence)?;
    fence.poll()?;
    let tables = |kind: &str| {
        entries
            .iter()
            .filter(|entry| entry.source.kind == kind)
            .count()
    };
    let summary = SurveySummary {
        schema_version: 1,
        sample_count: samples.len(),
        gene_count: genes.len(),
        correlation_gene_count: correlation_genes.len(),
        metadata_columns: headers.iter().map(str::to_owned).collect(),
        differential_tables: tables("DE_TABLE"),
        correlation_edge_tables: tables("CORR_EDGES"),
        correlation_dense_tables: tables("CORR_DENSE"),
        module_tables: tables("CORR_MODULES"),
        enrichment_tables: tables("ENRICHMENT_TABLE"),
        stratification: stratify.map(|column| Stratification {
            column,
            levels,
            missing,
        }),
        scope: "frozen biological-sample metadata from the selected analysis generation",
    };
    Ok((summary, source))
}

/// Frozen sample metadata headers, ordered IDs and stratification counts.
struct Metadata {
    headers: csv::StringRecord,
    samples: Vec<String>,
    levels: BTreeMap<String, u64>,
    missing: u64,
}

fn read_metadata(
    path: &Path,
    stratify: Option<&str>,
    design: Option<&SurveyDesign>,
    fence: &Fence<'_>,
) -> Result<Metadata> {
    let mut metadata = reader(path, fence)?;
    let headers = metadata.headers()?.clone();
    let sample_index = headers
        .iter()
        .position(|name| name == "sample_id")
        .context("frozen sample metadata has no sample_id")?;
    let field = stratify
        .map(|name| {
            if name.trim().is_empty() || name != name.trim() {
                return Err(Condition::InvalidInput.with_message("stratification column must be nonempty and trimmed"));
            }
            let indices = headers.iter().enumerate().filter(|(_, column)| *column == name);
            rnaa_runtime::exactly_one(indices).map(|(index, _)| index).ok_or_else(|| {
                Condition::InvalidInput.with_message(format_args!("stratification column {name:?} is missing or ambiguous in frozen sample metadata"))
            })
        })
        .transpose()?;
    let mut design_columns = Vec::new();
    if let Some(design) = design {
        for (name, column) in &design.columns {
            let index = headers
                .iter()
                .position(|header| header == name)
                .ok_or_else(|| {
                    Condition::InputChanged.with_message(format_args!(
                        "correlation covariate {name:?} is missing from frozen sample metadata"
                    ))
                })?;
            if column.len() != design.samples.len() {
                return Err(Condition::InputChanged
                    .with_message("correlation design values have the wrong length"));
            }
            design_columns.push((name, column, index));
        }
    }
    let mut samples = Vec::new();
    let mut levels = BTreeMap::<String, u64>::new();
    let mut missing = 0_u64;
    let mut record = csv::StringRecord::new();
    while metadata.read_record(&mut record)? {
        fence.check()?;
        let sample = record
            .get(sample_index)
            .context("metadata row lacks sample ID")?;
        if let Some(design) = design {
            let row = samples.len();
            if design.samples.get(row).map(String::as_str) != Some(sample) {
                return Err(design_sample_mismatch());
            }
            for (name, column, index) in &design_columns {
                fence.check()?;
                if !record
                    .get(*index)
                    .is_some_and(|value| column.matches(row, value))
                {
                    return Err(Condition::InputChanged.with_message(format_args!(
                        "correlation covariate {name:?} differs from frozen sample metadata"
                    )));
                }
            }
        }
        samples.push(sample.to_owned());
        if let Some(index) = field {
            let value = record
                .get(index)
                .context("metadata row lacks stratification value")?;
            if value.is_empty() {
                missing += 1;
            } else {
                *levels.entry(value.to_string()).or_default() += 1;
            }
        }
    }
    if samples.is_empty() {
        bail!("survey sample metadata is empty");
    }
    if design.is_some_and(|design| design.samples.len() != samples.len()) {
        return Err(design_sample_mismatch());
    }
    let mut unique = BTreeSet::new();
    for sample in &samples {
        fence.check()?;
        if sample.trim().is_empty() || !unique.insert(sample) {
            return Err(Condition::InputChanged
                .with_message("frozen sample IDs must be nonempty and unique"));
        }
    }
    Ok(Metadata {
        headers,
        samples,
        levels,
        missing,
    })
}

fn design_sample_mismatch() -> anyhow::Error {
    Condition::InputChanged
        .with_message("correlation design sample IDs differ from frozen sample metadata")
}

fn check_sample_header(
    table: &mut SurveyTable<'_>,
    row_label: &str,
    name: &str,
    samples: &[String],
) -> Result<()> {
    let header = table.headers()?;
    if header.get(0) != Some(row_label)
        || !header.iter().skip(1).eq(samples.iter().map(String::as_str))
    {
        return Err(Condition::InputChanged.with_message(format_args!(
            "{name} sample IDs differ from frozen sample metadata"
        )));
    }
    Ok(())
}

fn gene_subset<'a>(
    table: &mut SurveyTable<'_>,
    column: usize,
    name: &str,
    genes: &'a BTreeSet<Vec<u8>>,
    fence: &Fence<'_>,
) -> Result<BTreeSet<&'a [u8]>> {
    let mut seen = BTreeSet::new();
    let mut row = csv::ByteRecord::new();
    while table.read_byte_record(&mut row)? {
        fence.check()?;
        if !row
            .get(column)
            .and_then(|id| genes.get(id))
            .is_some_and(|id| seen.insert(id.as_slice()))
        {
            return Err(Condition::InputChanged.with_message(format_args!(
                "{name} genes are duplicated or absent from the analysis matrix"
            )));
        }
    }
    if seen.is_empty() {
        return Err(Condition::InputChanged.with_message(format_args!("{name} contains no genes")));
    }
    Ok(seen)
}

/// Gene IDs shared, in order, by the count, normalised and VST matrices.
fn analysis_genes(
    root: &Path,
    entries: &[Entry],
    samples: &[String],
    fence: &Fence<'_>,
) -> Result<BTreeSet<Vec<u8>>> {
    let mut matrices = [
        open_table(root, entries, "de/gene_counts.tsv", fence)?,
        open_table(root, entries, "de/gene_norm_counts.tsv", fence)?,
        open_table(root, entries, "de/vst.tsv", fence)?,
    ];
    for matrix in &mut matrices {
        check_sample_header(matrix, "gene_id", "survey matrix", samples)?;
    }
    let mut genes = BTreeSet::new();
    let mut rows = [
        csv::ByteRecord::new(),
        csv::ByteRecord::new(),
        csv::ByteRecord::new(),
    ];
    loop {
        fence.check()?;
        let mut present = 0;
        for (matrix, row) in matrices.iter_mut().zip(&mut rows) {
            present += usize::from(matrix.read_byte_record(row)?);
        }
        match present {
            0 => break,
            3 => {}
            _ => {
                return Err(Condition::InputChanged
                    .with_message("survey matrices have different gene counts"));
            }
        }
        let first = rows[0].get(0).unwrap_or_default();
        if first.is_empty()
            || rows[1..].iter().any(|row| row.get(0) != Some(first))
            || !genes.insert(first.to_vec())
        {
            return Err(Condition::InputChanged.with_message(
                "survey matrices contain inconsistent, duplicate or empty gene IDs",
            ));
        }
    }
    if genes.is_empty() {
        bail!("survey matrices contain no genes");
    }
    Ok(genes)
}

fn correlation_genes<'a>(
    root: &Path,
    entries: &[Entry],
    samples: &[String],
    genes: &'a BTreeSet<Vec<u8>>,
    fence: &Fence<'_>,
) -> Result<BTreeSet<&'a [u8]>> {
    let mut adjusted = open_table(root, entries, "corr/adjusted_matrix.tsv", fence)?;
    check_sample_header(&mut adjusted, "gene_id", "correlation matrix", samples)?;
    gene_subset(&mut adjusted, 0, "correlation matrix", genes, fence)
}

fn check_de_tables(
    root: &Path,
    entries: &[Entry],
    genes: &BTreeSet<Vec<u8>>,
    fence: &Fence<'_>,
) -> Result<()> {
    for entry in entries
        .iter()
        .filter(|entry| entry.source.kind == "DE_TABLE")
    {
        let mut result = reader(&root.join(&entry.output), fence)?;
        let gene_column = result
            .headers()?
            .iter()
            .position(|name| name == "gene_id")
            .context("DE result lacks gene_id")?;
        gene_subset(&mut result, gene_column, "DE result", genes, fence)?;
    }
    Ok(())
}

fn check_network_tables(
    root: &Path,
    entries: &[Entry],
    correlation_genes: &BTreeSet<&[u8]>,
    fence: &Fence<'_>,
) -> Result<()> {
    for entry in entries {
        let output = &entry.output;
        match entry.source.kind.as_str() {
            "CORR_EDGES" => {
                let mut edges = reader(&root.join(output), fence)?;
                let columns = edges.headers()?;
                let first = columns
                    .iter()
                    .position(|name| matches!(name, "gene_a" | "gene_a_id"))
                    .context("correlation edges lack gene_a")?;
                let second = columns
                    .iter()
                    .position(|name| matches!(name, "gene_b" | "gene_b_id"))
                    .context("correlation edges lack gene_b")?;
                check_gene_references(
                    &mut edges,
                    [first, second],
                    correlation_genes,
                    "correlation edges reference genes absent from the selected matrix",
                    fence,
                )?;
            }
            "CORR_DENSE" => check_dense(
                &mut reader(&root.join(output), fence)?,
                correlation_genes,
                fence,
            )?,
            _ if module_gene_table(output) => {
                let mut table = reader(&root.join(output), fence)?;
                let gene = table
                    .headers()?
                    .iter()
                    .position(|name| name == "gene")
                    .context("module table lacks gene column")?;
                check_gene_references(
                    &mut table,
                    [gene],
                    correlation_genes,
                    "module table references genes absent from the selected matrix",
                    fence,
                )?;
            }
            _ => {}
        }
    }
    Ok(())
}

fn check_dense(
    dense: &mut SurveyTable<'_>,
    correlation_genes: &BTreeSet<&[u8]>,
    fence: &Fence<'_>,
) -> Result<()> {
    let header = dense.byte_headers()?.clone();
    if header.get(0) != Some(b"gene_id".as_slice()) {
        bail!("dense correlation lacks a gene_id header");
    }
    let mut columns = header.iter().skip(1);
    let ids: BTreeSet<&[u8]> = columns.clone().collect();
    if ids.len() + 1 != header.len() || ids != *correlation_genes {
        return Err(Condition::InputChanged
            .with_message("dense correlation columns differ from selected genes"));
    }
    let mut row = csv::ByteRecord::new();
    while dense.read_byte_record(&mut row)? {
        fence.check()?;
        let expected = columns.next().ok_or_else(|| {
            Condition::InputChanged.with_message("dense correlation has too many rows")
        })?;
        if row.get(0) != Some(expected) {
            return Err(Condition::InputChanged
                .with_message("dense correlation row IDs differ from its columns"));
        }
    }
    if columns.next().is_some() {
        return Err(Condition::InputChanged.with_message("dense correlation has too few rows"));
    }
    Ok(())
}

fn module_gene_table(output: &str) -> bool {
    matches!(
        Path::new(output).file_name().and_then(|name| name.to_str()),
        Some(
            "modules_top_genes.tsv"
                | "modules_top_genes_annotated.tsv"
                | "module_membership.tsv"
                | "module_t_values.tsv"
                | "module_t_values_annotated.tsv"
        )
    )
}

fn check_gene_references<const N: usize>(
    table: &mut SurveyTable<'_>,
    columns: [usize; N],
    genes: &BTreeSet<&[u8]>,
    missing: &str,
    fence: &Fence<'_>,
) -> Result<()> {
    let mut row = csv::ByteRecord::new();
    while table.read_byte_record(&mut row)? {
        fence.check()?;
        if !columns
            .iter()
            .all(|&index| row.get(index).is_some_and(|id| genes.contains(id)))
        {
            return Err(Condition::InputChanged.with_message(missing));
        }
    }
    Ok(())
}

fn check_module_scores(
    root: &Path,
    entries: &[Entry],
    samples: &[String],
    fence: &Fence<'_>,
) -> Result<()> {
    for entry in entries
        .iter()
        .filter(|entry| entry.output == "corr/module_eigengenes.tsv")
    {
        let mut scores = reader(&root.join(&entry.output), fence)?;
        check_sample_header(&mut scores, "module_id", "module score", samples)?;
        let mut modules = BTreeSet::new();
        let mut row = csv::ByteRecord::new();
        while scores.read_byte_record(&mut row)? {
            fence.check()?;
            let id = row.get(0).context("module score row lacks module ID")?;
            if id.is_empty() || !modules.insert(id.to_vec()) {
                bail!("module score IDs must be nonempty and unique");
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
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
}
