//! GTF annotation derivation and normalized transcript mapping validation.
use super::planning::{GtfPlan, Lines, source_text};
use anyhow::{Context, Result};
use regex::Regex;
use rnaa_runtime::metrics::{Counted, Counter};
use rnaa_storage::model::ReferenceBundle;
use rnaa_storage::{ArtifactKind, Fence, ManifestArtifact, error::Condition, util::HashingWriter};
use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::path::Path;

fn gtf_fields(line: &str) -> Option<(&str, &str)> {
    let mut fields = line.split('\t');
    let feature = fields.nth(2)?;
    let attributes = fields.nth(5)?;
    fields.next().is_none().then_some((feature, attributes))
}

struct Patterns {
    transcript: Regex,
    gene: Regex,
    name: Regex,
    biotype: Regex,
}
impl Patterns {
    fn new() -> Result<Self> {
        Ok(Self {
            transcript: Regex::new(r#"transcript_id "([^"]+)""#)?,
            gene: Regex::new(r#"gene_id "([^"]+)""#)?,
            name: Regex::new(r#"gene_name "([^"]+)""#)?,
            biotype: Regex::new(r#"(gene_biotype|gene_type) "([^"]+)""#)?,
        })
    }
    fn attributes<'a>(&self, text: &'a str) -> Attributes<'a> {
        let capture = |pattern: &Regex, group| {
            pattern
                .captures(text)
                .and_then(|c| c.get(group))
                .map(|m| m.as_str())
        };
        Attributes {
            transcript: capture(&self.transcript, 1),
            gene: capture(&self.gene, 1),
            name: capture(&self.name, 1),
            biotype: capture(&self.biotype, 2),
        }
    }
}

pub(super) struct Attributes<'a> {
    transcript: Option<&'a str>,
    gene: Option<&'a str>,
    name: Option<&'a str>,
    biotype: Option<&'a str>,
}

pub(super) fn scan_rows(
    mut reader: Lines<'_>,
    expected: Option<&GtfPlan>,
    mut visit: impl FnMut(&str, Attributes<'_>, u64) -> Result<()>,
) -> Result<GtfPlan> {
    let condition = if expected.is_some() {
        Condition::InputChanged
    } else {
        Condition::InvalidInput
    };
    let patterns = Patterns::new()?;
    let mut line = Vec::new();
    let mut observed = GtfPlan::default();
    while reader.next(&mut line)? {
        let text = source_text(&line, condition)?;
        if text.trim().is_empty() || text.starts_with('#') {
            continue;
        }
        let number = reader.rows;
        let (feature, raw) = gtf_fields(text).ok_or_else(|| {
            condition.with_message(format_args!(
                "GTF line {number} must have exactly nine tab-separated columns"
            ))
        })?;
        let attributes = patterns.attributes(raw);
        observed.rows += 1;
        observed.string_bytes = observed
            .string_bytes
            .checked_add(attributes.string_bytes()?)
            .context("GTF string count overflows")?;
        if expected.is_some_and(|plan| {
            observed.rows > plan.rows || observed.string_bytes > plan.string_bytes
        }) {
            return Err(condition.with_message("GTF exceeds its planned row/string promise"));
        }
        visit(feature, attributes, number)?;
    }
    observed.decoded_bytes = reader.bytes;
    observed.decoded_sha256 = reader.digest();
    observed.max_line = reader.max_line;
    if let Some(plan) = expected {
        if observed.decoded_bytes != plan.decoded_bytes
            || observed.decoded_sha256 != plan.decoded_sha256
        {
            return Err(condition.with_message("GTF changed after reference planning"));
        }
    } else if observed.rows == 0 {
        return Err(condition.with_message("reference GTF has no annotation rows"));
    }
    Ok(observed)
}

impl Attributes<'_> {
    fn string_bytes(&self) -> Result<u64> {
        [self.transcript, self.gene, self.name, self.biotype]
            .into_iter()
            .flatten()
            .try_fold(0_u64, |sum, value| {
                sum.checked_add(value.len() as u64)
                    .context("GTF string accounting overflows")
            })
    }
}

#[derive(serde::Serialize)]
pub(super) struct MappingSummary {
    indexed_transcripts: usize,
    mapped_transcripts: usize,
    unmapped_transcripts: usize,
    unmapped_examples: Vec<String>,
}

pub(super) fn validate_index_mapping(
    bundle: &ReferenceBundle,
    mapping: &ManifestArtifact,
    expected: &super::planning::FastaPlan,
    fence: &Fence<'_>,
) -> Result<MappingSummary> {
    fence.poll()?;
    let _phase = rnaa_runtime::metrics::phase("refs.validate_index");
    let mut table = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(mapping.reader_checked(fence)?);
    let mut mapped = BTreeSet::new();
    let mut row = csv::StringRecord::new();
    while table.read_record(&mut row)? {
        fence.check()?;
        mapped.insert(row.get(0).unwrap_or_default().to_string());
    }
    table.into_inner().finish()?;
    let mut unique = BTreeSet::new();
    let mut unmapped_examples = Vec::new();
    let mut matched = 0;
    crate::quant::QuantIndexPlan::visit_transcript_names(
        &bundle.kallisto_index_path,
        expected.name_bytes,
        fence,
        |name| {
            if unique.len() as u64 == expected.transcripts {
                return Err(Condition::InputChanged.with_message(
                    "reference index transcript count exceeds the planned FASTA inventory",
                ));
            }
            let id = normalize_stable_id(name);
            if id.is_empty() || !unique.insert(id.clone()) {
                return Err(Condition::InvalidInput.with_message(format_args!(
                    "ambiguous normalized reference transcript ID: {id}"
                )));
            }
            if mapped.contains(&id) {
                matched += 1;
            } else if unmapped_examples.len() < 20 {
                unmapped_examples.push(id);
            }
            Ok(())
        },
    )?;
    let indexed = unique.len();
    if indexed as u64 != expected.transcripts {
        return Err(Condition::InputChanged.with_message(
            "reference index transcript count differs from the planned FASTA inventory",
        ));
    }
    if matched == 0 {
        return Err(Condition::InvalidInput
            .with_message("reference transcriptome and GTF have no matching transcript IDs"));
    }
    fence.poll()?;
    Ok(MappingSummary {
        indexed_transcripts: indexed,
        mapped_transcripts: matched,
        unmapped_transcripts: indexed - matched,
        unmapped_examples,
    })
}

pub(super) fn build_annotation_tables(
    gtf_path: &Path,
    tx2gene_path: &Path,
    gene_annotation_path: &Path,
    expected: &GtfPlan,
    fence: &Fence<'_>,
) -> Result<[ManifestArtifact; 2]> {
    let AnnotationTables {
        tx2gene,
        gene_annotation,
    } = read_annotation_tables(gtf_path, expected, fence)?;
    if tx2gene.is_empty() || gene_annotation.is_empty() {
        return Err(
            Condition::InvalidInput.with_message("GTF contains no transcript-to-gene mappings")
        );
    }
    Ok([
        write_annotation_table(
            ArtifactKind::ReferenceTx2Gene,
            tx2gene_path,
            ["transcript_id", "gene_id"],
            tx2gene
                .into_iter()
                .map(|(transcript, gene)| [transcript, gene]),
            fence,
        )?,
        write_annotation_table(
            ArtifactKind::ReferenceGeneAnnotation,
            gene_annotation_path,
            ["gene_id", "gene_name", "gene_biotype"],
            gene_annotation
                .into_iter()
                .map(|(gene, (name, biotype))| [gene, name, biotype]),
            fence,
        )?,
    ])
}

struct AnnotationTables {
    tx2gene: BTreeMap<String, String>,
    gene_annotation: BTreeMap<String, (String, String)>,
}

fn read_annotation_tables(
    gtf_path: &Path,
    expected: &GtfPlan,
    fence: &Fence<'_>,
) -> Result<AnnotationTables> {
    let reader = Lines::from_planned_gtf(gtf_path, expected, fence)?;
    let mut tx2gene: BTreeMap<String, String> = BTreeMap::new();
    let mut gene_annotation: BTreeMap<String, (String, String)> = BTreeMap::new();

    scan_rows(reader, Some(expected), |feature, attributes, number| {
        let Some(gene_id) = attributes.gene.map(normalize_stable_id) else {
            return Err(Condition::InvalidInput
                .with_message(format_args!("GTF line {number} is missing gene_id")));
        };
        if gene_id.is_empty() {
            return Err(Condition::InvalidInput.with_message(format_args!(
                "empty normalized gene ID at GTF line {number}"
            )));
        }
        if let Some(transcript_id) = attributes.transcript.map(normalize_stable_id) {
            if transcript_id.is_empty() {
                return Err(Condition::InvalidInput.with_message(format_args!(
                    "empty normalized transcript ID at GTF line {number}"
                )));
            }
            if let Some(previous) = tx2gene.insert(transcript_id.clone(), gene_id.clone())
                && previous != gene_id
            {
                return Err(Condition::InvalidInput.with_message(format_args!(
                    "conflicting transcript-to-gene mapping for {transcript_id}"
                )));
            }
        }

        if feature == "gene" || !gene_annotation.contains_key(&gene_id) {
            gene_annotation.insert(
                gene_id,
                (
                    attributes.name.unwrap_or_default().into(),
                    attributes.biotype.unwrap_or_default().into(),
                ),
            );
        }
        Ok(())
    })?;
    fence.poll()?;

    Ok(AnnotationTables {
        tx2gene,
        gene_annotation,
    })
}

fn write_annotation_table<const N: usize>(
    kind: ArtifactKind,
    path: &Path,
    header: [&str; N],
    rows: impl IntoIterator<Item = [String; N]>,
    fence: &Fence<'_>,
) -> Result<ManifestArtifact> {
    let file = Counted::new(File::create_new(path)?, Counter::Sha256Bytes);
    let mut writer = csv::WriterBuilder::new()
        .delimiter(b'\t')
        .from_writer(HashingWriter::new(file));
    writer.write_record(header)?;
    for row in rows {
        fence.check()?;
        writer.write_record(row)?;
    }
    let (_, digest) = writer
        .into_inner()
        .map_err(|error| error.into_error())?
        .finish();
    fence.poll()?;
    Ok(ManifestArtifact::from_sha256(
        kind.as_str(),
        path,
        digest.sha256,
        digest.bytes,
    ))
}

pub(super) fn normalize_stable_id(value: &str) -> String {
    rnaa_storage::util::normalize_feature_id(value).into_owned()
}
