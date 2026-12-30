//! Cohort QC recorded by the producer of the selected DE result.
use super::{SAMPLE_TABLE_LIMIT, decimal, tables::cell};
use anyhow::{Context, Result};
use rnaa_analysis::deseq2::warnings::FitWarning;
use rnaa_stages::deseq2::cohort_qc::{CohortQc, SexMarkerSample, SimilarityReport};
use serde::Deserialize;
use std::{fmt::Write as _, fs, path::Path};

#[derive(Deserialize)]
struct ProvenanceFile {
    parameters: Provenance,
}

#[derive(Deserialize)]
pub(super) struct Provenance {
    pub(super) request: Option<super::project::ReportRequest>,
    de_engine: String,
    de_engine_version: Option<String>,
    design: Option<String>,
    reduced_design: Option<String>,
    reference: Option<Reference>,
    dispersion_fit: Option<DispersionFit>,
    #[serde(default)]
    fit_warnings: Vec<FitWarning>,
    isoforms_failed: Option<String>,
    lfc_shrinkage: Option<String>,
    size_factors_kind: Option<String>,
    cohort_qc: CohortQc,
}

#[derive(Deserialize)]
struct Reference {
    id: Option<String>,
    release: Option<String>,
}

#[derive(Deserialize)]
struct DispersionFit {
    selected: Option<String>,
}

pub(super) fn read_provenance(export: &Path) -> Result<Option<Provenance>> {
    if !export.join("de").is_dir() {
        return Ok(None);
    }
    let path = export.join("provenance/de/deseq2_manifest.json");
    let file = fs::File::open(&path).with_context(|| format!("open {}", path.display()))?;
    let file: ProvenanceFile = serde_json::from_reader(file)
        .with_context(|| format!("read DE provenance from {}", path.display()))?;
    Ok(Some(file.parameters))
}

fn write_provenance(out: &mut String, parameters: &Provenance) -> Result<()> {
    writeln!(out, "\n## DE analysis settings\n")?;
    if let Some(design) = &parameters.design {
        writeln!(out, "Design `{design}`.")?;
    }
    if let Some(reduced) = &parameters.reduced_design {
        writeln!(
            out,
            "Likelihood-ratio test against reduced design `{reduced}`."
        )?;
    }
    if let Some(reference) = &parameters.reference
        && let Some((id, release)) = reference.id.as_ref().zip(reference.release.as_ref())
    {
        writeln!(out, "Reference `{id}`, release `{release}`.")?;
    }
    if let Some(fit) = parameters
        .dispersion_fit
        .as_ref()
        .and_then(|fit| fit.selected.as_ref())
    {
        writeln!(out, "Dispersion fit `{fit}`.")?;
    }
    if let Some(method) = &parameters.lfc_shrinkage {
        writeln!(out, "Fold-change estimates use `{method}` shrinkage.")?;
    }
    if let Some(version) = &parameters.de_engine_version {
        writeln!(out, "DE engine `{} {version}`.", parameters.de_engine)?;
    }
    if let Some(reason) = &parameters.isoforms_failed {
        writeln!(
            out,
            "\n**Isoforms are missing**, only genes were tested: {reason}"
        )?;
    }
    for warning in &parameters.fit_warnings {
        writeln!(out, "\n**Check these statistics:** {}.", warning.message)?;
        if !warning.genes.is_empty() {
            let shown = warning.genes.len().min(20);
            let more = if warning.genes.len() > shown {
                "; the DE manifest lists more"
            } else {
                ""
            };
            writeln!(out, "\nGenes: {}{more}.", warning.genes[..shown].join(", "))?;
        }
    }
    if parameters.size_factors_kind.as_deref() == Some("centered_summary_with_length_offsets") {
        writeln!(
            out,
            "The size factors shown above are RNAA's centred sample summaries. The fitted model uses gene-by-sample length offsets."
        )?;
    }
    Ok(())
}

pub(super) fn write(out: &mut String, provenance: Option<&Provenance>) -> Result<()> {
    let Some(parameters) = provenance else {
        return Ok(());
    };
    write_provenance(out, parameters)?;
    let qc = &parameters.cohort_qc;
    if let Some(samples) = qc
        .sex_markers
        .as_ref()
        .and_then(|markers| markers.samples.as_deref())
    {
        write_sex_markers(out, samples)?;
    }
    for label in &qc.confounded_with_study {
        writeln!(
            out,
            "\n**Review cohort design:** `{label}` is confounded with study accession."
        )?;
    }
    if let Some(similarity) = &qc.similarity {
        write_recorded(out, similarity)?;
    }
    Ok(())
}

fn write_recorded(out: &mut String, similarity: &SimilarityReport) -> Result<()> {
    writeln!(out, "\n## Sample PCA and similarity\n")?;
    writeln!(
        out,
        "Variance-stabilised matrix, {} most variable of {} genes. PCA centres each gene. Pearson similarity correlates sample profiles across the same genes.",
        similarity.selected_genes, similarity.finite_genes,
    )?;
    let shares: Vec<_> = similarity
        .variance_explained
        .iter()
        .enumerate()
        .map(|(i, share)| format!("PC{} {:.1}%", i + 1, 100.0 * share))
        .collect();
    writeln!(out, "Variance explained: {}.", shares.join(", "))?;
    if let Some(cutoff) = similarity.peer_cutoff {
        writeln!(
            out,
            "\nLow-similarity review threshold {cutoff:.3} (cohort median minus the larger of 0.05 or three scaled median absolute deviations)."
        )?;
    }
    if !similarity.low_similarity_samples.is_empty() {
        writeln!(
            out,
            "\n**Review samples with low peer correlation:** {}.",
            similarity.low_similarity_samples.join(", ")
        )?;
    }
    if similarity.samples.len() <= SAMPLE_TABLE_LIMIT {
        writeln!(
            out,
            "\n| Sample | PC1 | PC2 | Median peer r |\n| --- | ---: | ---: | ---: |"
        )?;
        for sample in &similarity.samples {
            let score = |index| decimal(sample.pc_scores.get(index).copied());
            writeln!(
                out,
                "| {} | {} | {} | {} |",
                cell(&sample.sample_id),
                score(0),
                score(1),
                decimal(sample.median_peer_r),
            )?;
        }
    }
    if !similarity.metadata_associations.is_empty() {
        writeln!(
            out,
            "\n| Component | Metadata | Measure | Value |\n| --- | --- | --- | ---: |"
        )?;
        for association in &similarity.metadata_associations {
            writeln!(
                out,
                "| PC{} | {} | {} | {:.3} |",
                association.component,
                cell(&association.metadata),
                cell(&association.measure),
                association.value
            )?;
        }
    }
    Ok(())
}

fn write_sex_markers(out: &mut String, samples: &[SexMarkerSample]) -> Result<()> {
    writeln!(out, "\n## Sex marker expression\n")?;
    writeln!(
        out,
        "The fitted generation recorded marker counts for {} samples with declared sex. Review flags use a minimum of 10 rounded counts and 1 count per million per detected marker.",
        samples.len(),
    )?;
    for sample in samples {
        if let Some((id, flag)) = sample.sample_id.as_ref().zip(sample.flag.as_ref()) {
            writeln!(out, "\n- `{id}` — {}.", flag.replace('_', " "))?;
        }
    }
    Ok(())
}
