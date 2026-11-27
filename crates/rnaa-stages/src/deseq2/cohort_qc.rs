//! Diagnostic checks on the fitted sample cohort and its transformed values.
use crate::sample_plan::SamplePlan;
use anyhow::Result;
use rnaa_analysis::cohort_qc::{
    ProfileSummary, Profiles, metadata_association, peer_outlier_cutoff, study_confounded,
};
use rnaa_storage::{ContrastSpec, Fence, metadata::FrozenMetadata};
use serde::{Deserialize, Serialize};
use std::collections::BTreeSet;

#[derive(Serialize, Deserialize)]
pub struct CohortQc {
    #[serde(default = "schema_version")]
    pub schema_version: u32,
    pub similarity: Option<SimilarityReport>,
    #[serde(default)]
    pub confounded_with_study: Vec<String>,
    pub sex_markers: Option<SexMarkerQc>,
}

const fn schema_version() -> u32 {
    1
}

#[derive(Serialize, Deserialize)]
pub struct SimilarityReport {
    pub finite_genes: usize,
    pub selected_genes: usize,
    pub variance_explained: Vec<f64>,
    pub peer_cutoff: Option<f64>,
    pub low_similarity_samples: Vec<String>,
    pub samples: Vec<SimilaritySample>,
    pub metadata_associations: Vec<MetadataAssociation>,
}

#[derive(Serialize, Deserialize)]
pub struct SimilaritySample {
    pub sample_id: String,
    pub median_peer_r: Option<f64>,
    pub pc_scores: Vec<f64>,
}

#[derive(Serialize, Deserialize)]
pub struct MetadataAssociation {
    pub component: usize,
    pub metadata: String,
    pub measure: String,
    pub value: f64,
}

#[derive(Serialize, Deserialize)]
pub struct SexMarkerQc {
    #[serde(default)]
    pub markers: Vec<String>,
    pub samples: Option<Vec<SexMarkerSample>>,
}

#[derive(Serialize, Deserialize)]
pub struct SexMarkerSample {
    pub sample_id: Option<String>,
    pub declared_sex: Option<String>,
    pub rounded_gene_count_total: Option<u64>,
    #[serde(default)]
    pub marker_counts: Vec<u32>,
    pub flag: Option<String>,
}

pub(super) struct Cohort<'a> {
    pub plan: &'a SamplePlan,
    pub design: &'a FrozenMetadata,
    pub contrasts: &'a [ContrastSpec],
    pub sex_markers: Option<SexMarkerQc>,
}

impl Cohort<'_> {
    pub(super) fn summarize(self, values: &[f64], fence: &Fence<'_>) -> Result<CohortQc> {
        let samples = self.plan.samples.len();
        let mut similarity = None;
        if samples >= 3 {
            let mut profiles = Profiles::new(samples);
            for row in values.chunks_exact(samples) {
                fence.check()?;
                profiles.add(row);
            }
            if let Some(summary) = profiles.summarize() {
                similarity = Some(summarize_profiles(self.plan, self.design, summary, fence)?);
            }
        }
        let mut confounded = Vec::new();
        if study_confounded(studies(self.plan, "condition")) {
            confounded.push("condition".to_owned());
        }
        for contrast in self.contrasts {
            let levels = studies(self.plan, &contrast.factor)
                .filter(|(_, value)| *value == contrast.level_a || *value == contrast.level_b);
            if study_confounded(levels) {
                confounded.push(format!(
                    "{}:{}-{}",
                    contrast.factor, contrast.level_a, contrast.level_b
                ));
            }
        }
        if !confounded.is_empty() {
            tracing::warn!(?confounded, "Cohort QC detected study confounding");
        }
        fence.poll()?;
        Ok(CohortQc {
            schema_version: schema_version(),
            similarity,
            confounded_with_study: confounded,
            sex_markers: self.sex_markers,
        })
    }
}

fn studies<'a>(plan: &'a SamplePlan, factor: &'a str) -> impl Iterator<Item = (&'a str, &'a str)> {
    plan.samples.iter().map(move |sample| {
        let metadata = &sample.metadata;
        let get = |name: &str| metadata.get(name).map_or("", String::as_str);
        (get("study_accession"), get(factor))
    })
}

fn summarize_profiles(
    plan: &SamplePlan,
    design: &FrozenMetadata,
    summary: ProfileSummary,
    fence: &Fence<'_>,
) -> Result<SimilarityReport> {
    let cutoff = peer_outlier_cutoff(&summary.peers);
    let mut flagged = Vec::new();
    let samples = plan
        .samples
        .iter()
        .zip(&summary.peers)
        .enumerate()
        .map(|(i, (sample, peer))| {
            if peer.zip(cutoff).is_some_and(|(peer, cutoff)| peer < cutoff) {
                flagged.push(sample.sample_id.clone());
            }
            SimilaritySample {
                sample_id: sample.sample_id.clone(),
                median_peer_r: *peer,
                pc_scores: summary.scores.row(i).iter().copied().collect(),
            }
        })
        .collect::<Vec<_>>();
    if !flagged.is_empty() {
        tracing::warn!(samples = ?flagged, "Cohort QC detected low peer correlation");
    }
    let mut associations = Vec::new();
    let columns = plan
        .samples
        .iter()
        .flat_map(|sample| sample.metadata.keys());
    for column in columns.collect::<BTreeSet<_>>() {
        fence.poll()?;
        if design.columns.contains_key(column) {
            continue;
        }
        let labels = plan
            .samples
            .iter()
            .map(|sample| sample.metadata.get(column).map_or("", String::as_str))
            .collect::<Vec<_>>();
        for (i, scores) in summary.scores.column_iter().enumerate() {
            if let Some((measure, value)) = metadata_association(scores.as_slice(), &labels)
                && value >= 0.5
            {
                associations.push(MetadataAssociation {
                    component: i + 1,
                    metadata: column.clone(),
                    measure: measure.to_owned(),
                    value,
                });
            }
        }
    }
    Ok(SimilarityReport {
        finite_genes: summary.genes,
        selected_genes: summary.selected_genes,
        variance_explained: summary.variance_explained,
        peer_cutoff: cutoff,
        low_similarity_samples: flagged,
        samples,
        metadata_associations: associations,
    })
}
