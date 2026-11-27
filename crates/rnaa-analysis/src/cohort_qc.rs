//! Descriptive sample similarity and PC associations.
use nalgebra::DMatrix;
use std::{
    cmp::Ordering,
    collections::{BTreeMap, BTreeSet, BinaryHeap},
};

pub const QC_GENES: usize = 500;

struct RankedGene {
    variance: f64,
    index: usize,
    values: Vec<f64>,
}

impl PartialEq for RankedGene {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for RankedGene {}
impl PartialOrd for RankedGene {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for RankedGene {
    fn cmp(&self, other: &Self) -> Ordering {
        other
            .variance
            .total_cmp(&self.variance)
            .then_with(|| self.index.cmp(&other.index))
    }
}

/// Keep only the most variable complete gene rows in either an in-memory
/// transformed matrix or a streamed export. Ties keep the earlier input row.
pub struct Profiles {
    samples: usize,
    genes: usize,
    selected: BinaryHeap<RankedGene>,
}

pub struct ProfileSummary {
    pub genes: usize,
    pub selected_genes: usize,
    pub peers: Vec<Option<f64>>,
    pub variance_explained: Vec<f64>,
    pub scores: DMatrix<f64>,
}

impl Profiles {
    pub fn new(samples: usize) -> Self {
        Self {
            samples,
            genes: 0,
            selected: BinaryHeap::new(),
        }
    }

    pub fn add(&mut self, row: &[f64]) {
        if row.len() != self.samples || row.iter().any(|value| !value.is_finite()) {
            return;
        }
        self.genes += 1;
        let mean = row.iter().sum::<f64>() / row.len() as f64;
        let variance = row.iter().map(|v| (v - mean).powi(2)).sum::<f64>();
        if !variance.is_finite() || variance <= 0.0 {
            return;
        }
        if self.selected.len() == QC_GENES {
            if self
                .selected
                .peek()
                .is_some_and(|last| variance <= last.variance)
            {
                return;
            }
            self.selected.pop();
        }
        self.selected.push(RankedGene {
            variance,
            index: self.genes,
            values: row.to_vec(),
        });
    }

    pub fn summarize(self) -> Option<ProfileSummary> {
        let selected_genes = self.selected.len();
        if self.samples < 3 || selected_genes < 2 {
            return None;
        }
        let mut rows = self.selected.into_vec();
        rows.sort_by_key(|gene| gene.index);
        let mut matrix = DMatrix::from_fn(self.samples, selected_genes, |sample, gene| {
            rows[gene].values[sample]
        });
        drop(rows);
        let peers = median_peer_correlations(&matrix);
        for mut column in matrix.column_iter_mut() {
            let mean = column.mean();
            column.add_scalar_mut(-mean);
        }
        let svd = matrix.svd(true, false);
        let u = svd.u?;
        let singular = svd.singular_values;
        let total: f64 = singular.iter().map(|value| value * value).sum();
        if !total.is_finite() || total <= 0.0 {
            return None;
        }
        let mut order = (0..singular.len()).collect::<Vec<_>>();
        order.sort_by(|&a, &b| singular[b].total_cmp(&singular[a]));
        order.truncate(3);
        let variance_explained = order.iter().map(|&i| singular[i].powi(2) / total).collect();
        let scores = DMatrix::from_fn(self.samples, order.len(), |sample, component| {
            u[(sample, order[component])] * singular[order[component]]
        });
        Some(ProfileSummary {
            genes: self.genes,
            selected_genes,
            peers,
            variance_explained,
            scores,
        })
    }
}

/// Each study contributes one level, with at least two levels in the cohort.
pub fn study_confounded<'a>(rows: impl IntoIterator<Item = (&'a str, &'a str)>) -> bool {
    let mut studies = BTreeMap::new();
    let mut levels = BTreeSet::new();
    for (study, level) in rows {
        if study.is_empty() || level.is_empty() {
            return false;
        }
        if studies
            .insert(study, level)
            .is_some_and(|previous| previous != level)
        {
            return false;
        }
        levels.insert(level);
    }
    levels.len() > 1
}

/// Evaluate marker evidence only when XIST and at least two Y markers are
/// represented in the reference. The thresholds flag positive expression.
pub fn sex_marker_flag(
    declared: &str,
    xist: u32,
    y_markers: impl IntoIterator<Item = u32>,
    library: u64,
) -> Option<&'static str> {
    let detected = |count: u32| count >= 10 && u64::from(count) * 1_000_000 >= library;
    let mut observed = 0;
    let mut detected_y = 0;
    for count in y_markers {
        observed += 1;
        detected_y += usize::from(detected(count));
    }
    if library == 0 || observed < 2 {
        return None;
    }
    let female = declared.eq_ignore_ascii_case("female") || declared.eq_ignore_ascii_case("f");
    let male = declared.eq_ignore_ascii_case("male") || declared.eq_ignore_ascii_case("m");
    match (detected(xist), detected_y) {
        (true, 2..) if female || male => Some("mixed_marker_expression"),
        (false, 2..) if female => Some("y_marker_expression_with_female_label"),
        (true, 0) if male => Some("xist_expression_with_male_label"),
        _ => None,
    }
}

pub fn median(values: &mut [f64]) -> Option<f64> {
    if values.is_empty() {
        return None;
    }
    values.sort_unstable_by(f64::total_cmp);
    let mid = values.len() / 2;
    Some(if values.len().is_multiple_of(2) {
        values[mid - 1].midpoint(values[mid])
    } else {
        values[mid]
    })
}

/// One row per sample, one column per selected gene. Nonvarying profiles have
/// no Pearson correlations. Each median excludes the sample itself.
pub fn median_peer_correlations(samples: &DMatrix<f64>) -> Vec<Option<f64>> {
    let profiles = samples
        .row_iter()
        .map(|row| unit_centered(row.iter().copied()))
        .collect::<Vec<_>>();
    profiles
        .iter()
        .enumerate()
        .map(|(i, sample)| {
            let sample = sample.as_ref()?;
            let mut peers = profiles
                .iter()
                .enumerate()
                .filter_map(|(j, other)| {
                    if i == j {
                        return None;
                    }
                    Some(dot(sample, other.as_ref()?))
                })
                .collect::<Vec<_>>();
            median(&mut peers)
        })
        .collect()
}

/// Scale before centering to avoid overflow for finite features of large magnitude.
fn unit_centered(values: impl Iterator<Item = f64>) -> Option<Vec<f64>> {
    let mut values = values.collect::<Vec<_>>();
    if values.len() < 2 || values.iter().any(|x| !x.is_finite()) {
        return None;
    }
    let scale = values.iter().copied().map(f64::abs).fold(0.0, f64::max);
    if scale == 0.0 {
        return None;
    }
    for value in &mut values {
        *value /= scale;
    }
    let mean = values.iter().sum::<f64>() / values.len() as f64;
    let mut norm_squared = 0.0;
    for value in &mut values {
        *value -= mean;
        norm_squared += *value * *value;
    }
    if norm_squared == 0.0 {
        return None;
    }
    let norm = norm_squared.sqrt();
    for value in &mut values {
        *value /= norm;
    }
    Some(values)
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| x * y)
        .sum::<f64>()
        .clamp(-1.0, 1.0)
}

/// Low-correlation review threshold for at least five comparable samples.
pub fn peer_outlier_cutoff(peers: &[Option<f64>]) -> Option<f64> {
    let mut values = peers.iter().flatten().copied().collect::<Vec<_>>();
    if values.len() < 5 {
        return None;
    }
    let center = median(&mut values)?;
    for value in &mut values {
        *value = (*value - center).abs();
    }
    let mad = median(&mut values)?;
    Some(center - (3.0 * 1.4826 * mad).max(0.05))
}

/// Pearson R² or categorical η². Categorical levels need two observations
/// each so sample identifiers cannot masquerade as explanatory variables.
pub fn metadata_association(scores: &[f64], labels: &[&str]) -> Option<(&'static str, f64)> {
    if scores.len() != labels.len() || labels.iter().any(|s| s.is_empty()) {
        return None;
    }
    let scores = unit_centered(scores.iter().copied())?;
    if let Ok(numbers) = labels
        .iter()
        .map(|s| s.parse::<f64>())
        .collect::<Result<Vec<_>, _>>()
    {
        let values = unit_centered(numbers.into_iter())?;
        return Some(("R²", dot(&scores, &values).powi(2)));
    }
    let mut groups = BTreeMap::<&str, (usize, f64)>::new();
    for (label, value) in labels.iter().zip(scores) {
        let (n, sum) = groups.entry(label).or_default();
        *n += 1;
        *sum += value;
    }
    if groups.len() < 2 || groups.values().any(|(n, _)| *n < 2) {
        return None;
    }
    let between = groups
        .values()
        .map(|(n, sum)| sum * sum / *n as f64)
        .sum::<f64>();
    Some(("η²", between.clamp(0.0, 1.0)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sex_marker_flags_require_positive_expression_and_panel_coverage() {
        let flag =
            |label, xist, ys: &[u32]| sex_marker_flag(label, xist, ys.iter().copied(), 20_000_000);
        assert_eq!(
            flag("female", 0, &[20, 21]),
            Some("y_marker_expression_with_female_label")
        );
        assert_eq!(
            flag("male", 20, &[0, 19]),
            Some("xist_expression_with_male_label")
        );
        assert_eq!(
            flag("female", 20, &[20, 21]),
            Some("mixed_marker_expression")
        );
        assert_eq!(flag("male", 0, &[0, 0]), None);
        assert_eq!(flag("female", 0, &[200, 19]), None);
        assert_eq!(flag("male", 200, &[0]), None);
        assert_eq!(flag("unknown", 200, &[20, 21]), None);
    }

    #[test]
    fn study_checks_require_two_levels_and_complete_study_labels() {
        assert!(study_confounded([("S1", "A"), ("S2", "B")]));
        assert!(!study_confounded([("S1", "A"), ("S1", "B")]));
        assert!(!study_confounded([("S1", "A"), ("", "B")]));
        assert!(!study_confounded([("S1", "A"), ("S2", "A")]));
    }

    #[test]
    fn inverted_profile_is_flagged_and_constant_profile_is_undefined() {
        let matrix = DMatrix::from_row_slice(
            6,
            3,
            &[
                1.0, 2.0, 3.0, 2.0, 3.0, 4.0, 3.0, 4.0, 5.0, 4.0, 5.0, 6.0, 3.0, 2.0, 1.0, 5.0,
                5.0, 5.0,
            ],
        );
        let peers = median_peer_correlations(&matrix);
        assert!(peers[..4].iter().all(|r| r.is_some_and(|r| r > 0.99)));
        assert!(peers[4].unwrap() < peer_outlier_cutoff(&peers).unwrap());
        assert_eq!(peers[5], None);
    }

    #[test]
    fn metadata_associations_distinguish_replicated_groups_and_identifiers() {
        let scores = [-2.0, -2.0, 2.0, 2.0];
        let (method, value) = metadata_association(&scores, &["A", "A", "B", "B"]).unwrap();
        assert_eq!(method, "η²");
        assert_eq!(value, 1.0);
        assert_eq!(
            metadata_association(&scores, &["S1", "S2", "S3", "S4"]),
            None
        );
    }
}
