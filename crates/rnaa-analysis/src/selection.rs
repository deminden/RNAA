//! One selection/ranking policy shared by text and native matrix scanners.
use anyhow::{Context, Result, bail};
use regex::Regex;
use std::borrow::Cow;
use std::cmp::Ordering;
use std::collections::{BTreeSet, BinaryHeap};

/// Select expression rows while retaining only the caller's row identifiers or handles.
pub struct Collector<Row> {
    selector: Selector,
    seen: BTreeSet<String>,
    selected: Vec<Row>,
    ranked: BinaryHeap<RankedRow<Row>>,
    rows: usize,
}
impl<Row> Collector<Row> {
    pub fn new(selector: Selector) -> Self {
        Self {
            selector,
            seen: BTreeSet::new(),
            selected: Vec::new(),
            ranked: BinaryHeap::new(),
            rows: 0,
        }
    }
    pub fn offer(&mut self, gene: &str, values: &[f64], row: Row) -> Result<()> {
        self.offer_with_biotype(gene, values, row, None)
    }
    pub fn offer_with_biotype(
        &mut self,
        gene: &str,
        values: &[f64],
        row: Row,
        biotype: Option<&str>,
    ) -> Result<()> {
        if gene.trim().is_empty() || !self.seen.insert(gene.to_owned()) {
            bail!("matrix contains duplicate or empty gene IDs");
        }
        if values.is_empty() || values.iter().any(|v| !v.is_finite()) {
            bail!("matrix values must be finite and match the sample dimensions");
        }
        match &self.selector {
            Selector::TopVariance(limit) => {
                let mean = values.iter().copied().sum::<f64>() / values.len() as f64;
                let variance = values
                    .iter()
                    .map(|value| {
                        let d = *value - mean;
                        d * d
                    })
                    .sum::<f64>()
                    / values.len() as f64;
                let candidate = RankedRow {
                    variance,
                    index: self.rows,
                    row,
                };
                if self.ranked.len() < *limit {
                    self.ranked.push(candidate);
                } else if self.ranked.peek().is_some_and(|worst| candidate < *worst) {
                    self.ranked.pop();
                    self.ranked.push(candidate);
                }
            }
            Selector::MeanGreater(threshold) => {
                if values.iter().copied().sum::<f64>() / values.len() as f64 > *threshold {
                    self.selected.push(row);
                }
            }
            Selector::Genes(genes) if genes.contains(gene) => self.selected.push(row),
            Selector::AnnotatedGenes(genes)
                if genes.contains(normalize_feature_id(gene).as_ref()) =>
            {
                self.selected.push(row)
            }
            Selector::Biotype(expected) => {
                let actual =
                    biotype.context("biotype selection requires embedded row annotations")?;
                if actual == expected {
                    self.selected.push(row);
                }
            }
            Selector::Pattern(pattern) if pattern.is_match(gene) => self.selected.push(row),
            _ => {}
        }
        self.rows += 1;
        Ok(())
    }
    /// Consume the ID set and decoded selector before output allocation/writing.
    pub fn finish(mut self, spec: &str) -> Result<Option<Vec<Row>>> {
        if self.rows == 0 {
            bail!("matrix must have nonempty rows/columns and one value row per gene ID");
        }
        if self.rows < 2 {
            if matches!(
                self.selector,
                Selector::Biotype(_) | Selector::AnnotatedGenes(_)
            ) && self.selected.is_empty()
            {
                bail!("geneset '{spec}' selected no genes");
            }
            return Ok(None);
        }
        if matches!(self.selector, Selector::TopVariance(_)) {
            self.selected = self
                .ranked
                .into_sorted_vec()
                .into_iter()
                .map(|row| row.row)
                .collect();
        }
        if self.selected.len() < 2 {
            bail!(
                "geneset '{spec}' selected fewer than 2 genes ({})",
                self.selected.len()
            );
        }
        if self.selected.len() == self.rows {
            Ok(None)
        } else {
            Ok(Some(self.selected))
        }
    }
}

pub enum Selector {
    TopVariance(usize),
    MeanGreater(f64),
    Genes(BTreeSet<String>),
    Pattern(Regex),
    Biotype(String),
    AnnotatedGenes(BTreeSet<String>),
}

struct RankedRow<Row> {
    variance: f64,
    index: usize,
    row: Row,
}
impl<Row> PartialEq for RankedRow<Row> {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl<Row> Eq for RankedRow<Row> {}
impl<Row> PartialOrd for RankedRow<Row> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl<Row> Ord for RankedRow<Row> {
    fn cmp(&self, other: &Self) -> Ordering {
        other
            .variance
            .total_cmp(&self.variance)
            .then_with(|| self.index.cmp(&other.index))
    }
}

/// Normalize provider FASTA identifiers while preserving meaningful suffixes
/// such as GENCODE's _PAR_Y. Only numeric version components are removed.
pub fn normalize_feature_id(raw: &str) -> Cow<'_, str> {
    let id = raw.trim().split('|').next().unwrap_or_default();
    let base = id.strip_suffix("_PAR_Y");
    match base.unwrap_or(id).rsplit_once('.') {
        Some((prefix, version))
            if !version.is_empty() && version.bytes().all(|b| b.is_ascii_digit()) =>
        {
            if base.is_some() {
                Cow::Owned(format!("{prefix}_PAR_Y"))
            } else {
                Cow::Borrowed(prefix)
            }
        }
        _ => Cow::Borrowed(id),
    }
}
