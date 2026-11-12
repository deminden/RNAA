//! One selection/ranking policy shared by text and native matrix scanners.
use super::{RankedRow, SelectedRow, selector::Selector};
use anyhow::{Context, Result, bail};
use std::collections::{BTreeSet, BinaryHeap};

pub(super) struct Collector {
    selector: Selector,
    seen: BTreeSet<String>,
    selected: Vec<SelectedRow>,
    ranked: BinaryHeap<RankedRow>,
    rows: usize,
}
impl Collector {
    pub(super) fn new(selector: Selector) -> Self {
        Self {
            selector,
            seen: BTreeSet::new(),
            selected: Vec::new(),
            ranked: BinaryHeap::new(),
            rows: 0,
        }
    }
    pub(super) fn count(&self) -> usize {
        self.rows
    }
    pub(super) fn offer(&mut self, gene: &str, values: &[f64], row: SelectedRow) -> Result<()> {
        self.offer_with_biotype(gene, values, row, None)
    }
    pub(super) fn offer_with_biotype(
        &mut self,
        gene: &str,
        values: &[f64],
        row: SelectedRow,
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
                if genes.contains(&rnaa_core::util::normalize_feature_id(gene)) =>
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
    pub(super) fn finish(mut self, spec: &str) -> Result<Option<Vec<SelectedRow>>> {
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
