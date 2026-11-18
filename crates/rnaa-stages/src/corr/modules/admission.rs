//! Validate parameters, declared payload budgets and effective GMT overlap first.
use super::{ModuleGseaParams, plan::ModuleGseaPlan};
use anyhow::{Result, bail};
use rnaa_formats::matrix::MatrixData;
use rsfgsea::prelude::Pathway;
use serde::Serialize;
use std::{
    collections::BTreeSet,
    io::{BufRead, BufReader},
    path::Path,
};

#[derive(Serialize)]
pub(super) struct Admission {
    pub working_bytes: u128,
    pub output_bytes: u128,
    pub eligible_genes: usize,
    pub excluded_constant_genes: Vec<String>,
    pub pathway_min_size: usize,
    pub pathway_max_size: usize,
    pub input_pathways: usize,
    pub filtered_pathways: usize,
    pub unmatched_gene_entries: usize,
}

impl ModuleGseaParams {
    pub fn validate(&self) -> Result<()> {
        if self.top_genes == 0 || self.min_module_size < 2 {
            bail!("module-top must be positive and module-min-size must be at least 2");
        }
        if self.neighbors == 0 {
            bail!("module-neighbors must be positive");
        }
        if self
            .community_resolution
            .is_some_and(|resolution| !(resolution.0.is_finite() && resolution.0 > 0.0))
        {
            bail!("module-communities resolution must be a positive finite number");
        }
        if self.permutations < 100 {
            bail!("fgsea-permutations must be at least 100; values are not silently increased");
        }
        if self.pathway_min_size == 0
            || self
                .pathway_max_size
                .is_some_and(|max| max < self.pathway_min_size)
        {
            bail!("fgsea pathway sizes must be positive with max-size >= min-size");
        }
        Ok(())
    }
}

pub(super) fn load(
    path: &Path,
    plan: &ModuleGseaPlan,
    check: &impl Fn() -> Result<()>,
) -> Result<(MatrixData, Vec<Pathway>, Admission)> {
    plan.verify_path(path)?;
    check()?;
    let params = &plan.params;
    let shape = plan.shape;
    let gmt =
        super::plan::BoundedPathways::new(plan.inputs[1].reader_checked(check)?, plan.pathways);
    // Parse strictly: duplicate pathway identities or gene entries are ambiguous.
    let mut pathways = Vec::new();
    let mut names = BTreeSet::new();
    let mut gmt = BufReader::new(gmt);
    let mut line = String::new();
    let mut index = 0_usize;
    loop {
        check()?;
        line.clear();
        if gmt.read_line(&mut line)? == 0 {
            break;
        }
        index += 1;
        let line = line
            .strip_suffix('\n')
            .map(|s| s.strip_suffix('\r').unwrap_or(s))
            .unwrap_or(&line);
        if line.trim().is_empty() {
            continue;
        }
        let parts = line.split('\t').collect::<Vec<_>>();
        if parts.len() < 3
            || parts[0].trim().is_empty()
            || !names.insert(parts[0].trim().to_string())
        {
            bail!("invalid or duplicate GMT pathway on line {}", index);
        }
        let mut unique = BTreeSet::new();
        let mut genes = Vec::new();
        for (offset, gene) in parts[2..].iter().enumerate() {
            if offset % 1024 == 0 {
                check()?;
            }
            let gene = gene.trim();
            if gene.is_empty() || !unique.insert(gene) {
                bail!("empty or duplicate GMT gene on line {}", index);
            }
            genes.push(gene.to_string());
        }
        pathways.push(Pathway {
            name: parts[0].trim().into(),
            description: (!parts[1].is_empty()).then(|| parts[1].into()),
            genes,
        });
    }
    if pathways.is_empty() {
        bail!("module GMT has no pathways");
    }
    gmt.into_inner().into_inner().finish()?;
    let matrix = super::super::matrix_input::read(&plan.inputs[0], shape, check)?;
    if matrix.row_ids.len() != shape.genes || matrix.col_ids.len() != shape.samples {
        bail!("module input changed after resource preflight");
    }
    let mut eligible = BTreeSet::new();
    let mut excluded_constant_genes = Vec::new();
    for (gene, row) in matrix.row_ids.iter().zip(&matrix.values) {
        check()?;
        if row.iter().all(|value| *value == row[0]) {
            excluded_constant_genes.push(gene.clone());
        } else {
            eligible.insert(gene.clone());
        }
    }
    if eligible.len() < params.min_module_size || eligible.len() < 3 {
        bail!("too few nonconstant genes for module enrichment");
    }
    let max_size = params.pathway_max_size.unwrap_or(eligible.len() - 1);
    if max_size >= eligible.len() || params.pathway_min_size > max_size {
        bail!(
            "fgsea pathway bounds must satisfy min-size <= max-size < the nonconstant gene universe ({})",
            eligible.len()
        );
    }
    let input_pathways = pathways.len();
    let mut unmatched_gene_entries = 0;
    for pathway in &mut pathways {
        check()?;
        let before = pathway.genes.len();
        pathway.genes.retain(|gene| eligible.contains(gene));
        unmatched_gene_entries += before - pathway.genes.len();
    }
    pathways.retain(|pathway| (params.pathway_min_size..=max_size).contains(&pathway.genes.len()));
    if pathways.is_empty() {
        bail!("no GMT pathways have eligible gene overlap within the requested size bounds");
    }
    let report = Admission {
        working_bytes: plan.memory_bytes() as u128,
        output_bytes: plan.output_bytes() as u128,
        eligible_genes: eligible.len(),
        excluded_constant_genes,
        pathway_min_size: params.pathway_min_size,
        pathway_max_size: max_size,
        input_pathways,
        filtered_pathways: input_pathways - pathways.len(),
        unmatched_gene_entries,
    };
    Ok((matrix, pathways, report))
}
