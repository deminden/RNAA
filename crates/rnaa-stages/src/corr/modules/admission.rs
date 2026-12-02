//! Validate parameters, declared payload budgets and effective GMT overlap first.
use super::super::matrix_input::{Matrix, read_flat};
use super::plan::ModuleGseaPlan;
use anyhow::{Result, anyhow};
use rnaa_analysis::modules::Pathway;
use rnaa_storage::Fence;
use rnaa_storage::error::{Condition, tag};
use serde::Serialize;
use std::{
    collections::BTreeSet,
    io::{BufRead, BufReader},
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

pub(super) fn load(
    plan: &ModuleGseaPlan,
    fence: &Fence<'_>,
) -> Result<(Matrix, Vec<Pathway>, Admission)> {
    fence.poll()?;
    let params = &plan.params;
    let shape = plan.shape;
    let [matrix, pathways_input] = &plan.inputs;
    let gmt =
        super::plan::BoundedPathways::new(pathways_input.reader_checked(fence)?, plan.pathways);
    // Parse strictly: duplicate pathway identities or gene entries are ambiguous.
    let mut pathways = Vec::new();
    let mut names = BTreeSet::new();
    let mut gmt = BufReader::new(gmt);
    let mut line = String::new();
    let mut index = 0_usize;
    loop {
        fence.poll()?;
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
            return Err(tag(
                anyhow!("invalid or duplicate GMT pathway on line {index}"),
                Condition::InvalidInput,
            ));
        }
        let mut unique = BTreeSet::new();
        let mut genes = Vec::new();
        for gene in &parts[2..] {
            fence.check()?;
            let gene = gene.trim();
            if gene.is_empty() || !unique.insert(gene) {
                return Err(tag(
                    anyhow!("empty or duplicate GMT gene on line {index}"),
                    Condition::InvalidInput,
                ));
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
        return Err(Condition::InvalidInput.with_message("module GMT has no pathways"));
    }
    gmt.into_inner().into_inner().finish()?;
    let matrix = read_flat(matrix, shape, fence)?;
    let mut eligible = BTreeSet::new();
    let mut excluded_constant_genes = Vec::new();
    for (gene, row) in matrix.genes.iter().zip(matrix.rows()) {
        fence.check()?;
        if row.iter().all(|value| *value == row[0]) {
            excluded_constant_genes.push(gene.clone());
        } else {
            eligible.insert(gene.clone());
        }
    }
    if eligible.len() < params.min_module_size || eligible.len() < 3 {
        return Err(
            Condition::InvalidInput.with_message("too few nonconstant genes for module enrichment")
        );
    }
    let max_size = params.pathway_max_size.unwrap_or(eligible.len() - 1);
    if max_size >= eligible.len() || params.pathway_min_size > max_size {
        return Err(Condition::InvalidInput.with_message(format_args!(
            "fgsea pathway bounds must satisfy min-size <= max-size < the nonconstant gene universe ({})",
            eligible.len()
        )));
    }
    let input_pathways = pathways.len();
    let mut unmatched_gene_entries = 0;
    for pathway in &mut pathways {
        fence.check()?;
        let before = pathway.genes.len();
        pathway.genes.retain(|gene| eligible.contains(gene));
        unmatched_gene_entries += before - pathway.genes.len();
    }
    pathways.retain(|pathway| (params.pathway_min_size..=max_size).contains(&pathway.genes.len()));
    if pathways.is_empty() {
        return Err(Condition::InvalidInput.with_message(
            "no GMT pathways have eligible gene overlap within the requested size bounds",
        ));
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
