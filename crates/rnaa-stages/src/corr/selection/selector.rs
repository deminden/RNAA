use super::plan::GeneSelectionPlan;
use anyhow::{Context, Result, bail};
use rnaa_analysis::selection::Selector;
use rnaa_storage::{Fence, model::GeneSet};
use std::{collections::BTreeSet, io::Read};

pub(super) fn load(plan: &GeneSelectionPlan, fence: &Fence<'_>) -> Result<Selector> {
    Ok(match plan.spec.value() {
        GeneSet::All => bail!("gene selection requires a specific selector"),
        GeneSet::TopVariance(k) => Selector::TopVariance(*k),
        GeneSet::MeanGreater(minimum) => Selector::MeanGreater(*minimum),
        GeneSet::Biotype(expected) => {
            if let Some(table) = &plan.annotations {
                Selector::AnnotatedGenes(super::super::annotations::matching_genes(
                    table, expected, fence,
                )?)
            } else {
                Selector::Biotype(expected.clone())
            }
        }
        GeneSet::Genes(_) => {
            let source = plan
                .genes
                .as_ref()
                .context("gene selection plan lacks its gene file")?;
            let mut reader = source.reader_checked(fence)?;
            let mut bytes = Vec::new();
            reader.read_to_end(&mut bytes)?;
            reader.finish()?;
            let text = String::from_utf8(bytes)?;
            let mut genes = BTreeSet::new();
            for line in text.lines() {
                fence.check()?;
                let gene = line.trim();
                if !gene.is_empty() {
                    genes.insert(gene.to_owned());
                }
            }
            Selector::Genes(genes)
        }
        GeneSet::Pattern(pattern) => Selector::Pattern(
            GeneSet::compile_pattern(pattern)
                .with_context(|| format!("invalid regex geneset: '{}'", plan.spec.as_str()))?,
        ),
    })
}
