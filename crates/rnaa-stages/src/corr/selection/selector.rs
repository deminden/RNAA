use super::plan::{GeneSelectionPlan, Kind, REGEX_BYTES, REGEX_CACHE_BYTES};
use anyhow::{Context, Result};
use regex::{Regex, RegexBuilder};
use std::{collections::BTreeSet, io::Read};

pub(super) enum Selector {
    TopVariance(usize),
    MeanGreater(f64),
    Genes(BTreeSet<String>),
    Pattern(Regex),
    Biotype(String),
    AnnotatedGenes(BTreeSet<String>),
}
impl Selector {
    pub fn load(
        plan: &GeneSelectionPlan,
        spec: &str,
        check: &impl Fn() -> Result<()>,
    ) -> Result<Self> {
        plan.verify_spec(spec, check)?;
        Ok(match plan.kind {
            Kind::TopVariance(k) => Self::TopVariance(k),
            Kind::MeanGreater(bits) => Self::MeanGreater(f64::from_bits(bits)),
            Kind::Biotype => {
                let expected = spec.trim().strip_prefix("biotype:").unwrap().trim();
                if let Some(table) = &plan.annotations {
                    Self::AnnotatedGenes(super::biotype::matching_genes(table, expected, check)?)
                } else {
                    Self::Biotype(expected.to_owned())
                }
            }
            Kind::Genes => {
                let source = plan
                    .genes
                    .as_ref()
                    .context("gene selection plan lacks its gene file")?;
                let mut reader = source.reader_checked(check)?;
                let mut bytes = Vec::new();
                reader.read_to_end(&mut bytes)?;
                reader.finish()?;
                let text = String::from_utf8(bytes)?;
                let mut genes = BTreeSet::new();
                for (index, line) in text.lines().enumerate() {
                    if index.is_multiple_of(1024) {
                        check()?;
                    }
                    let gene = line.trim();
                    if !gene.is_empty() {
                        genes.insert(gene.to_owned());
                    }
                }
                Self::Genes(genes)
            }
            Kind::Pattern => Self::Pattern(
                RegexBuilder::new(spec.trim().strip_prefix("regex:").unwrap().trim())
                    .size_limit(REGEX_BYTES)
                    .dfa_size_limit(REGEX_CACHE_BYTES)
                    .build()
                    .with_context(|| format!("invalid regex geneset: '{spec}'"))?,
            ),
        })
    }
}
