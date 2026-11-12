//! Match correlation annotation IDs with the existing first-normalized-row policy.
use super::super::annotations::InputTable;
use anyhow::{Context, Result, bail};
use std::collections::{BTreeSet, HashMap, hash_map::Entry};

pub(super) fn matching_genes(
    table: &InputTable,
    expected: &str,
    check: &impl Fn() -> Result<()>,
) -> Result<BTreeSet<String>> {
    let mut reader = table.reader(check)?;
    let header = reader.headers()?;
    let column = |name: &str| -> Result<usize> {
        let mut positions = header
            .iter()
            .enumerate()
            .filter(|(_, value)| *value == name);
        let position = positions
            .next()
            .with_context(|| format!("biotype annotation missing {name} column"))?
            .0;
        if positions.next().is_some() {
            bail!("biotype annotation has ambiguous {name} columns");
        }
        Ok(position)
    };
    let gene = column("gene_id")?;
    let biotype = column("gene_biotype")?;
    let mut map = HashMap::new();
    for (index, row) in reader.records().enumerate() {
        if index.is_multiple_of(256) {
            check()?;
        }
        let row = row?;
        let id = rnaa_core::util::normalize_feature_id(row.get(gene).unwrap_or_default());
        if !id.is_empty()
            && let Entry::Vacant(entry) = map.entry(id)
        {
            entry.insert(row.get(biotype).unwrap_or_default() == expected);
        }
    }
    reader.into_inner().into_inner().finish()?;
    check()?;
    Ok(map
        .into_iter()
        .filter_map(|(id, matches)| matches.then_some(id))
        .collect())
}
