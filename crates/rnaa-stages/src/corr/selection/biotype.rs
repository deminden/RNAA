//! Match correlation annotation IDs with the existing first-normalized-row policy.
use super::super::annotations::InputTable;
use anyhow::{Context, Result, anyhow};
use rnaa_storage::Fence;
use std::collections::{BTreeSet, HashMap, hash_map::Entry};

pub(super) fn matching_genes(
    table: &InputTable,
    expected: &str,
    fence: &Fence<'_>,
) -> Result<BTreeSet<String>> {
    let mut reader = table.reader(fence)?;
    let header = reader.headers()?;
    let column = |name: &str| -> Result<usize> {
        let positions = header
            .iter()
            .enumerate()
            .filter(|(_, value)| *value == name);
        rnaa_runtime::at_most_one(positions, || {
            anyhow!("biotype annotation has ambiguous {name} columns")
        })?
        .map(|(index, _)| index)
        .with_context(|| format!("biotype annotation missing {name} column"))
    };
    let gene = column("gene_id")?;
    let biotype = column("gene_biotype")?;
    let mut map = HashMap::new();
    for row in reader.records() {
        fence.check()?;
        let row = row?;
        let id = rnaa_storage::util::normalize_feature_id(row.get(gene).unwrap_or_default());
        if !id.is_empty()
            && let Entry::Vacant(entry) = map.entry(id.into_owned())
        {
            entry.insert(row.get(biotype).unwrap_or_default() == expected);
        }
    }
    reader.into_inner().into_inner().finish()?;
    fence.poll()?;
    Ok(map
        .into_iter()
        .filter_map(|(id, matches)| matches.then_some(id))
        .collect())
}
