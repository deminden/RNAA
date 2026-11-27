//! Retain only the normalized ID, first symbol and biotype for each gene.
use super::plan::InputTable;
use anyhow::{Context, Result};
use rnaa_storage::Fence;
use std::collections::{HashMap, hash_map::Entry};

pub(super) type AnnotationMap = HashMap<String, (String, String)>;
pub(super) fn load(input: &InputTable, fence: &Fence<'_>) -> Result<AnnotationMap> {
    let mut reader = input.reader(fence)?;
    let header = reader.headers()?;
    let column = |name| {
        header
            .iter()
            .position(|column| column == name)
            .with_context(|| format!("gene annotation missing {name} column"))
    };
    let id = column("gene_id")?;
    let symbol = column("gene_name")?;
    let biotype = column("gene_biotype")?;
    let mut map = HashMap::new();
    let mut row = csv::StringRecord::new();
    while reader.read_record(&mut row)? {
        fence.check()?;
        let key = rnaa_storage::util::normalize_feature_id(row.get(id).unwrap_or_default());
        if key.is_empty() {
            continue;
        }
        if let Entry::Vacant(entry) = map.entry(key.into_owned()) {
            entry.insert((
                row.get(symbol).unwrap_or_default().to_owned(),
                row.get(biotype).unwrap_or_default().to_owned(),
            ));
        }
    }
    reader.into_inner().into_inner().finish()?;
    Ok(map)
}
