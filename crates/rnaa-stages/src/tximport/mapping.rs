//! Bind the mapping bytes actually consumed, without a second unverified open.
use anyhow::{Context, Result, bail};
use rnaa_core::{ManifestArtifact, util::normalize_feature_id};
use std::{collections::HashMap, path::Path};
#[cfg(test)]
mod tests;

pub(super) fn read(
    path: &Path,
    expected: Option<&[ManifestArtifact]>,
    check: &impl Fn() -> Result<()>,
) -> Result<HashMap<String, String>> {
    let mut witnesses = expected
        .unwrap_or_default()
        .iter()
        .filter(|input| input.kind == "TX2GENE");
    let supplied = witnesses.next();
    if witnesses.next().is_some() {
        bail!("transcript-to-gene mapping has ambiguous frozen witnesses");
    }
    let captured;
    let source = if let Some(source) = supplied {
        if Path::new(&source.path) != path {
            bail!("transcript-to-gene mapping differs from its frozen witness");
        }
        source
    } else {
        captured = ManifestArtifact::snapshot_checked("TX2GENE", path, check)?;
        &captured
    };
    let input = source
        .reader_checked(check)
        .with_context(|| format!("failed to open transcript-to-gene table {}", path.display()))?;
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(input);
    if reader.headers()?.len() < 2 {
        bail!("transcript-to-gene table must have at least two columns");
    }
    let mut mapping = HashMap::new();
    for row in reader.records() {
        check()?;
        let row = row?;
        let tx = normalize_feature_id(row.get(0).unwrap_or_default());
        let gene = normalize_feature_id(row.get(1).unwrap_or_default());
        if tx.is_empty() || gene.is_empty() {
            bail!("transcript-to-gene table contains an empty identifier");
        }
        if let Some(previous) = mapping.insert(tx.clone(), gene.clone())
            && previous != gene
        {
            bail!("conflicting transcript-to-gene mapping for '{tx}': '{previous}' and '{gene}'");
        }
    }
    reader.into_inner().finish()?;
    if mapping.is_empty() {
        bail!("transcript-to-gene table contains no usable mappings");
    }
    Ok(mapping)
}
