//! Bind the mapping bytes actually consumed, without a second unverified open.
use anyhow::{Context, Result, anyhow};
use rnaa_storage::{
    Fence, ManifestArtifact,
    error::{Condition, tag},
    util::normalize_feature_id,
};
use std::{
    borrow::Cow,
    collections::{HashMap, HashSet, hash_map::Entry},
    path::Path,
};
#[cfg(test)]
mod tests;

pub(super) fn read(
    path: &Path,
    expected: Option<&[ManifestArtifact]>,
    fence: &Fence<'_>,
) -> Result<HashMap<String, String>> {
    let witnesses = expected
        .unwrap_or_default()
        .iter()
        .filter(|input| input.kind == "TX2GENE");
    let supplied = rnaa_runtime::at_most_one(witnesses, || {
        tag(
            anyhow!("transcript-to-gene mapping has ambiguous frozen witnesses"),
            Condition::InvalidInput,
        )
    })?;
    let captured;
    let source = if let Some(source) = supplied {
        if Path::new(&source.path) != path {
            return Err(tag(
                anyhow!("transcript-to-gene mapping differs from its frozen witness"),
                Condition::InputChanged,
            ));
        }
        source
    } else {
        captured = ManifestArtifact::snapshot_checked("TX2GENE", path, fence)?;
        &captured
    };
    let mut mapping = HashMap::new();
    visit(source, fence, |tx, gene| {
        match mapping.entry(tx.into_owned()) {
            Entry::Vacant(slot) => {
                slot.insert(gene.into_owned());
            }
            Entry::Occupied(slot) if slot.get() != gene.as_ref() => {
                return Err(Condition::InvalidInput.with_message(format_args!(
                    "conflicting transcript-to-gene mapping for '{}': '{}' and '{gene}'",
                    slot.key(),
                    slot.get()
                )));
            }
            Entry::Occupied(_) => {}
        }
        Ok(())
    })?;
    Ok(mapping)
}

/// Count normalized genes in the authenticated map before fitting is admitted.
pub fn gene_count(source: &ManifestArtifact, fence: &Fence<'_>) -> Result<u64> {
    let mut genes = HashSet::new();
    visit(source, fence, |_, gene| {
        if !genes.contains(gene.as_ref()) {
            genes.insert(gene.into_owned());
        }
        Ok(())
    })?;
    Ok(genes.len().try_into()?)
}

fn visit(
    source: &ManifestArtifact,
    fence: &Fence<'_>,
    mut accept: impl FnMut(Cow<'_, str>, Cow<'_, str>) -> Result<()>,
) -> Result<()> {
    let path = Path::new(&source.path);
    let input = source
        .reader_checked(fence)
        .with_context(|| format!("failed to open transcript-to-gene table {}", path.display()))?;
    let mut reader = csv::ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(input);
    if reader.headers().map_err(mapping_csv_error)?.len() < 2 {
        return Err(tag(
            anyhow!("transcript-to-gene table must have at least two columns"),
            Condition::InvalidInput,
        ));
    }
    let mut any = false;
    let mut row = csv::StringRecord::new();
    while reader.read_record(&mut row).map_err(mapping_csv_error)? {
        fence.check()?;
        let tx = normalize_feature_id(row.get(0).unwrap_or_default());
        let gene = normalize_feature_id(row.get(1).unwrap_or_default());
        if tx.is_empty() || gene.is_empty() {
            return Err(tag(
                anyhow!("transcript-to-gene table contains an empty identifier"),
                Condition::InvalidInput,
            ));
        }
        accept(tx, gene)?;
        any = true;
    }
    reader.into_inner().finish()?;
    if !any {
        return Err(tag(
            anyhow!("transcript-to-gene table contains no usable mappings"),
            Condition::InvalidInput,
        ));
    }
    Ok(())
}

fn mapping_csv_error(error: csv::Error) -> anyhow::Error {
    if matches!(
        error.kind(),
        csv::ErrorKind::Utf8 { .. } | csv::ErrorKind::UnequalLengths { .. }
    ) {
        tag(error.into(), Condition::InvalidInput)
    } else {
        error.into()
    }
}
