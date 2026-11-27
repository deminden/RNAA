//! Serialize borrowed native buffers without materializing another matrix.
use anyhow::{Context, Result};
use csv::ReaderBuilder;
use rnaa_storage::{Fence, ManifestArtifact};
use std::collections::HashMap;

pub(super) type Annotation = HashMap<String, (String, String)>;

pub(super) fn read_annotation(source: &ManifestArtifact, fence: &Fence<'_>) -> Result<Annotation> {
    let mut reader = ReaderBuilder::new()
        .delimiter(b'\t')
        .from_reader(source.reader_checked(fence)?);
    let headers = reader.headers()?;
    let gene = headers
        .iter()
        .position(|header| header == "gene_id")
        .context("gene annotation is missing gene_id")?;
    let symbol = headers.iter().position(|header| header == "gene_name");
    let biotype = headers.iter().position(|header| header == "gene_biotype");
    let mut annotation = Annotation::new();
    for row in reader.records() {
        fence.check()?;
        let row = row?;
        annotation.insert(
            row.get(gene).unwrap_or_default().into(),
            (
                symbol
                    .and_then(|index| row.get(index))
                    .unwrap_or_default()
                    .into(),
                biotype
                    .and_then(|index| row.get(index))
                    .unwrap_or_default()
                    .into(),
            ),
        );
    }
    reader.into_inner().finish()?;
    Ok(annotation)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    #[test]
    fn annotation_retains_selected_fields_optional_columns_and_last_duplicate() -> Result<()> {
        let root = tempfile::tempdir()?;
        let path = root.path().join("annotation.tsv");
        fs::write(
            &path,
            "extra\tgene_id\tgene_name\ngarbage\tg\told\ngarbage\tg\tnew\n",
        )?;
        let fence = &Fence::never();
        let witness = ManifestArtifact::snapshot("ANNOTATION", &path)?;
        assert_eq!(
            read_annotation(&witness, fence)?["g"],
            ("new".into(), "".into())
        );
        fs::write(&path, "other\nvalue\n")?;
        assert!(read_annotation(&witness, fence).is_err());
        assert!(read_annotation(&ManifestArtifact::snapshot("ANNOTATION", &path)?, fence).is_err());
        Ok(())
    }
}
