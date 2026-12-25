//! Limit a preset transcriptome to the transcripts of its annotation.
//!
//! GENCODE's transcript FASTA also has transcripts on patches and alternate
//! haplotypes, which its main annotation leaves out. These near-copies compete
//! with the primary gene for the same reads and have no gene to report.
use super::{
    planning::{Limits, Lines, source_text},
    source::MaterializedSource,
};
use anyhow::{Context, Result};
use flate2::{Compression, write::GzEncoder};
use rnaa_storage::{
    ArtifactKind, Fence, ManifestArtifact,
    config::RefsConfig,
    error::Condition,
    resources::{ExecutionResources, ResourceRequest},
    util::{HashingWriter, normalize_feature_id},
};
use std::{
    collections::HashSet,
    fs::File,
    io::{BufWriter, Write},
};

#[derive(Debug, serde::Serialize)]
pub(super) struct AnnotatedTranscripts {
    /// The provider's complete FASTA, before the selection.
    pub source: ManifestArtifact,
    pub source_transcripts: u64,
    pub kept_transcripts: u64,
    pub removed_transcripts: u64,
    pub removed_examples: Vec<String>,
}

/// Write the annotated transcripts, in their original order, beside the
/// downloaded FASTA. `cdna` then refers to that selection.
pub(super) fn keep_annotated(
    cdna: &mut MaterializedSource,
    gtf: &ManifestArtifact,
    config: &RefsConfig,
    admission: &ExecutionResources,
    fence: &Fence<'_>,
) -> Result<AnnotatedTranscripts> {
    let source = cdna.input.clone();
    let path = source.path().with_added_extension("annotated.fa.gz");
    let limits = Limits::try_from(config)?;
    // Transcript names of the largest annotations take well under 128 MiB.
    let _claim = admission.reserve(
        "annotated_transcripts",
        ResourceRequest::on_disk(
            1,
            256 * 1024 * 1024 + 16 * limits.line as u64,
            path.clone(),
            source
                .bytes
                .checked_mul(2)
                .context("reference selection size overflows")?,
        ),
        fence,
    )?;
    let annotated = annotated_ids(gtf, limits, fence)?;
    let output = BufWriter::with_capacity(1024 * 1024, HashingWriter::new(File::create(&path)?));
    let mut output = GzEncoder::new(output, Compression::fast());
    let mut input = source.reader_checked(fence)?;
    let (mut total, mut kept, mut keep) = (0_u64, 0_u64, false);
    let mut examples = Vec::new();
    {
        let mut lines = Lines::from_reader(&mut input, limits, fence)?;
        let mut line = Vec::new();
        while lines.next(&mut line)? {
            if line.first() == Some(&b'>') {
                let text = source_text(&line[1..], Condition::InvalidInput)?;
                let id = normalize_feature_id(text.split_whitespace().next().unwrap_or(""));
                total += 1;
                keep = annotated.contains(id.as_ref());
                if keep {
                    kept += 1;
                } else if examples.len() < 20 {
                    examples.push(id.into_owned());
                }
            }
            if keep {
                output.write_all(&line)?;
            }
        }
    }
    input.finish()?;
    if kept == 0 {
        return Err(Condition::InvalidInput
            .with_message("reference transcriptome and GTF have no matching transcript IDs"));
    }
    let (file, digest) = output
        .finish()?
        .into_inner()
        .map_err(std::io::IntoInnerError::into_error)?
        .finish();
    file.sync_all()?;
    cdna.replace(
        ManifestArtifact::from_digest(ArtifactKind::ReferenceCdna.as_str(), &path, digest),
        path,
    );
    tracing::info!(
        kept,
        removed = total - kept,
        "selected annotated reference transcripts"
    );
    Ok(AnnotatedTranscripts {
        source,
        source_transcripts: total,
        kept_transcripts: kept,
        removed_transcripts: total - kept,
        removed_examples: examples,
    })
}

fn annotated_ids(
    gtf: &ManifestArtifact,
    limits: Limits,
    fence: &Fence<'_>,
) -> Result<HashSet<String>> {
    const KEY: &[u8] = b"transcript_id \"";
    let find = memchr::memmem::Finder::new(KEY);
    let mut input = gtf.reader_checked(fence)?;
    let mut ids = HashSet::new();
    let mut last = Vec::new();
    {
        let mut lines = Lines::from_reader(&mut input, limits, fence)?;
        let mut line = Vec::new();
        while lines.next(&mut line)? {
            let Some(start) = find.find(&line).map(|at| at + KEY.len()) else {
                continue;
            };
            let id = line[start..]
                .split(|byte| *byte == b'"')
                .next()
                .unwrap_or_default();
            // The features of a transcript follow each other.
            if id != last {
                last.clear();
                last.extend_from_slice(id);
                let id = source_text(id, Condition::InvalidInput)?;
                ids.insert(normalize_feature_id(id).into_owned());
            }
        }
    }
    input.finish()?;
    Ok(ids)
}
