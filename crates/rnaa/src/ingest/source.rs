//! Current read identity, including exact evidence for intentionally pruned files.
use crate::ingest::inputs::load_raw_fastq_artifacts;
use anyhow::{Result, bail};
use rnaa_core::{
    Database, ManifestArtifact, ProjectConfig, RunRecord,
    fingerprint::InputIdentity,
    generations::{GenerationHead, OutputGroup},
    resources::{ResourceRequest, ResourceReservation},
};
use std::path::Path;
pub(super) fn raw(input: &ManifestArtifact) -> bool {
    matches!(
        input.kind.as_str(),
        "FASTQ_SINGLE" | "FASTQ_R1" | "FASTQ_R2"
    )
}
pub(super) fn trimmed(input: &ManifestArtifact) -> bool {
    matches!(
        input.kind.as_str(),
        "FASTQ_TRIMMED_SINGLE" | "FASTQ_TRIMMED_R1" | "FASTQ_TRIMMED_R2"
    )
}
pub(super) fn identities(inputs: &[ManifestArtifact]) -> Vec<InputIdentity> {
    let mut values = inputs.iter().map(InputIdentity::from).collect::<Vec<_>>();
    values.sort();
    values
}
pub(super) fn ordered(mut inputs: Vec<ManifestArtifact>) -> Vec<ManifestArtifact> {
    inputs.sort_by(|a, b| (&a.kind, &a.path).cmp(&(&b.kind, &b.path)));
    inputs
}
fn registry(db: &Database, run: &str) -> Result<Vec<ManifestArtifact>> {
    Ok(ordered(
        load_raw_fastq_artifacts(db, run)?
            .into_iter()
            .map(|file| ManifestArtifact {
                kind: file.artifact_kind.as_str().into(),
                path: file.path.display().to_string(),
                checksum_type: file.checksum_type,
                checksum: file.checksum,
                bytes: file.bytes,
            })
            .collect(),
    ))
}
pub(super) struct Source {
    pub raw: Vec<ManifestArtifact>,
    download: Option<GenerationHead>,
    registered: Vec<ManifestArtifact>,
    extraction: Option<rnaa_stages::extract::ExtractionSource>,
}
impl Source {
    /// ExtractionSource separately retains its measured zero-CPU witness claim;
    /// account the remaining source descriptor in the caller's control frame.
    pub fn publication_control_bytes(&self, check: &impl Fn() -> Result<()>) -> Result<u64> {
        rnaa_core::util::json_size_checked(&(&self.raw, &self.download, &self.registered), check)?
            .checked_mul(32)
            .and_then(|n| n.checked_add(128 * 1024))
            .ok_or_else(|| anyhow::anyhow!("read source publication control overflow"))
    }

    pub fn capture(db: &Database, run: &RunRecord, config: &ProjectConfig) -> Result<Option<Self>> {
        if !rnaa_stages::quant::source_binding_current(db, run, config)? {
            return Ok(None);
        }
        let download = db.generation_head(OutputGroup::Download, &run.run_accession)?;
        let mut registered = Vec::new();
        let mut extraction = None;
        let inputs = if let Some(head) = &download {
            if !db.verify_generation_head(head)? {
                return Ok(None);
            }
            let mut inputs = ordered(
                db.generation_output_artifacts(head)?
                    .into_iter()
                    .filter(raw)
                    .collect(),
            );
            if inputs.is_empty() {
                let Some(observed) =
                    rnaa_stages::extract::ExtractionSource::capture(db, run, config)?
                else {
                    return Ok(None);
                };
                inputs = ordered(observed.outputs().to_vec());
                extraction = Some(observed);
            }
            if extraction.is_none() {
                registered = registry(db, &run.run_accession)?;
            }
            if registered.iter().any(|current| {
                !inputs
                    .iter()
                    .any(|source| source.path == current.path && source.kind == current.kind)
            }) {
                return Ok(None);
            }
            inputs
        } else {
            registered = registry(db, &run.run_accession)?;
            if !registered.is_empty() {
                if db
                    .generation_head(OutputGroup::Extract, &run.run_accession)?
                    .is_some()
                {
                    return Ok(None); // Managed extracted reads cannot become unowned legacy inputs.
                }
                if registered
                    .iter()
                    .any(|file| !Path::new(&file.path).is_file())
                {
                    return Ok(None);
                }
                let mut inputs = Vec::new();
                for item in &registered {
                    inputs.push(ManifestArtifact::snapshot(
                        &item.kind,
                        Path::new(&item.path),
                    )?);
                }
                ordered(inputs)
            } else {
                let mut inputs = ordered(
                    db.generation_inputs(OutputGroup::Quant, &run.run_accession)?
                        .unwrap_or_default()
                        .into_iter()
                        .filter(raw)
                        .collect(),
                );
                if inputs.is_empty() {
                    inputs = ordered(
                        db.generation_inputs(OutputGroup::Preprocess, &run.run_accession)?
                            .unwrap_or_default()
                            .into_iter()
                            .filter(raw)
                            .collect(),
                    );
                }
                let retained = db.verified_retained_inputs(&run.run_accession)?;
                if inputs.iter().any(|input| !retained.contains(input)) {
                    return Ok(None);
                }
                inputs
            }
        };
        let valid = match run.library_layout {
            rnaa_core::LibraryLayout::Single => {
                !inputs.is_empty() && inputs.iter().all(|file| file.kind == "FASTQ_SINGLE")
            }
            rnaa_core::LibraryLayout::Paired => {
                !inputs.is_empty()
                    && inputs
                        .iter()
                        .all(|file| matches!(file.kind.as_str(), "FASTQ_R1" | "FASTQ_R2"))
                    && inputs.iter().filter(|file| file.kind == "FASTQ_R1").count()
                        == inputs.iter().filter(|file| file.kind == "FASTQ_R2").count()
            }
            rnaa_core::LibraryLayout::Unknown => false,
        };
        Ok(valid.then_some(Self {
            raw: inputs,
            download,
            registered,
            extraction,
        }))
    }
    fn verify_catalog(&self, db: &Database, run: &RunRecord, config: &ProjectConfig) -> Result<()> {
        rnaa_stages::quant::verify_quant_catalog(db, run, config)?;
        if db.generation_head(OutputGroup::Download, &run.run_accession)? != self.download
            || self.extraction.is_none() && registry(db, &run.run_accession)? != self.registered
        {
            bail!("current read source changed during historical selection");
        }
        Ok(())
    }
    pub fn verify_current(
        &self,
        db: &Database,
        run: &RunRecord,
        config: &ProjectConfig,
    ) -> Result<SourceValidation<'_>> {
        self.verify_with_admission(db, run, config, None)
    }
    pub fn verification_request(&self) -> ResourceRequest {
        self.extraction.as_ref().map_or(
            ResourceRequest {
                cpu_threads: 1,
                ..Default::default()
            },
            |source| source.verification_request(),
        )
    }
    pub fn verify_current_admitted(
        &self,
        db: &Database,
        run: &RunRecord,
        config: &ProjectConfig,
        admission: impl Into<std::sync::Arc<ResourceReservation>>,
    ) -> Result<SourceValidation<'_>> {
        self.verify_with_admission(db, run, config, Some(admission.into()))
    }
    fn verify_with_admission(
        &self,
        db: &Database,
        run: &RunRecord,
        config: &ProjectConfig,
        admission: Option<std::sync::Arc<ResourceReservation>>,
    ) -> Result<SourceValidation<'_>> {
        let (extraction, admission) = match (&self.extraction, admission) {
            (Some(source), Some(admission)) => (
                Some(source.verify_current_admitted(db, run, config, admission)?),
                None,
            ),
            (Some(source), None) => (Some(source.verify_current(db, run, config)?), None),
            (None, admission) => (None, admission),
        };
        let scoped = if let Some(guard) = &extraction {
            guard.database(db)?
        } else {
            db.clone()
        };
        let db = &scoped;
        rnaa_stages::quant::verify_quant_current(db, run, config)?;
        self.verify_catalog(db, run, config)?;
        if let Some(head) = &self.download {
            if !db.verify_generation_head(head)? {
                bail!("current read producer failed verification");
            }
        } else {
            let retained = db.verified_retained_inputs(&run.run_accession)?;
            for input in &self.raw {
                if Path::new(&input.path).exists() {
                    if !input.matches_file()? {
                        bail!("current local reads changed during historical selection");
                    }
                } else if !retained.contains(input) {
                    bail!("current local reads disappeared without retention evidence");
                }
            }
        }
        Ok(SourceValidation {
            source: self,
            extraction,
            _admission: admission,
        })
    }
}

#[must_use = "retain source validation through publication"]
pub(super) struct SourceValidation<'a> {
    source: &'a Source,
    extraction: Option<rnaa_stages::extract::ExtractionValidation<'a>>,
    _admission: Option<std::sync::Arc<ResourceReservation>>,
}
impl SourceValidation<'_> {
    pub fn verify_catalog(
        &self,
        db: &Database,
        run: &RunRecord,
        config: &ProjectConfig,
    ) -> Result<()> {
        if let Some(guard) = &self.extraction {
            let bounded = guard.database(db)?;
            guard.verify_catalog(&bounded, run, config)?;
            self.source.verify_catalog(&bounded, run, config)
        } else {
            self.source.verify_catalog(db, run, config)
        }
    }
}
