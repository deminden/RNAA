//! Current read identity, including exact evidence for intentionally pruned files.
use crate::ingest::inputs::{load_raw_fastq_artifacts, present_read_witness};
use anyhow::Result;
use rnaa_ingest::{download, preprocess::Handoff, quant::InputPolicy};
use rnaa_storage::{
    ArtifactKind, Database, Fence, ManifestArtifact, ProjectConfig, ProjectPaths, RunRecord,
    error::Condition,
    generations::{GenerationHead, OutputGroup},
    resources::{ResourceRequest, ResourceReservation},
};
use std::{path::Path, sync::Arc};
pub(super) fn ordered(mut inputs: Vec<ManifestArtifact>) -> Vec<ManifestArtifact> {
    inputs.sort_by(|a, b| (&a.kind, &a.path).cmp(&(&b.kind, &b.path)));
    inputs
}
fn raw_outputs(mut files: Vec<ManifestArtifact>) -> Vec<ManifestArtifact> {
    files.retain(ManifestArtifact::is_raw_fastq);
    ordered(files)
}
pub(super) enum Source {
    Registered(RegisteredSource),
    Extracted(Box<rnaa_ingest::extract::ExtractionSource>),
}

pub(super) struct RegisteredSource {
    raw: Vec<ManifestArtifact>,
    download: Option<GenerationHead>,
    registered: Vec<ManifestArtifact>,
}

pub(super) enum Verification {
    Binding,
    Current(InputPolicy),
}

/// Files added with `rnaa add` have to keep their content. Other registered
/// files get new counts when they change.
fn differs(run: &RunRecord, added: &ManifestArtifact, current: &ManifestArtifact) -> bool {
    run.study_accession == rnaa_ingest::local::STUDY
        && added.checksum_type == "sha256"
        && added.checksum != current.checksum
}

/// What happened to local files after they were added, if that is why a run has
/// no usable reads.
pub(super) fn local_problem(
    run: &RunRecord,
    registered: &[ManifestArtifact],
    fence: &Fence<'_>,
) -> Option<String> {
    if !run.remote_files.is_empty() {
        return None;
    }
    registered.iter().find_map(|file| {
        let path = Path::new(&file.path);
        let what = if !path.is_file() {
            "is missing"
        } else if ManifestArtifact::snapshot_checked(&file.kind, path, fence)
            .is_ok_and(|current| differs(run, file, &current))
        {
            "changed after it was added"
        } else {
            return None;
        };
        Some(format!(
            "{} {what}; restore it, or add the run again and run `rnaa resolve`",
            file.path
        ))
    })
}

/// Whether a run whose extraction is verified still has to be decoded again,
/// because neither its reads nor their trimmed form exist.
pub(super) fn decoding_needed(
    db: &Database,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    run: &RunRecord,
    source: &Source,
) -> Result<bool> {
    if !source.streamed() || source.handoff(paths, config)?.is_some() {
        return Ok(false);
    }
    if let Some(extraction) = source.extraction()
        && rnaa_ingest::quant::direct::waits(&paths.root, &run.run_accession, Some(extraction))
    {
        return Ok(false);
    }
    // Later stages verify the trimmed reads.
    let trimmed = super::inputs::load_trimmed_fastq_artifacts(db, &run.run_accession)?;
    Ok(!config.quant.preprocess
        || trimmed.is_empty()
        || !trimmed.iter().all(|file| file.path().is_file()))
}

/// Whether a run was mapped as it was trimmed, but the process ended before its counts
/// were written.
pub(super) fn counts_lost(
    db: &Database,
    paths: &ProjectPaths,
    config: &ProjectConfig,
    run: &RunRecord,
) -> Result<bool> {
    let streamed = db
        .selected_generation(OutputGroup::Preprocess, &run.run_accession)?
        .is_some_and(|selected| selected.is_streamed());
    if !streamed {
        return Ok(false);
    }
    match Source::capture(db, run, config, None)? {
        Some(source) => decoding_needed(db, paths, config, run, &source),
        None => Ok(false),
    }
}

impl Source {
    pub fn raw(&self) -> &[ManifestArtifact] {
        match self {
            Self::Registered(source) => &source.raw,
            Self::Extracted(source) => source.outputs(),
        }
    }

    /// The extraction that the reads come from.
    pub fn extraction(&self) -> Option<&str> {
        match self {
            Self::Registered(_) => None,
            Self::Extracted(source) => Some(&source.head().generation_id),
        }
    }

    /// Extracted reads that went to trimming without being stored.
    pub fn streamed(&self) -> bool {
        match self {
            Self::Registered(_) => false,
            Self::Extracted(source) => source.streamed(),
        }
    }

    /// The trimmed reads that such an extraction left for preprocessing.
    pub fn handoff(&self, paths: &ProjectPaths, config: &ProjectConfig) -> Result<Option<Handoff>> {
        match self {
            Self::Registered(_) => Ok(None),
            Self::Extracted(source) => {
                Handoff::find(paths, config, source.head(), source.outputs())
            }
        }
    }

    /// ExtractionSource separately retains its measured zero-CPU witness claim;
    /// account the remaining source descriptor in the caller's control frame.
    pub fn publication_control_bytes(&self, fence: &rnaa_storage::Fence<'_>) -> Result<u64> {
        let (download, registered): (Option<&GenerationHead>, &[ManifestArtifact]) = match self {
            Self::Registered(source) => (source.download.as_ref(), &source.registered),
            Self::Extracted(_) => (None, &[]),
        };
        rnaa_ingest::payload_publication::control_bytes(
            &(self.raw(), download, registered),
            128 * 1024,
            fence,
        )
    }

    pub fn capture(
        db: &Database,
        run: &RunRecord,
        config: &ProjectConfig,
        observed_raw: Option<&[ManifestArtifact]>,
    ) -> Result<Option<Self>> {
        let fence = &db.job_fence();
        let download = db.selected_generation(OutputGroup::Download, &run.run_accession)?;
        if download.is_some() && download::sra_selected(run, config.download.prefer) {
            drop(download);
            // Extraction owns both the archive and the produced read proof.
            return Ok(
                rnaa_ingest::extract::ExtractionSource::capture(db, run, config)?
                    .map(|source| Self::Extracted(Box::new(source))),
            );
        }
        let (download, downloaded) = if let Some(selected) = download {
            if selected.head().request_sha256
                != download::source_request_digest(run, config.download.prefer)?
            {
                return Ok(None);
            }
            let Some(outputs) = selected.verified_output_artifacts(db, fence)? else {
                return Ok(None);
            };
            (
                Some(selected.into_head_and_binding().0),
                Some(raw_outputs(outputs)),
            )
        } else if run.remote_files.is_empty() {
            (None, None)
        } else {
            return Ok(None);
        };
        let registered = ordered(match observed_raw {
            Some(files) => files.to_vec(),
            None => load_raw_fastq_artifacts(db, &run.run_accession)?,
        });
        let inputs = if let Some(inputs) = downloaded {
            if registered.iter().any(|current| {
                !inputs
                    .iter()
                    .any(|source| source.path == current.path && source.kind == current.kind)
            }) {
                return Ok(None);
            }
            inputs
        } else if registered.is_empty() {
            let mut inputs = Vec::new();
            for group in [OutputGroup::Quant, OutputGroup::Preprocess] {
                inputs = raw_outputs(
                    db.generation_inputs(group, &run.run_accession)?
                        .unwrap_or_default(),
                );
                if !inputs.is_empty() {
                    break;
                }
            }
            let retained = db.verified_retained_inputs(&run.run_accession)?;
            if inputs.iter().any(|input| !retained.contains(input)) {
                return Ok(None);
            }
            inputs
        } else {
            // Managed extracted reads cannot become unowned local inputs.
            if db
                .generation_head(OutputGroup::Extract, &run.run_accession)?
                .is_some()
                || registered
                    .iter()
                    .any(|file| !Path::new(&file.path).is_file())
            {
                return Ok(None);
            }
            let mut inputs = Vec::with_capacity(registered.len());
            for item in &registered {
                let current =
                    ManifestArtifact::snapshot_checked(&item.kind, Path::new(&item.path), fence)?;
                if differs(run, item, &current) {
                    return Ok(None);
                }
                inputs.push(current);
            }
            inputs
        };
        let valid = ArtifactKind::raw_fastq_layout(inputs.iter().map(|file| file.kind.as_str()))
            == Some(run.library_layout.of_reads());
        Ok(valid.then_some(Self::Registered(RegisteredSource {
            raw: inputs,
            download,
            registered,
        })))
    }

    /// Recover verified originals in the catalog order used by the request.
    pub(super) fn registered_witnesses(
        &self,
        registered: &[ManifestArtifact],
        fence: &Fence<'_>,
    ) -> Result<Vec<ManifestArtifact>> {
        let mut inputs = Vec::with_capacity(registered.len());
        for file in registered {
            fence.poll()?;
            let witness = present_read_witness(self.raw(), file).ok_or_else(|| {
                Condition::InputChanged.with_message(format_args!(
                    "original FASTQ is unavailable or unverified: {}",
                    file.path
                ))
            })?;
            inputs.push(witness.clone());
        }
        Ok(inputs)
    }

    pub fn verification_request(&self) -> ResourceRequest {
        match self {
            Self::Registered(_) => ResourceRequest::compute(1, 0),
            Self::Extracted(source) => source.verification_request(),
        }
    }

    pub fn verify_current(
        &self,
        db: &Database,
        run: &RunRecord,
        config: &ProjectConfig,
        policy: InputPolicy,
        fence: &Fence<'_>,
    ) -> Result<SourceValidation<'_>> {
        self.verify(db, run, config, None, Verification::Current(policy), fence)
    }

    pub fn verify(
        &self,
        db: &Database,
        run: &RunRecord,
        config: &ProjectConfig,
        admission: Option<Arc<ResourceReservation>>,
        verification: Verification,
        fence: &Fence<'_>,
    ) -> Result<SourceValidation<'_>> {
        match self {
            Self::Extracted(source) => {
                let guard = source.verify_current(db, run, config, admission, fence)?;
                if let Verification::Current(policy) = verification {
                    policy.verify_current(&guard.database(db)?, run, config, fence)?;
                }
                Ok(SourceValidation::Extracted(guard))
            }
            Self::Registered(source) => {
                if let Verification::Current(policy) = verification {
                    policy.verify_current(db, run, config, fence)?;
                }
                source.verify_files(db, run, fence)?;
                Ok(SourceValidation::Registered {
                    source,
                    _admission: admission,
                })
            }
        }
    }
}

impl RegisteredSource {
    fn verify_binding(
        &self,
        db: &Database,
        run: &RunRecord,
        payload: Option<&Fence<'_>>,
    ) -> Result<()> {
        let selected = if let (Some(head), Some(fence)) = (&self.download, payload) {
            db.verify_selected_generation_head(head, fence)?
        } else {
            db.generation_head(OutputGroup::Download, &run.run_accession)? == self.download
        };
        if !selected
            || ordered(load_raw_fastq_artifacts(db, &run.run_accession)?) != self.registered
        {
            return Err(Condition::InputChanged
                .with_message("current read source changed during historical selection"));
        }
        Ok(())
    }

    fn verify_files(&self, db: &Database, run: &RunRecord, fence: &Fence<'_>) -> Result<()> {
        self.verify_binding(db, run, Some(fence))?;
        if self.download.is_some() {
            return Ok(());
        }
        let mut retained = None;
        for input in &self.raw {
            if Path::new(&input.path).exists() {
                input.require_current(
                    fence,
                    "current local reads changed during historical selection",
                )?;
            } else if !db.retained_input_matches(&run.run_accession, input, &mut retained)? {
                return Err(Condition::InputChanged
                    .with_message("current local reads disappeared without retention evidence"));
            }
        }
        Ok(())
    }
}

#[must_use = "retain source validation through publication"]
pub(super) enum SourceValidation<'a> {
    Registered {
        source: &'a RegisteredSource,
        _admission: Option<Arc<ResourceReservation>>,
    },
    Extracted(rnaa_ingest::extract::ExtractionValidation<'a>),
}

impl SourceValidation<'_> {
    pub fn verify_catalog(
        &self,
        db: &Database,
        run: &RunRecord,
        config: &ProjectConfig,
        policy: InputPolicy,
    ) -> Result<()> {
        match self {
            Self::Registered { source, .. } => {
                policy.verify_catalog(db, run, config)?;
                source.verify_binding(db, run, None)
            }
            Self::Extracted(guard) => {
                guard.verify_catalog(db, run, config)?;
                policy.verify_catalog(&guard.database(db)?, run, config)
            }
        }
    }
}
