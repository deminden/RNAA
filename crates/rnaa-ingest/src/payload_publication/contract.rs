//! Typed producer contracts never infer scientific roles from filenames.
use super::*;

#[derive(Clone, Copy)]
pub(super) struct Contract {
    pub group: OutputGroup,
}

pub(super) struct Events {
    pub wait: &'static str,
    pub admitted: &'static str,
    pub publication_model: &'static str,
    pub views: &'static str,
    pub view_model: &'static str,
}

impl Contract {
    pub fn new(group: OutputGroup) -> Result<Self> {
        if !matches!(
            group,
            OutputGroup::Refs
                | OutputGroup::Download
                | OutputGroup::Extract
                | OutputGroup::Preprocess
        ) {
            bail!("this producer has no shared payload publication contract");
        }
        Ok(Self { group })
    }
    pub fn stage(self) -> &'static str {
        self.group.as_str()
    }
    pub fn events(self) -> &'static Events {
        if self.group == OutputGroup::Refs {
            &Events {
                wait: "reference publication waiting",
                admitted: "reference publication resources admitted",
                publication_model: "reference-publication-v1",
                views: "reference shared views prepared",
                view_model: "reference-views-v1",
            }
        } else {
            &Events {
                wait: "input publication waiting",
                admitted: "input publication resources admitted",
                publication_model: "input-publication-v1",
                views: "input shared views prepared",
                view_model: "input-views-v1",
            }
        }
    }
    pub fn shares(self, file: &ManifestArtifact) -> bool {
        self.group
            .shared_payload_kinds()
            .iter()
            .any(|role| role.as_str() == file.kind)
    }
    pub fn validate_outputs(self, outputs: &[ManifestArtifact]) -> Result<()> {
        use ArtifactKind::*;
        let count = |kind: ArtifactKind| {
            outputs
                .iter()
                .filter(|file| file.kind == kind.as_str())
                .count()
        };
        let distinct = outputs
            .iter()
            .map(|file| &file.path)
            .collect::<std::collections::BTreeSet<_>>();
        if distinct.len() != outputs.len()
            || count(Manifest) != 1
            || outputs.iter().any(|file| {
                !self.shares(file)
                    && file.kind != Manifest.as_str()
                    && !(self.group == OutputGroup::Preprocess
                        && file.kind == PreprocessReport.as_str())
            })
        {
            bail!("payload publication differs from its registered producer roles");
        }
        match self.group {
            OutputGroup::Refs => {
                if self
                    .group
                    .shared_payload_kinds()
                    .iter()
                    .any(|k| count(*k) != 1)
                {
                    bail!("reference bundle requires all five distinct payload roles");
                }
            }
            OutputGroup::Download | OutputGroup::Extract => {
                let roles = outputs.iter().filter(|file| file.is_raw_fastq());
                let valid = match count(Sra) {
                    0 => ArtifactKind::raw_fastq_layout(roles.map(|file| file.kind.as_str()))
                        .is_some(),
                    1 => roles.count() == 0,
                    _ => false,
                };
                if !valid {
                    bail!("input publication requires a complete read group or one archive");
                }
            }
            OutputGroup::Preprocess => {
                let (one, first, second) = (
                    count(FastqTrimmedSingle),
                    count(FastqTrimmedR1),
                    count(FastqTrimmedR2),
                );
                if count(PreprocessReport) != 1
                    || !matches!((one, first, second), (0, 0, 0) | (1, 0, 0) | (0, 1, 1))
                {
                    bail!(
                        "preprocessing publication requires its report and complete optional trimmed group"
                    );
                }
            }
            _ => unreachable!(),
        }
        Ok(())
    }
}
