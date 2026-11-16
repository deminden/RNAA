//! Typed producer contracts never infer scientific roles from filenames.
use super::*;

#[derive(Clone, Copy)]
pub(super) struct Contract {
    pub group: OutputGroup,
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
    pub fn run(self, head: &GenerationHead) -> Option<&str> {
        (self.group != OutputGroup::Refs).then_some(head.subject.as_str())
    }
    pub fn wait_message(self) -> &'static str {
        if self.group == OutputGroup::Refs {
            "reference publication waiting"
        } else {
            "input publication waiting"
        }
    }
    pub fn admitted_message(self) -> &'static str {
        if self.group == OutputGroup::Refs {
            "reference publication resources admitted"
        } else {
            "input publication resources admitted"
        }
    }
    pub fn publication_model(self) -> &'static str {
        if self.group == OutputGroup::Refs {
            "reference-publication-v1"
        } else {
            "input-publication-v1"
        }
    }
    pub fn view_message(self) -> &'static str {
        if self.group == OutputGroup::Refs {
            "reference shared views prepared"
        } else {
            "input shared views prepared"
        }
    }
    pub fn view_model(self) -> &'static str {
        if self.group == OutputGroup::Refs {
            "reference-views-v1"
        } else {
            "input-views-v1"
        }
    }
    pub fn shares(self, kind: ArtifactKind) -> bool {
        use ArtifactKind::*;
        matches!(
            (self.group, kind),
            (
                OutputGroup::Refs,
                ReferenceCdna
                    | ReferenceGtf
                    | ReferenceIndex
                    | ReferenceTx2Gene
                    | ReferenceGeneAnnotation
            ) | (OutputGroup::Download, FastqR1 | FastqR2 | FastqSingle | Sra)
                | (OutputGroup::Extract, FastqR1 | FastqR2 | FastqSingle)
                | (
                    OutputGroup::Preprocess,
                    FastqTrimmedR1 | FastqTrimmedR2 | FastqTrimmedSingle
                )
        )
    }
    pub fn validate_outputs(self, outputs: &[(ArtifactKind, PathBuf)]) -> Result<()> {
        use ArtifactKind::*;
        let count = |kind| outputs.iter().filter(|(k, _)| *k == kind).count();
        let distinct = outputs
            .iter()
            .map(|(_, p)| p)
            .collect::<std::collections::BTreeSet<_>>();
        if distinct.len() != outputs.len()
            || count(Manifest) != 1
            || outputs.iter().any(|(k, _)| {
                !self.shares(*k)
                    && *k != Manifest
                    && !(self.group == OutputGroup::Preprocess && *k == PreprocessReport)
            })
        {
            bail!("payload publication differs from its registered producer roles");
        }
        match self.group {
            OutputGroup::Refs => {
                if [
                    ReferenceCdna,
                    ReferenceGtf,
                    ReferenceIndex,
                    ReferenceTx2Gene,
                    ReferenceGeneAnnotation,
                ]
                .iter()
                .any(|k| count(*k) != 1)
                {
                    bail!("reference bundle requires all five distinct payload roles");
                }
            }
            OutputGroup::Download | OutputGroup::Extract => {
                let (one, first, second, archive) = (
                    count(FastqSingle),
                    count(FastqR1),
                    count(FastqR2),
                    count(Sra),
                );
                if !((archive == 1 && one + first + second == 0)
                    || (archive == 0
                        && ((one > 0 && first + second == 0)
                            || (one == 0 && first > 0 && first == second))))
                {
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
