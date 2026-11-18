//! The job stages a worker lease can be taken for.
use crate::RunState;
use anyhow::{Result, bail};
use std::fmt;

/// A stage that owns a job lease. The catalog stores [`JobStage::as_str`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum JobStage {
    Download,
    Extract,
    ExtractSource,
    Preprocess,
    Quant,
    Retention,
    Refs,
    Resolve,
    Metadata,
    Normalize,
    Deseq2,
    Corr,
    Export,
    Survey,
}

impl JobStage {
    pub const ALL: [JobStage; 14] = [
        JobStage::Download,
        JobStage::Extract,
        JobStage::ExtractSource,
        JobStage::Preprocess,
        JobStage::Quant,
        JobStage::Retention,
        JobStage::Refs,
        JobStage::Resolve,
        JobStage::Metadata,
        JobStage::Normalize,
        JobStage::Deseq2,
        JobStage::Corr,
        JobStage::Export,
        JobStage::Survey,
    ];

    pub const fn as_str(self) -> &'static str {
        match self {
            JobStage::Download => "download",
            JobStage::Extract => "extract",
            JobStage::ExtractSource => "extract_source",
            JobStage::Preprocess => "preprocess",
            JobStage::Quant => "quant",
            JobStage::Retention => "retention",
            JobStage::Refs => "refs",
            JobStage::Resolve => "resolve",
            JobStage::Metadata => "metadata",
            JobStage::Normalize => "normalize",
            JobStage::Deseq2 => "deseq2",
            JobStage::Corr => "corr",
            JobStage::Export => "export",
            JobStage::Survey => "survey",
        }
    }

    pub fn parse(stage: &str) -> Result<Self> {
        match Self::ALL.into_iter().find(|known| known.as_str() == stage) {
            Some(known) => Ok(known),
            None => bail!("unsupported job stage {stage}"),
        }
    }

    /// Stages whose subject is the project rather than one run.
    pub const fn project_scoped(self) -> bool {
        matches!(
            self,
            JobStage::Normalize
                | JobStage::Deseq2
                | JobStage::Corr
                | JobStage::Refs
                | JobStage::Resolve
                | JobStage::Metadata
                | JobStage::Export
                | JobStage::Survey
        )
    }

    /// The run state a run holds while this stage works on it, if any.
    pub const fn running_state(self) -> Option<RunState> {
        match self {
            JobStage::Download => Some(RunState::Downloading),
            JobStage::Extract => Some(RunState::ExtractRunning),
            JobStage::Preprocess => Some(RunState::PreprocessRunning),
            JobStage::Quant => Some(RunState::QuantRunning),
            _ => None,
        }
    }
}

impl fmt::Display for JobStage {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.as_str())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_round_trip() {
        for stage in JobStage::ALL {
            assert_eq!(JobStage::parse(stage.as_str()).unwrap(), stage);
        }
        assert!(JobStage::parse("quantify").is_err());
    }
}
