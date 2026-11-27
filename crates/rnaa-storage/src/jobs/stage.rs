//! The job stages a worker lease can be taken for.
use crate::{RunState, catalog_enum::catalog_enum};
use rusqlite::types::{FromSql, FromSqlError, FromSqlResult, ValueRef};

catalog_enum! {
    /// A stage that owns a job lease. The catalog stores [`JobStage::as_str`].
    #[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, serde::Serialize)]
    #[serde(rename_all = "snake_case")]
    pub enum JobStage {
        Download => "download",
        Extract => "extract",
        ExtractSource => "extract_source",
        Preprocess => "preprocess",
        Quant => "quant",
        Retention => "retention",
        Refs => "refs",
        Resolve => "resolve",
        Metadata => "metadata",
        Normalize => "normalize",
        Deseq2 => "deseq2",
        Corr => "corr",
        Export => "export",
        Survey => "survey",
    }
    invalid = "unsupported job stage ", all = ALL
}

impl JobStage {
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
    pub fn running_state(self) -> Option<RunState> {
        self.run_states().map(|(running, _)| running)
    }

    pub(super) const fn run_states(self) -> Option<(RunState, RunState)> {
        use RunState::*;
        match self {
            Self::Download => Some((Downloading, DownloadFailed)),
            Self::Extract => Some((ExtractRunning, ExtractFailed)),
            Self::Preprocess => Some((PreprocessRunning, PreprocessFailed)),
            Self::Quant => Some((QuantRunning, QuantFailed)),
            _ => None,
        }
    }
}

impl FromSql for JobStage {
    fn column_result(value: ValueRef<'_>) -> FromSqlResult<Self> {
        value
            .as_str()?
            .parse()
            .map_err(|error: anyhow::Error| FromSqlError::Other(error.into_boxed_dyn_error()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_round_trip() {
        for stage in JobStage::ALL {
            assert_eq!(stage.as_str().parse::<JobStage>().unwrap(), stage);
            assert_eq!(serde_json::to_value(stage).unwrap(), stage.as_str());
        }
        assert!("quantify".parse::<JobStage>().is_err());
    }
}
