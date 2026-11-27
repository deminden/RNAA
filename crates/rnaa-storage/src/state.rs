use crate::catalog_enum::catalog_enum;
use serde::{Deserialize, Serialize};

catalog_enum! {
    #[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
    pub enum RunState {
        New => "NEW",
        Resolved => "RESOLVED",
        Downloading => "DOWNLOADING",
        Downloaded => "DOWNLOADED",
        Verified => "VERIFIED",
        ExtractPending => "EXTRACT_PENDING",
        ExtractRunning => "EXTRACT_RUNNING",
        ExtractFailed => "EXTRACT_FAILED",
        PreprocessRunning => "PREPROCESS_RUNNING",
        PreprocessDone => "PREPROCESS_DONE",
        PreprocessFailed => "PREPROCESS_FAILED",
        DownloadFailed => "DOWNLOAD_FAILED",
        VerifyFailed => "VERIFY_FAILED",
        QuantRunning => "QUANT_RUNNING",
        QuantDone => "QUANT_DONE",
        QuantFailed => "QUANT_FAILED",
        Cleaned => "CLEANED",
    }
    invalid = "unknown run state: "
}

catalog_enum! {
    #[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
    pub enum ProjectStageState {
        Pending => "PENDING",
        Running => "RUNNING",
        Done => "DONE",
        Failed => "FAILED",
    }
    invalid = "unknown project stage state: "
}
