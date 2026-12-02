//! Completion predicates for the ingest and quantification stages of a run.
use rnaa_storage::state::RunState;

pub(crate) fn is_ingest_failure(state: RunState) -> bool {
    matches!(
        state,
        RunState::DownloadFailed
            | RunState::ExtractFailed
            | RunState::PreprocessFailed
            | RunState::QuantFailed
    )
}

pub(crate) fn is_preprocess_done_state(state: RunState) -> bool {
    matches!(
        state,
        RunState::PreprocessDone | RunState::QuantRunning | RunState::QuantDone
    )
}

pub(crate) fn is_download_complete_state(state: RunState) -> bool {
    matches!(
        state,
        RunState::ExtractPending
            | RunState::ExtractRunning
            | RunState::ExtractFailed
            | RunState::Verified
            | RunState::PreprocessRunning
            | RunState::PreprocessFailed
            | RunState::QuantFailed
    ) || is_preprocess_done_state(state)
}
