//! What the runs and the project are doing now.
use super::*;

/// Why a quantified cohort is waiting, when that is known.
pub(super) fn waiting_detail(
    project_stages: &[ProjectStageRecord],
    quantified: bool,
    normalize_done: bool,
) -> Option<String> {
    let failed = project_stages
        .iter()
        .filter(|stage| {
            stage.state == ProjectStageState::Failed
                && matches!(stage.stage.as_str(), "normalize" | "deseq2" | "corr")
        })
        .map(|stage| stage.stage.as_str())
        .collect::<Vec<_>>();
    if !failed.is_empty() {
        Some(format!(
            "waiting with failed cohort analysis: {}",
            failed.join(", ")
        ))
    } else if quantified {
        Some(if normalize_done {
            "quantification complete; waiting for correlation".into()
        } else {
            "quantification complete".into()
        })
    } else {
        None
    }
}

/// Run counts by activity, as shown in the progress line.
pub(super) struct WorkCounts {
    pub(super) total_runs: u64,
    pub(super) left_to_preprocess: f64,
    pub(super) left_to_quantify: f64,
    pub(super) download_active: u64,
    pub(super) preprocess_enabled: bool,
    pub(super) preprocess_running: u64,
    pub(super) preprocess_done: u64,
    pub(super) quant_running: u64,
    pub(super) quant_done: u64,
}

impl WorkCounts {
    pub(super) fn activity(
        &self,
        runs: &[RunRecord],
        project_stages: &[ProjectStageRecord],
        normalize_done: bool,
        corr_stage_done: bool,
    ) -> (&'static str, String) {
        let Self {
            total_runs,
            download_active,
            preprocess_enabled,
            preprocess_running,
            preprocess_done,
            quant_running,
            quant_done,
            ..
        } = *self;
        if quant_running > 0 {
            return (
                "quantification",
                format!("quantifying {quant_running} run(s); {quant_done}/{total_runs} complete"),
            );
        }
        if preprocess_running > 0 {
            let detail = if preprocess_enabled {
                format!(
                    "preprocessing {preprocess_running} run(s); {preprocess_done}/{total_runs} complete"
                )
            } else {
                "preprocessing disabled".into()
            };
            return ("preprocessing", detail);
        }
        let extracting = runs
            .iter()
            .filter(|run| run.state == RunState::ExtractRunning)
            .count();
        if extracting > 0 {
            return (
                "extraction",
                format!("archive extraction for {extracting} run(s)"),
            );
        }
        if download_active > 0 {
            let done = runs
                .iter()
                .filter(|run| is_download_complete_state(run.state))
                .count();
            return (
                "download",
                format!("downloading {download_active} run(s); {done}/{total_runs} completed"),
            );
        }
        if total_runs > 0 {
            let analysis =
                project_stages
                    .iter()
                    .find_map(|stage| match (stage.state, stage.stage.as_str()) {
                        (ProjectStageState::Running, "normalize") => Some("normalization"),
                        (ProjectStageState::Running, "deseq2") => Some("differential expression"),
                        (ProjectStageState::Running, "corr") => Some("correlation"),
                        _ => None,
                    });
            if let Some(stage) = analysis {
                return (
                    stage,
                    format!("running {stage} for a cohort of {total_runs} runs"),
                );
            }
            if corr_stage_done {
                return (
                    "complete",
                    format!("all stages complete for {total_runs} runs"),
                );
            }
            if let Some(detail) =
                waiting_detail(project_stages, quant_done == total_runs, normalize_done)
            {
                return ("waiting", detail);
            }
        }
        let failed = runs
            .iter()
            .filter(|run| is_ingest_failure(run.state))
            .count();
        let detail = if failed > 0 {
            format!("waiting with {failed} failed run(s) needing retry")
        } else if runs.iter().any(|run| run.state == RunState::ExtractPending) {
            "waiting for archive extraction".into()
        } else {
            "waiting for next eligible work item".into()
        };
        ("waiting", detail)
    }
}

pub(super) fn is_project_stage_done(stages: &[ProjectStageRecord], names: &[&str]) -> bool {
    names.iter().any(|target| {
        stages
            .iter()
            .find(|stage| stage.stage == *target)
            .is_some_and(|stage| stage.state == ProjectStageState::Done)
    })
}
