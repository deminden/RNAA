//! Scientific setting observations fence count publication.
use anyhow::Result;
use rnaa_storage::{
    Database, Fence, LibraryLayout, ProjectConfig, RunRecord, eligibility::QcPolicy,
    error::Condition, model::ProjectRecord,
};

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum InputPolicy {
    Quantify,
    InspectCounts,
    Preprocess,
}

fn matches(
    expected_run: &RunRecord,
    expected: &ProjectConfig,
    current_run: &RunRecord,
    current: &ProjectConfig,
    policy: InputPolicy,
) -> bool {
    let layout = expected_run.library_layout;
    expected_run.library_layout == current_run.library_layout
        && expected.download.prefer == current.download.prefer
        && expected.quant.strand == current.quant.strand
        && expected.quant.preprocess == current.quant.preprocess
        && (layout != LibraryLayout::Single
            || expected.quant.single_fragment_length == current.quant.single_fragment_length
                && expected.quant.single_fragment_sd == current.quant.single_fragment_sd)
        && (policy != InputPolicy::Quantify
            || layout != LibraryLayout::Paired
            || same_sampling_threads(expected, current))
        && QcPolicy::from_config(expected) == QcPolicy::from_config(current)
}

fn same_sampling_threads(expected: &ProjectConfig, current: &ProjectConfig) -> bool {
    if expected.quant.threads == current.quant.threads
        && expected.quant.worker_budget == current.quant.worker_budget
    {
        return true;
    }
    let available = std::thread::available_parallelism()
        .map(|count| count.get())
        .unwrap_or(1);
    let threads = |config: &ProjectConfig| {
        config
            .quant
            .threads
            .max(1)
            .min(config.quant.scheduler_cpu_budget(available))
    };
    threads(expected) == threads(current)
}

impl InputPolicy {
    pub fn verify_catalog(
        self,
        db: &Database,
        run: &RunRecord,
        config: &ProjectConfig,
    ) -> Result<()> {
        self.verified_catalog(db, run, config).map(drop)
    }

    fn verified_catalog(
        self,
        db: &Database,
        run: &RunRecord,
        config: &ProjectConfig,
    ) -> Result<ProjectRecord> {
        let project = db.project()?;
        let current: ProjectConfig = serde_json::from_str(&project.config_json)?;
        let latest = db.get_run_for_ingest(&run.run_accession)?.ok_or_else(|| {
            Condition::InputChanged.with_message("quantification run disappeared")
        })?;
        if !matches(run, config, &latest, &current, self)
            || crate::download::source_request_digest(run, config.download.prefer)?
                != crate::download::source_request_digest(&latest, current.download.prefer)?
        {
            return Err(Condition::InputChanged.with_message(
                "quantification settings, source selection, layout or QC admission changed; retry with current settings"
            ));
        }
        self.verify_size_limit(config, &current, "")?;
        Ok(project)
    }

    fn verify_size_limit(
        self,
        expected: &ProjectConfig,
        current: &ProjectConfig,
        location: &str,
    ) -> Result<()> {
        if self == Self::Preprocess
            && expected.quant.preprocess_max_input_mb != current.quant.preprocess_max_input_mb
        {
            return Err(Condition::InputChanged.with_message(format_args!(
                "preprocessing size policy changed{location} during the attempt"
            )));
        }
        Ok(())
    }

    pub fn verify_current(
        self,
        db: &Database,
        run: &RunRecord,
        config: &ProjectConfig,
        fence: &Fence<'_>,
    ) -> Result<()> {
        let project = self.verified_catalog(db, run, config)?;
        db.verify_config_file(
            &std::path::Path::new(&project.root_dir).join("rnaa.toml"),
            fence,
            "quantification settings or QC admission changed on disk; retry with current settings",
            |baseline, current| {
                let baseline = baseline.unwrap_or(config);
                if !matches(run, baseline, run, current, self) {
                    return Ok(false);
                }
                self.verify_size_limit(baseline, current, " on disk")?;
                Ok(true)
            },
        )
    }
}

pub fn source_binding_current(
    db: &Database,
    run: &RunRecord,
    config: &ProjectConfig,
) -> Result<bool> {
    match db.generation_head(
        rnaa_storage::generations::OutputGroup::Download,
        &run.run_accession,
    )? {
        Some(head) => Ok(head.request_sha256
            == crate::download::source_request_digest(run, config.download.prefer)?),
        None => Ok(run.remote_files.is_empty()),
    }
}
#[cfg(test)]
mod tests;
