//! Human-readable project status and environment diagnostics.
mod json;
pub(crate) mod reads;
use crate::failures::FailedRun;
use crate::ingest::inputs::recover_interrupted_work;
use crate::progress::{ProgressSnapshot, load_progress_snapshot, ratio_pct};
use crate::run_state::is_ingest_failure;
use crate::storage::project_active_storage_bytes;
use crate::{quality, reference};
use anyhow::Result;
use rnaa_runtime::usage::gigabytes;
use rnaa_storage::activity::Activity;
use rnaa_storage::catalog_home::Shown;
use rnaa_storage::state::{ProjectStageState, RunState};
use rnaa_storage::{
    Database, ProjectConfig, ProjectPaths, ProjectRecord, ProjectStageRecord, RunRecord,
    StatusCounts, cohorts::ActiveCohort, eligibility::StoredEligibility, error::Failure,
    generations::GenerationHead, util::dir_size,
};
use std::collections::BTreeMap;

pub(crate) fn cmd_status(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    (json, details): (bool, bool),
    shown: Option<&Shown>,
) -> Result<()> {
    // A copy shows what the command at work wrote, and is not the place to recover it.
    if shown.is_none() {
        recover_interrupted_work(db)?;
    }
    if shown.is_none() && db.verify_cohort_config(config).is_ok() {
        db.with_idle_analysis(|db| {
            if let Ok(runs) = db.list_active_runs_for_progress() {
                quality::reconcile(db, config, &runs)?;
            }
            Ok(())
        })?;
    }
    let mut status = StatusSnapshot::read(paths, db, config)?;
    status.shown = shown.cloned();
    if json {
        return json::print_status(paths, config, &status);
    }
    if !details {
        print_summary(&status);
        return Ok(());
    }
    let empty;
    let progress = match &status.progress {
        Some(progress) => progress,
        None => {
            empty = load_progress_snapshot(db, &[], &status.stages, config)?;
            &empty
        }
    };
    print_reference(&status);
    print_cohort(&status);
    print_stages(config, &status.stages);
    print_project(paths, &status, progress);
    print_progress(&status, progress);
    print_inputs(&status);
    print_layout_changes(&status);
    print_assumed_lengths(&status);
    print_states(&status);
    Ok(())
}

/// What a person needs at a glance; `--details` and `--json` have the rest.
fn print_summary(status: &StatusSnapshot) {
    println!("project\t{}", status.project.root_dir);
    match &status.reference.reason {
        None => println!("reference_ready\tyes"),
        Some(reason) => println!("reference_ready\tno\t{reason}"),
    }
    if let Some(error) = &status.cohort_error {
        println!("cohort_ready\tno\t{error}");
    }
    println!("now\t{}", status.now());
    if let Some(progress) = &status.progress {
        println!("runs_total\t{}", progress.total_runs);
        for (step, done) in [
            ("download", progress.download_done),
            ("quant", progress.quant_done),
        ] {
            println!("progress_{step}\t{done}/{}", progress.total_runs);
        }
        println!("runs_skipped_qc\t{}", status.qc_failed);
        println!("active\t{}", status.active(progress));
        if progress.download_done < progress.total_runs
            && let Some(speed) = progress.download_speed()
        {
            println!("download_speed\t{speed}");
        }
        // Nobody works towards it otherwise.
        if status.now.is_some()
            && let Some(eta) = progress.eta_line()
        {
            println!("eta\t{}", eta.trim_start_matches("ETA\t"));
        }
    }
    for stage in &status.stages {
        let error = match (&stage.last_error, stage.state) {
            // A finished step may have left something out.
            (Some(error), ProjectStageState::Failed | ProjectStageState::Done) => {
                format!("\t{}", error.replace(['\n', '\r', '\t'], " "))
            }
            _ => String::new(),
        };
        println!("{}\t{}{error}", stage.stage, stage.state);
    }
    print!("disk_used\t{}", gigabytes(status.active_storage));
    match status.storage_limit {
        Some(limit) => println!(" of {}", gigabytes(limit)),
        None => println!(),
    }
    for run in crate::runs::unfinished(&status.runs) {
        println!("unfinished\t{run}");
    }
    print_inputs(status);
    print_layout_changes(status);
    print_assumed_lengths(status);
    print_states(status);
    println!("next\t{}", status.next_step());
}

/// Accessions without runs, and the metadata tables in the order of their use.
fn print_inputs(status: &StatusSnapshot) {
    for input in &status.unresolved {
        println!(
            "unresolved\t{}\t{}",
            input.accession,
            input.reason.replace(['\n', '\r', '\t'], " ")
        );
    }
    let last = status.tables.len();
    for (index, table) in status.tables.iter().enumerate() {
        let wins = if last > 1 && index + 1 == last {
            "\twins where tables differ"
        } else {
            ""
        };
        println!("metadata_table\t{}{wins}", table.source_path);
    }
}

struct RunFailure {
    stage: String,
    failure: Failure,
}

struct StatusSnapshot {
    project: ProjectRecord,
    counts: StatusCounts,
    heads: Vec<GenerationHead>,
    reference: reference::Status,
    cohort: Option<ActiveCohort>,
    cohort_error: Option<String>,
    runs: Vec<RunRecord>,
    /// Paired-end runs that were counted without a measured fragment length.
    assumed_lengths: BTreeMap<String, crate::ingest::fragments::Assumed>,
    run_counts: BTreeMap<&'static str, usize>,
    eligibility: BTreeMap<String, StoredEligibility>,
    unresolved: Vec<rnaa_storage::model::UnresolvedInput>,
    tables: Vec<rnaa_storage::model::MetadataOverrideRecord>,
    progress: Option<ProgressSnapshot>,
    qc_failed: usize,
    stages: Vec<ProjectStageRecord>,
    errors: Vec<(String, String, String)>,
    failures: BTreeMap<String, RunFailure>,
    disk_usage: u64,
    active_storage: u64,
    storage_limit: Option<u64>,
    /// What a command does now, from itself. The states are as they were written last.
    now: Option<Activity>,
    /// This is a copy of a catalog that another computer uses.
    shown: Option<Shown>,
}

impl StatusSnapshot {
    /// Runs in work without anyone who works.
    fn is_stale(&self) -> bool {
        self.now.is_none()
            && self.runs.iter().any(|run| {
                matches!(
                    run.state,
                    RunState::Downloading
                        | RunState::ExtractRunning
                        | RunState::PreprocessRunning
                        | RunState::QuantRunning
                )
            })
    }

    fn active(&self, progress: &ProgressSnapshot) -> String {
        if self.is_stale() {
            format!("none; the last state was: {}", progress.active_detail)
        } else {
            progress.active_detail.clone()
        }
    }

    fn now(&self) -> String {
        match &self.now {
            Some(now) => now.to_string(),
            None if let Some(user) = self
                .shown
                .as_ref()
                .and_then(|shown| shown.in_use_by.as_ref()) =>
            {
                format!("in use {user}")
            }
            None if self.is_stale() => {
                "no command has reported for a minute; the states are as they were written last"
                    .into()
            }
            None => "no command is running".into(),
        }
    }

    fn read(paths: &ProjectPaths, db: &Database, config: &ProjectConfig) -> Result<Self> {
        let reference = reference::refresh_status(db, config)?;
        let (runs, cohort_error) = match db
            .verify_cohort_config(config)
            .and_then(|()| db.list_active_runs_for_progress())
        {
            Ok(runs) => (runs, None),
            Err(error) => (Vec::new(), Some(format!("{error:#}"))),
        };
        let stages = db.list_project_stage_states()?;
        let progress = cohort_error
            .is_none()
            .then(|| load_progress_snapshot(db, &runs, &stages, config))
            .transpose()?;
        let eligibility =
            db.eligibilities_for(runs.iter().map(|run| run.run_accession.as_str()))?;
        let mut run_counts = BTreeMap::new();
        for run in &runs {
            *run_counts.entry(run.state.as_str()).or_insert(0) += 1;
        }
        let mut failures = BTreeMap::new();
        for run in runs.iter().filter(|run| is_ingest_failure(run.state)) {
            let failed = FailedRun::read(db, run)?;
            let failure = RunFailure {
                stage: failed.stage,
                failure: failed.failure,
            };
            failures.insert(run.run_accession.clone(), failure);
        }
        Ok(Self {
            now: Activity::read(paths),
            shown: None,
            failures,
            reference,
            cohort_error,
            run_counts,
            stages,
            assumed_lengths: crate::ingest::fragments::all(db)?,
            progress,
            counts: db.status_counts()?,
            project: db.project()?,
            unresolved: db.unresolved_inputs()?,
            tables: db.list_metadata_overrides()?,
            cohort: db.active_cohort()?,
            heads: db.generation_heads()?,
            qc_failed: quality::count_excluded(&runs, config, &eligibility),
            runs,
            eligibility,
            errors: db.last_errors(10)?,
            disk_usage: db.disk_usage_bytes()?.max(dir_size(&paths.raw_dir)),
            active_storage: project_active_storage_bytes(paths),
            storage_limit: config.storage.active_size_limit()?,
        })
    }
}

impl StatusSnapshot {
    /// The command that brings the project on.
    fn next_step(&self) -> &'static str {
        let done = |name: &str| {
            let state = ProjectStageState::Done;
            self.stages
                .iter()
                .any(|stage| stage.stage == name && stage.state == state)
        };
        let quantified = RunState::QuantDone;
        let failed = |run: &RunRecord| is_ingest_failure(run.state);
        if self.counts.inputs == 0 {
            "`rnaa add ACCESSION` or `rnaa add --fastq R1 R2 --run NAME` adds runs"
        } else if self.cohort_error.is_some() || self.runs.is_empty() {
            "`rnaa resolve` looks up the runs"
        } else if self.reference.reason.is_some() {
            "`rnaa refs prepare` builds the reference that rnaa.toml selects"
        } else if self.qc_failed == self.runs.len() {
            "all runs are excluded by the trimming limits; see [quant.qc_gate] in rnaa.toml"
        } else if self
            .runs
            .iter()
            .all(|run| run.state == quantified || failed(run))
            && self.runs.iter().any(failed)
        {
            "last_errors says why runs failed; `rnaa run --until quant` tries them again"
        } else if self.runs.iter().any(|run| run.state != quantified) {
            "`rnaa run --until quant` downloads and counts the remaining runs"
        } else if self
            .stages
            .iter()
            .any(|stage| stage.state == ProjectStageState::Failed)
        {
            "the failed step says what to change; then repeat that command"
        } else if self
            .stages
            .iter()
            .any(|stage| stage.state == ProjectStageState::Done && stage.last_error.is_some())
        {
            "the results of the genes are complete; `rnaa deseq2` tries the isoforms again"
        } else if done("corr") {
            "`rnaa export` writes the result tables, `rnaa report` summarises them"
        } else if done("deseq2") || done("normalize") {
            "`rnaa export` writes the result tables, `rnaa corr` computes co-expression"
        } else {
            "`rnaa export --per-run DIR` writes the counts, `rnaa deseq2` tests differential expression"
        }
    }
}

fn print_reference(status: &StatusSnapshot) {
    for head in &status.heads {
        println!(
            "generation\t{}\t{}\t{}\t{}",
            head.output_group.as_str(),
            head.subject,
            head.generation_id,
            head.payload_path.display()
        );
    }
    let reference = &status.reference;
    println!(
        "reference_ready\t{}",
        if reference.reason.is_none() {
            "yes"
        } else {
            "no"
        }
    );
    if let Some(selected) = &reference.selection {
        println!(
            "selected_reference\t{}\t{}",
            selected.reference_id, selected.generation.generation_id
        );
        println!("reference_index_sha256\t{}", selected.index.checksum);
    }
    if let Some(reason) = &reference.reason {
        println!("reference_reason\t{reason}");
    }
}

fn print_cohort(status: &StatusSnapshot) {
    println!("runs_catalog_total\t{}", status.counts.runs);
    println!(
        "cohort_ready\t{}",
        if status.cohort_error.is_none() {
            "yes"
        } else {
            "no"
        }
    );
    if let Some(cohort) = &status.cohort {
        println!("active_cohort\t{}", cohort.cohort_id);
        for member in &cohort.members {
            println!(
                "cohort_member\t{}\t{}\t{:?}",
                member.run, member.sample.id, member.sample.source
            );
        }
    }
    if let Some(error) = &status.cohort_error {
        println!("cohort_reason\t{error}");
    }
}

fn print_stages(config: &ProjectConfig, stages: &[rnaa_storage::model::ProjectStageRecord]) {
    for stage in stages {
        println!(
            "cohort_stage\t{}\t{}\t{}",
            stage.stage, stage.state, stage.updated_at
        );
        if let Some(error) = &stage.last_error {
            println!(
                "cohort_stage_error\t{}\t{}",
                stage.stage,
                error.replace(['\n', '\r', '\t'], " ")
            );
        }
    }
    println!("run_progress_model\tingest_and_quant_only");
    println!(
        "quant_match_cache_mb_per_run\t{}",
        config.quant.match_cache_mb
    );
}

fn print_project(paths: &ProjectPaths, status: &StatusSnapshot, progress: &ProgressSnapshot) {
    let project = &status.project;
    println!("project_id\t{}", project.project_id);
    println!("root\t{}", project.root_dir);
    println!("inputs\t{}", status.counts.inputs);
    println!("runs_total\t{}", progress.total_runs);
    println!("metadata_overrides\t{}", status.counts.overrides);
    println!("samplesheet\t{}", paths.samplesheet_path().display());
    println!("disk_usage_bytes\t{}", status.disk_usage);
    println!("active_storage_bytes\t{}", status.active_storage);
    if let Some(limit) = status.storage_limit {
        println!("storage_limit_bytes\t{}", limit);
        println!(
            "storage_limit_utilization_pct\t{:.1}",
            if limit == 0 {
                0.0
            } else {
                (status.active_storage as f64 / limit as f64) * 100.0
            }
        );
    } else {
        println!("storage_limit_bytes\tunlimited");
    }
}

fn print_progress(status: &StatusSnapshot, progress: &ProgressSnapshot) {
    let print_count = |stage, done, total| {
        println!(
            "progress_{stage}\t{done}/{total} ({:.1}%)",
            ratio_pct(done, total)
        );
    };
    print_count("download", progress.download_done, progress.total_runs);
    if progress.preprocess_enabled {
        print_count("preprocess", progress.preprocess_done, progress.total_runs);
    } else {
        println!("progress_preprocess\toff");
    }
    println!("preprocess_qc_records\t{}", status.counts.preprocess_qc);
    println!("preprocess_qc_failed\t{}", status.qc_failed);
    println!("runs_skipped_qc\t{}", status.qc_failed);
    for run in &status.runs {
        if let Some(decision) = status.eligibility.get(&run.run_accession) {
            println!(
                "qc_eligibility\t{}\t{:?}\t{}\t{}",
                run.run_accession,
                decision.descriptor.state,
                decision.fingerprint,
                decision.descriptor.reason.as_deref().unwrap_or("")
            );
        }
    }

    print_count("quant", progress.quant_done, progress.total_runs);
    print_count("deseq2", u64::from(progress.normalize_done), 1);
    print_count("corr", u64::from(progress.corr_stage_done), 1);
    println!("downloaded_bytes\t{}", progress.downloaded_bytes);
    println!(
        "expected_total_download_bytes\t{}",
        progress.expected_total_bytes
    );
    let speed = progress.download_speed();
    println!("download_speed\t{}", speed.as_deref().unwrap_or("unknown"));
    if progress.quant_rate_runs_per_sec > 0.0 {
        let hourly = progress.quant_rate_runs_per_sec * 3600.0;
        println!("quant_rate_runs_per_hour\t{hourly:.2}");
    } else {
        println!("quant_rate_runs_per_hour\tunknown");
    }
    for (kind, eta) in ["download", "processing", "total"]
        .into_iter()
        .zip(progress.eta_display())
    {
        println!("eta_{kind}\t{eta}");
    }
    println!("limiting_stage\t{}", progress.limiting_stage);
    println!("now\t{}", status.now());
    println!("active\t{}", status.active(progress));
}

/// Runs that are not used with their declared layout.
fn print_layout_changes(status: &StatusSnapshot) {
    for run in &status.runs {
        if let Some(change) = run.layout_change() {
            println!(
                "layout_changed\t{}\t{}\t{}\t{}",
                run.run_accession, run.library_layout, change.evidence, change.rule
            );
        }
    }
}

fn print_assumed_lengths(status: &StatusSnapshot) {
    let names: Vec<_> = status.assumed_lengths.keys().map(String::as_str).collect();
    if !names.is_empty() {
        println!(
            "fragment_length_assumed\t{}\t{}\tno pair shows it: {}",
            names.len(),
            rnaa_storage::util::some_of(&names),
            crate::ingest::fragments::CAUSES
        );
    }
}

fn print_states(status: &StatusSnapshot) {
    if status.run_counts.is_empty() {
        println!("states\t0");
    } else {
        println!("state_counts");
        for (state, count) in &status.run_counts {
            println!("{}\t{}", state, count);
        }
    }

    if !status.errors.is_empty() {
        println!("last_errors");
        for (run, state, error) in &status.errors {
            println!("{run}\t{state}\t{error}");
        }
    }
}
