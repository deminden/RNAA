//! `--dry-run`: judge from what the project knows whether a command can succeed.
use crate::analysis::isoforms;
use crate::cli::LastStep;
use crate::design;
use crate::progress::estimate_total_download_bytes;
use crate::reference;
use crate::resources::{lowered_budgets, resolve_scheduler_budget};
use crate::run_state::{is_download_complete_state, is_ingest_failure};
use crate::storage::project_active_storage_bytes;
use anyhow::{Result, bail};
use rnaa_runtime::usage::{available_threads, gigabytes};
use rnaa_storage::{
    Database, Fence, ProjectConfig, ProjectPaths, RunRecord, filesystem, model::ContrastSpec,
    state::RunState,
};

/// Prints one line per point and remembers what would stop the command.
#[derive(Default)]
struct Plan {
    problems: usize,
}

impl Plan {
    fn say(&self, name: &str, text: impl std::fmt::Display) {
        println!("plan\t{name}\tok\t{text}");
    }

    fn warn(&self, name: &str, text: impl std::fmt::Display) {
        println!("plan\t{name}\twarning\t{text}");
    }

    fn stop(&mut self, name: &str, text: impl std::fmt::Display) {
        self.problems += 1;
        println!("plan\t{name}\tproblem\t{text}");
    }

    fn finish(self) -> Result<()> {
        if self.problems > 0 {
            bail!(
                "{} problem(s) would stop this command; nothing was changed",
                self.problems
            );
        }
        eprintln!("note: nothing was changed. The same command without --dry-run does the work");
        Ok(())
    }

    /// The selected runs. Accessions that were added since are looked up by `run` itself.
    fn runs(&mut self, db: &Database) -> Vec<RunRecord> {
        match db.list_active_runs_for_progress() {
            Ok(runs) if !runs.is_empty() => {
                let count = |chosen: fn(RunState) -> bool| {
                    runs.iter().filter(|run| chosen(run.state)).count()
                };
                self.say(
                    "runs",
                    format_args!(
                        "{} selected, {} to download, {} to count, {} failed before and are tried again",
                        runs.len(),
                        count(|state| !is_download_complete_state(state)),
                        count(|state| state != RunState::QuantDone),
                        count(is_ingest_failure)
                    ),
                );
                runs
            }
            Ok(_) => {
                self.stop("runs", crate::ingest::NO_RUNS);
                Vec::new()
            }
            // `run` looks the runs up itself, so this is no reason for it to stop.
            Err(error) => {
                self.warn(
                    "runs",
                    format_args!(
                        "the selection changed ({error:#}). `rnaa run` looks the runs up first; for a complete plan do it now with `rnaa resolve`"
                    ),
                );
                Vec::new()
            }
        }
    }

    fn inputs(&self, db: &Database) -> Result<()> {
        let tables = db.list_metadata_overrides()?;
        if !tables.is_empty() {
            let names: Vec<_> = tables.iter().map(|table| &*table.source_path).collect();
            self.say(
                "metadata",
                format_args!(
                    "{} table(s), of which the last one wins: {}",
                    tables.len(),
                    names.join(", ")
                ),
            );
        }
        for input in db.unresolved_inputs()? {
            self.warn(
                "accession",
                format_args!("{} is left out: {}", input.accession, input.reason),
            );
        }
        Ok(())
    }

    fn design(&mut self, config: &ProjectConfig, checked: Result<()>) {
        let formula = &config.deseq2.design;
        match checked {
            Ok(()) => self.say("design", format_args!("`{formula}` can be fitted")),
            Err(error) => self.stop("design", format_args!("{error:#}")),
        }
    }

    fn contrasts(
        &self,
        metadata: &Option<rnaa_analysis::metadata::FrozenMetadata>,
        contrasts: &[ContrastSpec],
    ) {
        if contrasts.is_empty() {
            self.warn(
                "contrasts",
                format_args!(
                    "none, so nothing is tested and only the model is fitted{}",
                    design::list_levels(metadata)
                ),
            );
        } else {
            self.say("contrasts", contrasts.len());
        }
        for note in design::contrast_notes(metadata, contrasts) {
            self.warn("contrast", note);
        }
    }

    fn machine(
        &mut self,
        paths: &ProjectPaths,
        config: &ProjectConfig,
        runs: &[RunRecord],
    ) -> Result<()> {
        match filesystem::network_warning(&paths.root) {
            Some(warning) => self.warn("filesystem", warning),
            None => self.say(
                "filesystem",
                filesystem::type_name(&paths.root).unwrap_or_else(|| "unknown".into()),
            ),
        }
        let waiting: Vec<_> = runs
            .iter()
            .filter(|run| !is_download_complete_state(run.state))
            .cloned()
            .collect();
        let download = estimate_total_download_bytes(&waiting, config.download.prefer);
        let headroom = config.resources.disk_headroom_mb * 1024 * 1024;
        let free =
            rnaa_storage::resources::available_disk_bytes(&paths.root)?.saturating_sub(headroom);
        let text = format!(
            "{} to download, {} can be used{}",
            gigabytes(download),
            gigabytes(free),
            match config.storage.active_size_limit()? {
                Some(limit) => format!(
                    ", and the project may have {} and has {}",
                    gigabytes(limit),
                    gigabytes(project_active_storage_bytes(paths))
                ),
                None => String::new(),
            }
        );
        if download > free {
            // Finished runs can free their space while others download.
            self.warn("disk", format_args!("{text}. Give files back after counting with `--cleanup all --fastq-retention none --trash-days 0`, and pause downloads with `--storage-limit`"));
        } else {
            self.say("disk", text);
        }
        let limits = config.resources.limits()?;
        let budget = resolve_scheduler_budget(config);
        self.say(
            "resources",
            format_args!(
                "{} CPU thread(s) and up to {} of memory",
                budget.cpu_budget,
                gigabytes(limits.memory_bytes)
            ),
        );
        let available = available_threads();
        for note in lowered_budgets(config, &budget, available) {
            self.warn("resources", note);
        }
        Ok(())
    }
}

pub(crate) fn run(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    until: LastStep,
) -> Result<()> {
    let mut plan = Plan::default();
    let runs = plan.runs(db);
    plan.inputs(db)?;
    if until > LastStep::Download {
        match reference::status(db, config)?.reason {
            None => plan.say("reference", "ready"),
            Some(reason) => plan.warn("reference", format_args!("{reason}; it is prepared first")),
        }
    }
    if until > LastStep::Quant && !runs.is_empty() {
        let contrasts = db.list_contrasts()?;
        let checked = design::check_models(paths, config, until)
            .and_then(|()| design::check_fit(paths, config, &contrasts, None));
        plan.design(config, checked);
        if until > LastStep::Normalize {
            plan.contrasts(&design::variables(paths, config, None), &contrasts);
        }
    }
    plan.machine(paths, config, &runs)?;
    plan.finish()
}

pub(crate) fn deseq2(
    paths: &ProjectPaths,
    db: &Database,
    config: &ProjectConfig,
    contrasts: &[ContrastSpec],
) -> Result<()> {
    let mut plan = Plan::default();
    let runs = plan.runs(db);
    let counted = runs
        .iter()
        .filter(|run| run.state == RunState::QuantDone)
        .count();
    if counted < 2 {
        plan.stop(
            "counts",
            format_args!(
                "{counted} of {} runs are counted; `rnaa run --until quant` counts them",
                runs.len()
            ),
        );
    } else {
        plan.say("counts", format_args!("{counted} of {} runs", runs.len()));
    }
    let counted = design::counted_runs(db).unwrap_or_default();
    if counted.len() >= 2 {
        let checked = design::check_fit(paths, config, contrasts, Some(&counted));
        plan.design(config, checked);
    }
    plan.contrasts(&design::variables(paths, config, Some(&counted)), contrasts);
    let runs: Vec<_> = runs
        .into_iter()
        .filter(|run| run.state == RunState::QuantDone)
        .collect();
    if config.deseq2.isoforms && !contrasts.is_empty() && !runs.is_empty() {
        let lrt = config.deseq2.reduced_design.is_some();
        let paths = paths.with_generation_heads(db)?;
        let undrawn = isoforms::possible(&paths, config, &runs, lrt, &Fence::never())?;
        plan.say(
            "isoforms",
            undrawn.map_or_else(|| "not tested".into(), |undrawn| undrawn.to_string()),
        );
    }
    plan.finish()
}
