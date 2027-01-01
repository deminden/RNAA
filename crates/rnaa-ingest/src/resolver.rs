mod effect;
mod report;
mod selection;
use selection::*;
mod earlier;
mod overrides;
mod retry;
mod rows;
mod runinfo;
mod selectors;
mod sra;
mod together;

use earlier::Earlier;
pub use earlier::Reuse;
pub use effect::{excluded_run, excluding_run, without_effect};
pub(crate) use overrides::layout_is_set;
use overrides::{
    OverrideRow, apply_overrides, load_override_tables, require_table, table_columns, unused_tables,
};
pub use overrides::{check_metadata_table, merge_metadata};
use rows::parse_row_map;
pub(crate) use rows::remote_file_kind;
use selectors::{
    FieldPredicate, InputSelectors, check_selectors, filter_runs_by_selectors, missing_fields,
    parse_filter_predicates, split_inputs, warn,
};
use together::Answers;

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fs;
use std::path::Path;
use std::str::FromStr;

use crate::local::LocalRun;
use anyhow::{Context, Result, anyhow, bail};
use csv::ReaderBuilder;
use reqwest::blocking::Client;
use reqwest::header::{ACCEPT, CONTENT_TYPE, USER_AGENT};
use rnaa_storage::Database;
use rnaa_storage::Fence;
use rnaa_storage::config::{MetadataMergeStrategy, ProjectConfig};
use rnaa_storage::error::{Condition, FailureClass};
use rnaa_storage::generations::OutputGroup;
use rnaa_storage::manifest::{ManifestArtifact, StageManifest};
use rnaa_storage::model::{
    InputRecord, InputType, LibraryLayout, MetadataOverrideRecord, RemoteFile, RemoteFileKind,
    ResolvedProject, RunRecord, UnresolvedInput,
};
use rnaa_storage::paths::ProjectPaths;
use rnaa_storage::samplesheet::{
    load_or_init_column_map,
    publication::{ConflictPolicy, PreparedPublication, Publication, recover_view},
    write_samplesheet_schema,
};
use rnaa_storage::util::{normalize_url, now_rfc3339, sanitize_basename, write_json_pretty_fenced};
use serde_json::{Map, Value, json};

const ENA_FILE_REPORT_URL: &str = "https://www.ebi.ac.uk/ena/portal/api/filereport";
const ENA_SEARCH_URL: &str = "https://www.ebi.ac.uk/ena/portal/api/search";
const ENA_FIELDS_URL: &str =
    "https://www.ebi.ac.uk/ena/portal/api/returnFields?result=read_run&format=json";

/// The archives of NCBI for the runs that ENA has none of.
struct Archives<'a> {
    client: &'a Client,
    resources: rnaa_storage::resources::ExecutionResources,
    answers: Answers<Option<RemoteFile>>,
    earlier: &'a Earlier<Option<RemoteFile>>,
    fence: &'a Fence<'a>,
}

impl Archives<'_> {
    fn ask(&self, run: &str) -> Result<Option<RemoteFile>> {
        sra::lookup(self.client, &self.resources, run, sra::ENDPOINT, self.fence)
    }
}

impl sra::Lookup for Archives<'_> {
    fn ask_ahead(&self, runs: &[&str]) -> Result<()> {
        let mut runs = runs.to_vec();
        runs.retain(|run| self.earlier.get(run, InputType::Run).is_none());
        self.answers.ask(
            "archives",
            &runs,
            together::NCBI_REQUESTS,
            self.fence,
            |run| self.ask(run),
        )
    }

    fn find(&self, run: &str) -> Result<Option<RemoteFile>> {
        if let Some(known) = self.earlier.get(run, InputType::Run) {
            return Ok(known);
        }
        let found = self.answers.take(run).unwrap_or_else(|| self.ask(run))?;
        // An archive that is missing today may come tomorrow.
        if found.is_some() {
            self.earlier.put(run, &found);
        }
        Ok(found)
    }
}

#[derive(Debug, Clone)]
pub struct EnaResolver {
    client: Client,
    fields: Vec<String>,
    metadata_conflicts: ConflictPolicy,
    /// Which answers that an earlier command of the project got are good enough.
    reuse: Reuse,
}

/// Runs that another project resolved.
pub fn read_known(path: &Path) -> Result<Vec<RunRecord>> {
    let text = fs::read(path).with_context(|| format!("cannot read {}", path.display()))?;
    serde_json::from_slice(&text).with_context(|| format!("invalid runs in {}", path.display()))
}

impl EnaResolver {
    pub fn new(mut fields: Vec<String>) -> Result<Self> {
        for name in ["sra_ftp", "sra_md5", "sra_bytes"] {
            if !fields.iter().any(|field| field == name) {
                fields.push(name.into());
            }
        }
        Ok(Self {
            client: crate::metadata_http_client()?,
            fields,
            metadata_conflicts: ConflictPolicy::Fail,
            reuse: Reuse::Nothing,
        })
    }

    pub fn with_metadata_conflicts(mut self, policy: ConflictPolicy) -> Self {
        self.metadata_conflicts = policy;
        self
    }

    pub fn with_earlier_answers(mut self, reuse: Reuse) -> Self {
        self.reuse = reuse;
        self
    }

    pub fn resolve_project(
        &self,
        db: &Database,
        paths: &ProjectPaths,
        config: &ProjectConfig,
    ) -> Result<ResolvedProject> {
        let mut lease = rnaa_storage::jobs::lifecycle::wait_for_project(
            db,
            rnaa_storage::jobs::JobStage::Resolve,
        )?;
        let owned = lease.database();
        let fence = owned.job_fence();
        let extended = self.with_filter_fields(&owned, &fence, || self.fetch_field_names());
        let result = extended.and_then(|resolver| {
            let reuse = self.reuse;
            let earlier = Earlier::read(paths, "ena", resolver.fields.join(","), reuse);
            let earlier_archives = Earlier::read(paths, "archive", "sra".into(), reuse);
            let answers = resolver.ask_ahead(&owned, &earlier, &fence)?;
            let archives = Archives {
                client: &self.client,
                resources: rnaa_storage::resources::ExecutionResources::open(
                    &config.resources,
                    rnaa_storage::resources::ReservationOwner::new(
                        fs::canonicalize(&paths.root)?,
                        "resolve.sra-source",
                        lease.attempt_id(),
                        None,
                    ),
                )?,
                answers: Answers::default(),
                earlier: &earlier_archives,
                fence: &fence,
            };
            let resolved = resolver.resolve_project_owned(
                &owned,
                paths,
                config,
                &fence,
                |input| {
                    if input.input_type == InputType::Local {
                        let run = LocalRun::load(paths, &input.input_id)?;
                        return Ok(vec![run.record(db.project_id())]);
                    }
                    if let Some(known) = earlier.get(&input.input_id, input.input_type) {
                        return Ok(known);
                    }
                    let runs = answers
                        .take(&input.input_id)
                        .unwrap_or_else(|| resolver.ask(input, &fence))?;
                    // Files that are missing today may come tomorrow.
                    if runs.iter().all(|run| !run.remote_files.is_empty()) {
                        earlier.put(&input.input_id, &runs);
                    }
                    Ok(runs)
                },
                archives,
            );
            // Also after an error, which may concern a single accession or a table.
            earlier.save();
            earlier_archives.save();
            resolved
        });
        lease.finish_result(result, |_| rnaa_storage::jobs::JobOutcome::Succeeded)
    }

    /// Resolve accessions of runs to what another project already knows about them.
    pub fn adopt_runs(
        &self,
        db: &Database,
        paths: &ProjectPaths,
        config: &ProjectConfig,
        known: &[RunRecord],
    ) -> Result<ResolvedProject> {
        let known: HashMap<_, _> = known
            .iter()
            .map(|run| (run.run_accession.as_str(), run))
            .collect();
        let mut lease = rnaa_storage::jobs::lifecycle::wait_for_project(
            db,
            rnaa_storage::jobs::JobStage::Resolve,
        )?;
        let owned = lease.database();
        let result = self.resolve_project_owned(
            &owned,
            paths,
            config,
            &owned.job_fence(),
            |input| {
                let run = known
                    .get(input.input_id.as_str())
                    .with_context(|| format!("nothing is known about {}", input.input_id))?;
                Ok(vec![RunRecord {
                    project_id: db.project_id().into(),
                    state: rnaa_storage::RunState::Resolved,
                    last_error: None,
                    ..(*run).clone()
                }])
            },
            |_: &str| Ok(None),
        );
        lease.finish_result(result, |_| rnaa_storage::jobs::JobOutcome::Succeeded)
    }

    fn ask(&self, input: &InputRecord, fence: &Fence<'_>) -> Result<Vec<RunRecord>> {
        retry::resolve(
            input,
            || self.fetch_input(&input.input_id),
            || runinfo::fetch(&self.client, &input.input_id),
            fence,
        )
    }

    /// Ask ENA for all accessions of the project before they are looked at in order.
    fn ask_ahead(
        &self,
        db: &Database,
        earlier: &Earlier<Vec<RunRecord>>,
        fence: &Fence<'_>,
    ) -> Result<Answers<Vec<RunRecord>>> {
        let answers = Answers::default();
        let inputs = db.list_inputs()?;
        let selectors = split_inputs(&inputs);
        let filters = [
            &selectors.include_filters_raw,
            &selectors.exclude_filters_raw,
        ];
        let mut remote: Vec<_> = selectors
            .query_inputs
            .iter()
            .filter(|input| input.input_type != InputType::Local)
            .collect();
        let all = remote.len();
        remote.retain(|input| earlier.get(&input.input_id, input.input_type).is_none());
        if all > 0 {
            match all - remote.len() {
                0 => eprintln!("Looking up accessions in the European Nucleotide Archive"),
                known => eprintln!(
                    "note: what the archive said about {known} of {all} accession(s) is known from an earlier command; `rnaa resolve --force` asks again"
                ),
            }
        }
        // A mistake in the filters is reported before anything is asked for.
        if remote.len() < 2
            || filters
                .iter()
                .any(|raw| parse_filter_predicates(raw).is_err())
        {
            return Ok(answers);
        }
        let runs: Vec<_> = remote
            .iter()
            .filter(|input| input.input_type == InputType::Run)
            .map(|input| input.input_id.as_str())
            .collect();
        if runs.len() > 1 {
            let fetch = |list: &str| self.fetch_many(list);
            for (id, run) in together::many_runs(&runs, db.project_id(), fence, fetch)? {
                answers.put(&id, vec![run]);
            }
        }
        let missing: HashMap<_, _> = remote
            .iter()
            .filter(|input| !answers.has(&input.input_id))
            .map(|input| (input.input_id.as_str(), **input))
            .collect();
        let ids: Vec<_> = missing.keys().copied().collect();
        answers.ask("resolve", &ids, together::ENA_REQUESTS, fence, |id| {
            self.ask(missing[id], fence)
        })?;
        Ok(answers)
    }

    fn fetch_many(&self, runs: &str) -> Result<String> {
        // The address would be too long for so many runs.
        let mut form = reqwest::Url::parse(ENA_SEARCH_URL)?;
        form.query_pairs_mut()
            .append_pair("result", "read_run")
            .append_pair("format", "json")
            .append_pair("limit", "0")
            .append_pair("includeAccessionType", "run")
            .append_pair("includeAccessions", runs)
            .append_pair("fields", &self.fields.join(","));
        self.client
            .post(ENA_SEARCH_URL)
            .header(USER_AGENT, concat!("RNAA/", env!("CARGO_PKG_VERSION")))
            .header(ACCEPT, "application/json")
            .header(CONTENT_TYPE, "application/x-www-form-urlencoded")
            .body(form.query().unwrap_or_default().to_owned())
            .send()
            .and_then(reqwest::blocking::Response::error_for_status)
            .context("ENA search request failed")?
            .text()
            .context("failed to read ENA response body")
    }

    /// The archive of a run whose FASTQ files could not be downloaded.
    pub(crate) fn find_archive(
        config: &ProjectConfig,
        paths: &ProjectPaths,
        attempt_id: &str,
        run: &str,
        fence: &Fence<'_>,
    ) -> Result<Option<RemoteFile>> {
        let resources = rnaa_storage::resources::ExecutionResources::open(
            &config.resources,
            rnaa_storage::resources::ReservationOwner::new(
                fs::canonicalize(&paths.root)?,
                "download.sra-source",
                attempt_id,
                Some(run),
            ),
        )?;
        sra::lookup(
            &crate::metadata_http_client()?,
            &resources,
            run,
            sra::ENDPOINT,
            fence,
        )
    }

    fn resolve_project_owned(
        &self,
        db: &Database,
        paths: &ProjectPaths,
        config: &ProjectConfig,
        fence: &Fence<'_>,
        resolve_input: impl Fn(&InputRecord) -> Result<Vec<RunRecord>>,
        archives: impl sra::Lookup,
    ) -> Result<ResolvedProject> {
        let measurement = rnaa_runtime::metrics::Measurement::start();
        let started_at = now_rfc3339();
        fence.poll()?;
        let expected_head = db.active_cohort()?.map(|cohort| cohort.cohort_id);
        let selector_contract = db.selector_contract()?;
        selector_contract.verify_config(config)?;
        let inputs = db.list_inputs()?;
        if inputs.is_empty() {
            return Err(Condition::InvalidInput.with_message(
                "no inputs found; add accessions/samples with `rnaa add --id ... --sample ...` first"
            ));
        }
        let selectors = split_inputs(&inputs);
        if selectors.query_inputs.is_empty() {
            return Err(Condition::InvalidInput.with_message(
                "no resolvable accession inputs found; add at least one run/study/project/sample accession"
            ));
        }
        let include_filters = parse_filter_predicates(&selectors.include_filters_raw)?;
        let exclude_filters = parse_filter_predicates(&selectors.exclude_filters_raw)?;

        let override_records = db.list_metadata_overrides()?;
        override_records.iter().try_for_each(require_table)?;
        let override_inputs = override_records
            .iter()
            .map(|record| {
                ManifestArtifact::snapshot_checked(
                    "METADATA_OVERRIDE",
                    Path::new(&record.stored_path),
                    fence,
                )
            })
            .collect::<Result<Vec<_>>>()?;
        let overrides = load_override_tables(&override_records, fence)?;
        let (mut runs, unresolved, warnings) = resolve_selected_runs(
            &selectors,
            [&include_filters, &exclude_filters],
            (&override_records, &overrides),
            &self.fields,
            resolve_input,
            |accession| has_runs_of(db, accession),
            fence,
        )?;
        // `run` resolves each time. What the last resolution said is not news then.
        let said = if self.reuse == Reuse::All {
            db.resolution_warnings()?
        } else {
            Vec::new()
        };
        for warning in warnings.iter().filter(|warning| !said.contains(warning)) {
            warn(format_args!("{warning}"));
        }
        let local = inputs
            .iter()
            .filter(|input| input.input_type == InputType::Local)
            .filter(|input| runs.iter().any(|run| run.run_accession == input.input_id))
            .map(|input| LocalRun::load(paths, &input.input_id))
            .collect::<Result<Vec<_>>>()?;
        for described in &local {
            described.check_record(&runs)?;
        }
        sra::keep_downloaded(&mut runs, |run| {
            let preference = config.download.prefer;
            let Some(head) = db.generation_head(OutputGroup::Download, run)? else {
                return Ok(None);
            };
            if db.generation_head(OutputGroup::Extract, run)?.is_none() {
                return Ok(None);
            }
            let Some(stored) = db.get_run_for_ingest(run)? else {
                return Ok(None);
            };
            let current = head.request_sha256
                == crate::download::source_request_digest(&stored, preference)?
                && crate::download::sra_selected(&stored, preference);
            Ok(current.then_some(stored))
        })?;
        let mut lookups = sra::extend(&mut runs, config.download.prefer, &archives, fence)?;
        sra::keep_archives(&mut runs, &mut lookups, |run| {
            let downloaded = db.generation_head(OutputGroup::Download, run)?.is_some();
            Ok(db.get_run_for_ingest(run)?.map(|run| (run, downloaded)))
        })?;
        crate::download::keep_replacements(db, &mut runs, config.download.fallback)?;
        crate::layout::keep_changes(db, &mut runs, fence)?;
        let metadata_columns = metadata_columns(&runs);
        let failed_lookups = lookups
            .iter()
            .map(|(run, error)| UnresolvedInput::new(run, error))
            .collect();

        for input in &override_inputs {
            input.require_current(
                fence,
                format_args!(
                    "metadata override changed during resolution: {}",
                    input.path
                ),
            )?;
        }
        let disk = ProjectConfig::load(&paths.config_path)?;
        selector_contract.verify_config(&disk)?;
        fence.check_now()?;
        let column_map = load_or_init_column_map(&paths.column_map_path(), &metadata_columns)?;
        let artifacts = db.list_artifacts()?;
        let metadata = PreparedPublication::prepare(
            db,
            paths,
            &runs,
            &artifacts,
            &column_map,
            self.metadata_conflicts,
            &override_inputs,
        )?;
        fence.check_now()?;
        let cohort = db.atomic(|db| {
            crate::layout::verify_kept(db, &runs, fence)?;
            db.publish_resolved_cohort(&runs, &selector_contract, expected_head.as_deref(), |db| {
                local.iter().try_for_each(|run| run.register(db))?;
                for (run, error) in &lookups {
                    crate::download::record_failed_lookup(db, run, error)?;
                }
                metadata.commit_catalog_preverified(db)
            })
        })?;
        recover_view(db, paths, self.metadata_conflicts, fence)?;
        let parameters = ResolveParameters {
            provider: "ena",
            archive_discovery: "ena-sra-columns; conditional ncbi-sdl-v2 public normalized archive",
            download_preference: config.download.prefer,
            fields: &self.fields,
            merge_strategy: config.resolver.merge_strategy,
            samplesheet_rows: runs.len(),
            cohort_id: &cohort.cohort_id,
            include_samples: selectors.include_samples.iter().collect(),
            exclude_samples: selectors.exclude_samples.iter().collect(),
            include_filters: &selectors.include_filters_raw,
            exclude_filters: &selectors.exclude_filters_raw,
            unresolved: &unresolved,
        };
        record_resolution(db, &inputs, &parameters, &warnings)?;
        write_samplesheet_schema(&paths.samplesheet_schema_path(), fence)?;
        write_resolve_manifest(
            &paths.manifest_path("resolve", db.project_id()),
            db.project_id(),
            started_at,
            parameters,
            metadata.publication(),
            &measurement,
            fence,
        )?;

        Ok(ResolvedProject {
            runs,
            metadata_columns,
            unresolved,
            failed_lookups,
        })
    }
}

#[cfg(test)]
mod tests;
