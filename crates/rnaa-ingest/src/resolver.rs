mod overrides;
mod retry;
mod rows;
mod runinfo;
mod selectors;
mod sra;
mod together;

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

#[derive(serde::Serialize)]
struct ResolveParameters<'a> {
    provider: &'static str,
    archive_discovery: &'static str,
    download_preference: rnaa_storage::config::DownloadPreference,
    fields: &'a [String],
    merge_strategy: MetadataMergeStrategy,
    samplesheet_rows: usize,
    cohort_id: &'a str,
    include_samples: Vec<&'a String>,
    exclude_samples: Vec<&'a String>,
    include_filters: &'a [String],
    exclude_filters: &'a [String],
    #[serde(skip_serializing_if = "<[_]>::is_empty")]
    unresolved: &'a [UnresolvedInput],
}

/// The archives of NCBI for the runs that ENA has none of.
struct Archives<'a> {
    client: &'a Client,
    resources: rnaa_storage::resources::ExecutionResources,
    answers: Answers<Option<RemoteFile>>,
    fence: &'a Fence<'a>,
}

impl Archives<'_> {
    fn ask(&self, run: &str) -> Result<Option<RemoteFile>> {
        sra::lookup(self.client, &self.resources, run, sra::ENDPOINT, self.fence)
    }
}

impl sra::Lookup for Archives<'_> {
    fn ask_ahead(&self, runs: &[&str]) -> Result<()> {
        self.answers.ask(
            "archives",
            runs,
            together::NCBI_REQUESTS,
            self.fence,
            |run| self.ask(run),
        )
    }

    fn find(&self, run: &str) -> Result<Option<RemoteFile>> {
        self.answers.take(run).unwrap_or_else(|| self.ask(run))
    }
}

#[derive(Debug, Clone)]
pub struct EnaResolver {
    client: Client,
    fields: Vec<String>,
    metadata_conflicts: ConflictPolicy,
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
        })
    }

    pub fn with_metadata_conflicts(mut self, policy: ConflictPolicy) -> Self {
        self.metadata_conflicts = policy;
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
            let answers = resolver.ask_ahead(&owned, &fence)?;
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
                fence: &fence,
            };
            resolver.resolve_project_owned(
                &owned,
                paths,
                config,
                &fence,
                |input| {
                    if input.input_type == InputType::Local {
                        let run = LocalRun::load(paths, &input.input_id)?;
                        return Ok(vec![run.record(db.project_id())]);
                    }
                    answers
                        .take(&input.input_id)
                        .unwrap_or_else(|| resolver.ask(input, &fence))
                },
                archives,
            )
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
                let run = known.iter().find(|run| run.run_accession == input.input_id);
                let run =
                    run.with_context(|| format!("nothing is known about {}", input.input_id))?;
                Ok(vec![RunRecord {
                    project_id: db.project_id().into(),
                    state: rnaa_storage::RunState::Resolved,
                    last_error: None,
                    ..run.clone()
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
    fn ask_ahead(&self, db: &Database, fence: &Fence<'_>) -> Result<Answers<Vec<RunRecord>>> {
        let answers = Answers::default();
        let inputs = db.list_inputs()?;
        let selectors = split_inputs(&inputs);
        let filters = [
            &selectors.include_filters_raw,
            &selectors.exclude_filters_raw,
        ];
        let remote: Vec<_> = selectors
            .query_inputs
            .iter()
            .filter(|input| input.input_type != InputType::Local)
            .collect();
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

    /// Also ask ENA for fields that only the filters name, such as
    /// `library_strategy`. Invalid inputs are left to the resolution itself.
    fn with_filter_fields(
        &self,
        db: &Database,
        fence: &Fence<'_>,
        fetch_names: impl FnMut() -> Result<String>,
    ) -> Result<Self> {
        let mut resolver = self.clone();
        let inputs = db.list_inputs()?;
        let selectors = split_inputs(&inputs);
        let remote = selectors
            .query_inputs
            .iter()
            .any(|input| input.input_type != InputType::Local);
        let raw = [
            &selectors.include_filters_raw[..],
            &selectors.exclude_filters_raw[..],
        ]
        .concat();
        let predicates = parse_filter_predicates(&raw).unwrap_or_default();
        // Projects from before 0.13 do not list them. They tell which assay it is.
        if remote {
            for field in ["library_strategy", "library_selection", "library_source"] {
                if !resolver.fields.iter().any(|known| known == field) {
                    resolver.fields.push(field.into());
                }
            }
        }
        if !remote || predicates.is_empty() {
            return Ok(resolver);
        }
        let mut known = table_columns(&load_override_tables(
            &db.list_metadata_overrides()?,
            fence,
        )?);
        known.extend(resolver.fields.iter().cloned());
        let missing = missing_fields(&predicates, &known);
        if missing.is_empty() {
            return Ok(resolver);
        }
        #[derive(serde::Deserialize)]
        #[serde(rename_all = "camelCase")]
        struct Field {
            column_id: String,
        }
        let mut fetch_names = fetch_names;
        let offered: Vec<Field> = retry::operation(
            "ENA field names",
            || Ok(serde_json::from_str(&fetch_names()?)?),
            fence,
        )
        .context("a filter names a field that is not in resolver.fields, and ENA could not be asked whether it has it")?;
        for Field { column_id } in offered {
            if missing.contains(&column_id) {
                tracing::info!(field = %column_id, "asking ENA for a field that a filter names");
                resolver.fields.push(column_id);
            }
        }
        Ok(resolver)
    }

    fn fetch_field_names(&self) -> Result<String> {
        self.client
            .get(ENA_FIELDS_URL)
            .header(USER_AGENT, concat!("RNAA/", env!("CARGO_PKG_VERSION")))
            .send()
            .and_then(reqwest::blocking::Response::error_for_status)
            .context("ENA field request failed")?
            .text()
            .context("failed to read ENA response body")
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
        let (mut runs, unresolved) = resolve_selected_runs(
            &selectors,
            [&include_filters, &exclude_filters],
            (&override_records, &overrides),
            &self.fields,
            resolve_input,
            |accession| has_runs_of(db, accession),
            fence,
        )?;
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
        let cohort = db.publish_resolved_cohort(
            &runs,
            &selector_contract,
            expected_head.as_deref(),
            |db| {
                local.iter().try_for_each(|run| run.register(db))?;
                for (run, error) in &lookups {
                    crate::download::record_failed_lookup(db, run, error)?;
                }
                metadata.commit_catalog_preverified(db)
            },
        )?;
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
        record_resolution(db, &inputs, &parameters)?;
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

    fn fetch_input(&self, accession: &str) -> Result<String> {
        let mut url = reqwest::Url::parse(ENA_FILE_REPORT_URL)?;
        url.query_pairs_mut()
            .append_pair("accession", accession)
            .append_pair("result", "read_run")
            .append_pair("format", "json")
            .append_pair("fields", &self.fields.join(","));
        self.client
            .get(url)
            .header(USER_AGENT, concat!("RNAA/", env!("CARGO_PKG_VERSION")))
            .header(ACCEPT, "application/json")
            .send()
            .and_then(reqwest::blocking::Response::error_for_status)
            .context("ENA filereport request failed")?
            .text()
            .context("failed to read ENA response body")
    }

    #[cfg(test)]
    fn parse_report_rows(body: &str, project_id: &str) -> Result<Vec<RunRecord>> {
        Self::parse_report_rows_fenced(body, project_id, &Fence::never())
    }

    fn parse_report_rows_fenced(
        body: &str,
        project_id: &str,
        fence: &Fence<'_>,
    ) -> Result<Vec<RunRecord>> {
        fence.poll()?;
        let rows: Vec<Map<String, Value>> =
            serde_json::from_str(body).context("failed to parse ENA JSON response")?;
        let mut parsed = Vec::new();
        for row in rows {
            fence.check()?;
            parsed.push(parse_row_map(project_id, row)?);
        }
        Ok(parsed)
    }
}

fn resolve_selected_runs(
    selectors: &InputSelectors<'_>,
    [include_filters, exclude_filters]: [&[FieldPredicate]; 2],
    (tables, overrides): (&[MetadataOverrideRecord], &[OverrideRow]),
    fields: &[String],
    resolve_input: impl Fn(&InputRecord) -> Result<Vec<RunRecord>>,
    is_member: impl Fn(&str) -> Result<bool>,
    fence: &Fence<'_>,
) -> Result<(Vec<RunRecord>, Vec<UnresolvedInput>)> {
    let mut runs = Vec::new();
    let mut unresolved = Vec::new();
    let mut first_error = None;

    for &input in &selectors.query_inputs {
        fence.poll()?;
        let mut resolved = match resolve_input(input) {
            Ok(resolved) => resolved,
            Err(error) => {
                fence.check_now()?;
                let failure = rnaa_storage::error::Failure::of(&error);
                // An interrupted lookup must not take runs out of the project, or
                // leave out those of a whole study.
                let tolerable = match failure.class {
                    FailureClass::PermanentData => input.input_type != InputType::Local,
                    FailureClass::Temporary => input.input_type == InputType::Run,
                    _ => false,
                };
                if !tolerable {
                    return Err(error);
                }
                if is_member(&input.input_id)? {
                    return Err(error.context(format!(
                        "the project has runs of {0}, but they were not found this time, so nothing was changed; if this stays so, `rnaa remove {0}` goes on without them",
                        input.input_id
                    )));
                }
                unresolved.push(UnresolvedInput::new(&input.input_id, &error));
                first_error.get_or_insert(error);
                continue;
            }
        };
        for run in &mut resolved {
            apply_overrides(run, overrides, fence)?;
        }
        runs.extend(resolved);
    }
    if let Some(error) = first_error.filter(|_| runs.is_empty()) {
        return Err(error);
    }
    for table in unused_tables(tables, overrides, &runs) {
        warn(format_args!(
            "the metadata table {} describes none of the {} runs; check its accessions",
            table.source_path,
            runs.len()
        ));
    }
    let mut known = table_columns(overrides);
    known.extend(fields.iter().cloned());
    check_selectors(&runs, selectors, include_filters, exclude_filters, &known)?;
    runs = filter_runs_by_selectors(
        runs,
        &selectors.include_samples,
        &selectors.exclude_samples,
        include_filters,
        exclude_filters,
        fence,
    )?;
    if runs.is_empty() {
        let message = "the filters of this project leave no run";
        if !include_filters.is_empty() || !selectors.include_samples.is_empty() {
            return Err(Condition::InvalidInput
                .with_message(format_args!("{message}; `rnaa remove` lists them")));
        }
        warn(format_args!("{message}"));
    }
    // Overlapping accessions commonly return the same run. Compare provider
    // metadata after aligning the local observation timestamps.
    let mut unique: BTreeMap<String, RunRecord> = BTreeMap::new();
    for run in runs {
        fence.check()?;
        match unique.entry(run.run_accession.clone()) {
            std::collections::btree_map::Entry::Vacant(entry) => {
                entry.insert(run);
            }
            std::collections::btree_map::Entry::Occupied(mut entry) => {
                entry.get_mut().updated_at.clone_from(&run.updated_at);
                if entry.get() != &run {
                    bail!(
                        "conflicting metadata for overlapping run {}",
                        run.run_accession
                    );
                }
                entry.insert(run);
            }
        }
    }
    Ok((unique.into_values().collect(), unresolved))
}

fn metadata_columns(runs: &[RunRecord]) -> Vec<String> {
    runs.iter()
        .flat_map(|run| run.metadata.keys())
        .collect::<BTreeSet<_>>()
        .into_iter()
        .cloned()
        .collect()
}

/// Whether the current cohort has runs that this accession selects.
fn has_runs_of(db: &Database, accession: &str) -> Result<bool> {
    let Some(cohort) = db.active_cohort()? else {
        return Ok(false);
    };
    for member in &cohort.members {
        let Some(run) = db.get_run_for_ingest(&member.run)? else {
            continue;
        };
        let selects = |value: &str| value.eq_ignore_ascii_case(accession);
        if selects(&run.run_accession)
            || selects(&run.study_accession)
            || run.source_study_accession.as_deref().is_some_and(selects)
            || run.sample_accession.as_deref().is_some_and(selects)
            || run.experiment_accession.as_deref().is_some_and(selects)
            || run.metadata.values().any(|value| selects(value))
        {
            return Ok(true);
        }
    }
    Ok(false)
}

fn record_resolution(
    db: &Database,
    inputs: &[InputRecord],
    parameters: &ResolveParameters<'_>,
) -> Result<()> {
    db.append_event(
        "resolve",
        None,
        rnaa_storage::model::ResolvedProject::EVENT,
        json!({
            "inputs": inputs.iter().map(|input| input.input_id.clone()).collect::<Vec<_>>(),
            "run_count": parameters.samplesheet_rows,
            "cohort_id": parameters.cohort_id,
            "include_samples": parameters.include_samples,
            "exclude_samples": parameters.exclude_samples,
            "include_filters": parameters.include_filters,
            "exclude_filters": parameters.exclude_filters,
            "unresolved": parameters.unresolved
        }),
    )
}

fn write_resolve_manifest(
    path: &Path,
    project_id: &str,
    started_at: String,
    parameters: ResolveParameters<'_>,
    metadata: &Publication,
    measurement: &rnaa_runtime::metrics::Measurement,
    fence: &Fence<'_>,
) -> Result<()> {
    let envelope = StageManifest::completed("resolve", project_id, started_at);
    let mut manifest = StageManifest {
        parameters: serde_json::to_value(parameters)?,
        input_artifacts: metadata.sources.clone(),
        output_artifacts: vec![
            metadata.generated.clone(),
            metadata.merged.clone(),
            metadata.column_map.clone(),
        ],
        notes: vec![
            "Resolver response fields are preserved in run.metadata with an `ena_` prefix."
                .to_string(),
            "Canonical study_accession prefers secondary_study_accession when ENA provides one."
                .to_string(),
        ],
        ..envelope
    };
    manifest.set_execution_metrics(measurement)?;
    write_json_pretty_fenced(path, &manifest, None, fence)
}

#[cfg(test)]
mod tests;
