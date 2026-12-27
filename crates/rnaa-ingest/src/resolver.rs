mod overrides;
mod retry;
mod rows;
mod runinfo;
mod selectors;
mod sra;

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

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::Path;
use std::str::FromStr;

use crate::local::LocalRun;
use anyhow::{Context, Result, anyhow, bail};
use csv::ReaderBuilder;
use reqwest::blocking::Client;
use reqwest::header::{ACCEPT, USER_AGENT};
use rnaa_storage::Database;
use rnaa_storage::Fence;
use rnaa_storage::config::{MetadataMergeStrategy, ProjectConfig};
use rnaa_storage::error::Condition;
use rnaa_storage::generations::OutputGroup;
use rnaa_storage::manifest::{ManifestArtifact, StageManifest};
use rnaa_storage::model::{
    InputRecord, InputType, LibraryLayout, MetadataOverrideRecord, RemoteFile, RemoteFileKind,
    ResolvedProject, RunRecord,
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
}

#[derive(Debug, Clone)]
pub struct EnaResolver {
    client: Client,
    fields: Vec<String>,
    metadata_conflicts: ConflictPolicy,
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
        let mut lease = rnaa_storage::jobs::JobLease::try_acquire(
            db,
            rnaa_storage::jobs::JobStage::Resolve,
            None,
            &[],
        )?
        .ok_or_else(|| {
            Condition::ResourceRefused.with_message(
                "another analysis or resolver owns this project; retry after it finishes",
            )
        })?;
        let owned = lease.database();
        let fence = owned.job_fence();
        let extended = self.with_filter_fields(&owned, &fence, || self.fetch_field_names());
        let result = extended.and_then(|resolver| {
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
                    retry::resolve(
                        input,
                        || resolver.fetch_input(&input.input_id),
                        || runinfo::fetch(&self.client, &input.input_id),
                        &fence,
                    )
                },
                |run| {
                    let resources = rnaa_storage::resources::ExecutionResources::open(
                        &config.resources,
                        rnaa_storage::resources::ReservationOwner::new(
                            fs::canonicalize(&paths.root)?,
                            "resolve.sra-source",
                            lease.attempt_id(),
                            Some(run),
                        ),
                    )?;
                    sra::lookup(&self.client, &resources, run, sra::ENDPOINT, &fence)
                },
            )
        });
        lease.finish_result(result, |_| rnaa_storage::jobs::JobOutcome::Succeeded)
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
        let Ok(predicates) = parse_filter_predicates(&raw) else {
            return Ok(resolver);
        };
        if !remote || predicates.is_empty() {
            return Ok(resolver);
        }
        let mut known = table_columns(&load_override_tables(
            &db.list_metadata_overrides()?,
            fence,
        )?);
        known.extend(self.fields.iter().cloned());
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
        resolve_archive: impl Fn(&str) -> Result<Option<RemoteFile>>,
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
        let mut runs = resolve_selected_runs(
            &selectors,
            &include_filters,
            &exclude_filters,
            (&override_records, &overrides),
            &self.fields,
            resolve_input,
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
        sra::extend(&mut runs, config.download.prefer, &resolve_archive, fence)?;
        crate::download::keep_replacements(db, &mut runs)?;
        crate::layout::keep_changes(db, &mut runs, fence)?;
        let metadata_columns = metadata_columns(&runs);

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
    include_filters: &[FieldPredicate],
    exclude_filters: &[FieldPredicate],
    (tables, overrides): (&[MetadataOverrideRecord], &[OverrideRow]),
    fields: &[String],
    resolve_input: impl Fn(&InputRecord) -> Result<Vec<RunRecord>>,
    fence: &Fence<'_>,
) -> Result<Vec<RunRecord>> {
    let mut runs = Vec::new();

    for &input in &selectors.query_inputs {
        fence.poll()?;
        let mut resolved = resolve_input(input)?;
        for run in &mut resolved {
            apply_overrides(run, overrides, fence)?;
        }
        runs.extend(resolved);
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
    Ok(unique.into_values().collect())
}

fn metadata_columns(runs: &[RunRecord]) -> Vec<String> {
    runs.iter()
        .flat_map(|run| run.metadata.keys())
        .collect::<BTreeSet<_>>()
        .into_iter()
        .cloned()
        .collect()
}

fn record_resolution(
    db: &Database,
    inputs: &[InputRecord],
    parameters: &ResolveParameters<'_>,
) -> Result<()> {
    db.append_event(
        "resolve",
        None,
        "resolved inputs to run metadata",
        json!({
            "inputs": inputs.iter().map(|input| input.input_id.clone()).collect::<Vec<_>>(),
            "run_count": parameters.samplesheet_rows,
            "cohort_id": parameters.cohort_id,
            "include_samples": parameters.include_samples,
            "exclude_samples": parameters.exclude_samples,
            "include_filters": parameters.include_filters,
            "exclude_filters": parameters.exclude_filters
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
