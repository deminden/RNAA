//! Asking ENA and NCBI, for many accessions at once where they can.
use super::*;

/// The archives of NCBI for the runs that ENA has none of.
pub(super) struct Archives<'a> {
    pub client: &'a Client,
    pub resources: rnaa_storage::resources::ExecutionResources,
    pub answers: Answers<Option<RemoteFile>>,
    pub earlier: &'a Earlier<Option<RemoteFile>>,
    pub fence: &'a Fence<'a>,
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

impl EnaResolver {
    pub(super) fn ask(&self, input: &InputRecord, fence: &Fence<'_>) -> Result<Vec<RunRecord>> {
        retry::resolve(
            input,
            || self.fetch_input(&input.input_id),
            || runinfo::fetch(&self.client, &input.input_id),
            fence,
        )
    }

    /// Ask ENA for all accessions of the project before they are looked at in order.
    pub(super) fn ask_ahead(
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
}
