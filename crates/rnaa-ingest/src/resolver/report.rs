//! Asking ENA for its report of runs, and reading it.
use super::*;

impl EnaResolver {
    /// Also ask ENA for fields that only the filters name, such as
    /// `library_strategy`. Invalid inputs are left to the resolution itself.
    pub(super) fn with_filter_fields(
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

    pub(super) fn fetch_field_names(&self) -> Result<String> {
        self.client
            .get(ENA_FIELDS_URL)
            .header(USER_AGENT, concat!("RNAA/", env!("CARGO_PKG_VERSION")))
            .send()
            .and_then(reqwest::blocking::Response::error_for_status)
            .context("ENA field request failed")?
            .text()
            .context("failed to read ENA response body")
    }

    pub(super) fn fetch_input(&self, accession: &str) -> Result<String> {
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
    pub(super) fn parse_report_rows(body: &str, project_id: &str) -> Result<Vec<RunRecord>> {
        Self::parse_report_rows_fenced(body, project_id, &Fence::never())
    }

    pub(super) fn parse_report_rows_fenced(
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
